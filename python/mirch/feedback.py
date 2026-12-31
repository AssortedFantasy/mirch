"""Sample one native transient and drive its next interval from Python."""

from dataclasses import dataclass
from math import isfinite
from typing import Callable

from . import Answer, Design


@dataclass(frozen=True)
class Sample:
    """The drive just before a decision and the measured left limit at time (s)."""

    time: float
    drive: float
    value: float


History = tuple[Sample, ...]


@dataclass(frozen=True)
class Run:
    """Includes the initial sample. Work counts include discarded predictions."""

    samples: History
    calls: int
    steps: int
    discarded: int
    answer: Answer


def _number(value, name):
    if type(value) not in (int, float) or not isfinite(value):
        raise ValueError(f"Expected a finite {name}, got {value!r}")
    return float(value)


def _reading(answer: Answer, name: str, unit: str, time: float) -> float:
    value = answer.value(name, unit)
    # Only an accepted endpoint is usable. An interpolated value can depend
    # on the very command being chosen. Crossings can need later confirmation.
    intervals = answer.row["stats"].get("sampling", {}).get(name)
    if (not intervals or len(intervals) != 1 or not isinstance(intervals[0], list)
            or len(intervals[0]) != 2 or intervals[0][1] != time):
        raise ValueError(f"{name} needs an accepted sample at {time} s, got {intervals}")
    return float(value)


def _replay(design, trial, probe):
    case = design.edit("fb_stop", trial[-1].time)
    for i in range(1, len(trial)):
        case = case.edit(f"fb_u{i}", trial[i].drive)
    answer = case.ask(**{f"fb_y{i}": f"{probe} at={s.time}" for i, s in enumerate(trial)})
    record = answer.row.get("record")
    if not record or record["request"]["strategy"] != "generic":
        raise ValueError("Feedback requires study(..., generic=True, record=True)")
    experiment = record["experiment"]
    if experiment["analysis"] != "tran" or experiment["stop"] != trial[-1].time:
        raise ValueError("Expected a transient with .tran to={fb_stop}")
    if experiment["given"]:
        raise ValueError("init=given can use the first command's slope at zero. Use init=op")
    queries = {q["name"]: q for q in experiment["queries"]}
    for i, point in enumerate(trial):
        query = queries[f"fb_y{i}"]
        if query["metric"] != "value" or query["at"] != point.time:
            raise ValueError(f"Expected a point measurement at {point.time} s")
    return answer


@dataclass(frozen=True)
class PwlDrive:
    """One finite ramp and hold per tick. All times in seconds."""

    ticks: int
    period: float
    ramp: float
    initial_drive: float = 0.0

    def __post_init__(self):
        if type(self.ticks) is not int or self.ticks < 1:
            raise ValueError("Expected a positive integer number of ticks")
        _number(self.initial_drive, "initial drive")
        if not 0 < _number(self.ramp, "ramp") < _number(self.period, "period"):
            raise ValueError("Expected 0 < ramp < period")

    def _clock(self, *, defaults=False):
        yield "fb_initial", self.initial_drive
        for i in range(1, self.ticks + 1):
            start, stop = (i - 1) * self.period, i * self.period
            if not start < start + self.ramp < stop or not isfinite(stop):
                raise ValueError(f"Unrepresentable ramp or hold at tick {i}")
            # A shorter run edits only a prefix. Even the knots past its
            # stop must increase, so link their defaults to the first tick.
            if defaults and i > 1:
                yield f"fb_r{i}", f"{{{i - 1}*fb_t1+fb_r1}}"
                yield f"fb_t{i}", f"{{{i}*fb_t1}}"
            else:
                yield f"fb_r{i}", start + self.ramp
                yield f"fb_t{i}", stop

    def source(self, branch: str) -> str:
        """Insert source('Vcmd h 0') in a .cir deck with .tran to={fb_stop}."""
        params = [f"{name}={value}" for name, value in self._clock(defaults=True)]
        params.append(f"fb_stop={self.ticks * self.period}")
        knots = ["0 {fb_initial}"]
        for i in range(1, self.ticks + 1):
            params.append(f"fb_u{i}={self.initial_drive}")
            # Retain even collinear knots. They force the solver to visit
            # the decision time before the next ramp begins.
            knots.append(f"{{fb_r{i}}} {{fb_u{i}}} {{fb_t{i}}} {{fb_u{i}}}")
        return f".param {' '.join(params)}\n{branch} pwl({' '.join(knots)})"

    def run(self, design: Design, *, probe: str, unit: str, decide: Callable[[History], float],
            initial_reading: float | None = None, lookahead: int = 1,
            predict: Callable[[History, float], float] | None = None) -> Run:
        """Replay from zero. Decide from the history up to each tick.

        Use a native study with generic=True, record=True and a generated
        source with at least this many ticks. Supply the known initial
        sensor value or let a held-drive solve measure it. Both callbacks
        must be pure. For lookahead > 1, predict(history, command) estimates
        the next reading, defaulting to the last reading. Estimates only
        select trial drives. Each decision is checked against measured samples.
        """
        if type(lookahead) is not int or lookahead < 1:
            raise ValueError("Expected a positive integer lookahead")
        if any(field.lower().startswith("fb_") for field, _ in design.edits):
            raise ValueError("The feedback drive reserves fb_ edits")
        # A second drive on this frozen deck can change the ramp and period.
        # Bind them explicitly so it cannot silently run the old schedule.
        for field, setting in self._clock():
            design = design.edit(field, setting)
        calls = steps = discarded = 0
        maxstep = None
        if initial_reading is None:
            held = tuple(Sample(t, self.initial_drive, 0.) for t in (0., self.period))
            answer = _replay(design, held, probe)
            maxstep = answer.row["record"]["experiment"]["maxstep"]
            initial_reading = _reading(answer, "fb_y0", unit, 0.)
            calls = 1
            steps = answer.row["stats"]["steps"]
        value = _number(initial_reading, "initial reading")
        samples = (Sample(0., float(self.initial_drive), value),)
        while len(samples) <= self.ticks:
            end = min(self.ticks, len(samples) - 1 + lookahead)
            trial = samples
            for i in range(len(samples), end + 1):
                command = _number(decide(trial), "command")
                estimate = trial[-1].value
                if predict is not None and i < end:
                    estimate = _number(predict(trial, command), "prediction")
                trial += (Sample(i * self.period, command, estimate),)

            answer = _replay(design, trial, probe)
            # A positional .tran can derive maxstep from the moving
            # horizon, changing earlier integration intervals on replay.
            limit = answer.row["record"]["experiment"]["maxstep"]
            if maxstep is not None and maxstep != limit:
                raise ValueError(f"Feedback maxstep changed from {maxstep} to {limit} s "
                                 f"at tick {end}. Use .tran to={{fb_stop}} maxstep=... "
                                 "with a fixed step limit for every replay.")
            maxstep = limit
            calls += 1
            steps += answer.row["stats"]["steps"]

            observed = ()
            for i, point in enumerate(trial):
                if i and point.drive != _number(decide(observed), "command"):
                    if i <= len(samples):
                        raise ValueError(f"Decision changed on the same history at tick {i - 1}")
                    discarded += len(trial) - i
                    break
                value = _reading(answer, f"fb_y{i}", unit, point.time)
                if i < len(samples) and value != samples[i].value:
                    raise ValueError(f"Reading changed at tick {i} from {samples[i].value} "
                                     f"to {value} {unit}")
                observed += (Sample(point.time, point.drive, value),)
            samples = observed
        return Run(samples, calls, steps, discarded, answer)
