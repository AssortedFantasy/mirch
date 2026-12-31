"""Ask a running Mirch simulator about one frozen circuit at a time."""

__version__ = "0.2.0"

from contextlib import contextmanager
from dataclasses import dataclass, replace
from itertools import islice
from math import isfinite
from os import getpid
from pathlib import Path
from threading import current_thread
from typing import Callable, Iterable, Iterator, Mapping

from . import _analysis
from ._executable import find_mirch
from ._pool import Pool, prepare
from ._worker import WorkerError, modules
from ._corners import ProcessCorners
from ._circuit import Circuit
from ._differentiate import Differentiable
from ._native import NativeError, NativeSession

__all__ = ["study", "find_mirch", "ask_many", "Design", "Answer", "CaseError", "WorkerError", "ProcessCorners",
           "Circuit", "Differentiable", "NativeSession", "NativeError"]


class CaseError(RuntimeError):
    """Mirch rejected the input (solve='not_run') or failed to solve it ('failed')."""

    def __init__(self, row):
        self.row = row
        self.solve = row["solve"]
        self.code = row["error"]["code"]
        super().__init__(f"{self.code} {row['error']['message']}")


@dataclass(frozen=True)
class Answer:
    """A successful solve. Individual measurements can still be unavailable."""

    row: dict

    @property
    def complete(self) -> bool:
        return self.row["status"] == "ok"

    def sweep(self, unit: str, outer_unit: str | None = None) -> Iterator[
            tuple[float | tuple[float, float], "Answer"]]:
        """Yield (drive, answer), with (inner, outer) drives for a two-source sweep."""
        axis = self.row.get("sweep")
        if not axis or axis["unit"] != unit or axis.get("outer", {}).get("unit") != outer_unit:
            raise ValueError("Expected the sweep's units in deck order (Hz for AC, V or A per DC source)")
        for point in axis["points"]:
            complete = all(r["status"] == "ok" for r in point["results"].values())
            drive = point["value"]
            if outer_unit is not None:
                drive = (drive, point["outer_value"])
            data = dict(point, solve="ok", status="ok" if complete else "incomplete")
            if self.row.get("analysis") == "sensitivity":
                for key in ("analysis", "derivative_scope", "parameters"):
                    data[key] = self.row[key]
            yield drive, Answer(data)

    def status(self, name: str) -> str:
        if "sweep" in self.row and name not in self.row.get("results", {}):
            raise ValueError("Read each point with answer.sweep(unit)")
        if self.row.get("analysis") == "noise":
            return self.row["results"][name]["input_status"]
        return self.row["results"][name]["status"]

    def s(self, receiver: int, drive: int) -> tuple[tuple[float, complex], ...]:
        """S21 is s(2, 1). Return (Hz, complex power-wave ratio) in request order."""
        size = len(self.row["ports"])
        for index in (receiver, drive):
            if type(index) is not int or not 1 <= index <= size:
                raise ValueError(f"Expected a port index from 1 to {size}")
        return tuple((p["hz"], complex(*p["s"][receiver-1][drive-1])) for p in self.row["points"])

    def loop_gain(self) -> tuple[tuple[float, complex], ...]:
        """Return ordered (Hz, complex Tian return ratio) pairs from a stability request."""
        if self.row.get("analysis") != "stb":
            raise ValueError("Request design.stb() before reading loop gain")
        return tuple((p["hz"], complex(p["real"], p["imag"])) for p in self.row["points"])

    def value(self, name: str, unit: str) -> float:
        """Require an available measurement in the given SI unit."""
        if "sweep" in self.row and name not in self.row.get("results", {}):
            raise ValueError("Read each point with answer.sweep(unit)")
        if self.row.get("analysis") in ("bias", "noise", "scattering", "stb", "pss"):
            raise ValueError("This analysis returns a report. Read answer.row for its fields.")
        measurement = self.row["results"][name]
        if measurement["status"] != "ok":
            raise ValueError(f"{name} {measurement['status']}")
        if measurement["unit"] != unit:
            raise ValueError(f"{name} expected {unit}, received {measurement['unit']}")
        return measurement["value"]

    def derivative(self, name: str, wrt: str, output_unit: str) -> float:
        """Read a sensitivity in output_unit per SI unit of the parameter."""
        if self.row.get("analysis") != "sensitivity":
            raise ValueError("Request design.sensitivity() before reading derivatives")
        self.value(name, output_unit)
        slopes = self.row["results"][name]["derivatives"]
        if wrt not in slopes:
            # Native fields retain the deck's original spelling even when
            # the edit uses another capitalization.
            key = _analysis._name(self.row, wrt)
            wrt = next((field for field in slopes if _analysis._name(self.row, field) == key), wrt)
        return slopes[wrt]


@dataclass(frozen=True)
class Design:
    """An immutable set of edits. An ask always starts from the original deck."""

    _submit: Callable
    _checked: bool
    edits: tuple[tuple[str, str], ...] = ()
    _experiment: str = ""
    _analysis: tuple[str, ...] = ()
    _seed: int | None = None
    _sampling: str = "native"

    def sampling(self, policy: str) -> "Design":
        """Choose how imported and native SPICE distribution parameters bind."""
        if policy not in ("native", "ngspice47"):
            raise ValueError("Expected sampling policy native or ngspice47")
        return replace(self, _sampling=policy)

    def seed(self, value: int | None) -> "Design":
        """Sample statistical expressions with this seed. None restores unseeded evaluation."""
        if value is not None and (type(value) is not int or not 0 <= value < 2**64):
            raise ValueError("Expected an unsigned 64-bit integer seed")
        return replace(self, _seed=value)

    def edit(self, field: str, value: str | float) -> "Design":
        """Return a new design with this field set. Later edits replace earlier ones."""
        literal = str(value)
        if not field or "=" in field or not literal:
            raise ValueError("Expected a parameter or device field and a value")

        def key(name):
            return name if self._checked or not name.isascii() else name.lower()

        other = tuple(item for item in self.edits if key(item[0]) != key(field))
        return replace(self, edits=other + ((field, literal),))

    def experiment(self, name: str) -> "Design":
        """Keep the edits and select a different experiment in a .mi file."""
        if not name or not self._checked:
            raise ValueError("Expected a named experiment in a checked .mi file")
        return replace(self, _experiment=name)

    def bias(self, device: str | None = None) -> "Design":
        """Request DC nodes and device details, or only one selected device."""
        if device is not None and (not isinstance(device, str) or not device):
            raise ValueError("Expected a device name")
        return replace(self, _analysis=("--bias",) if device is None else ("--bias", device))

    def ac(self, scale: str, n: int, start, stop) -> "Design":
        """Sweep an AC experiment using lin (points), dec or oct (intervals per decade or octave)."""
        if isinstance(scale, str):
            scale = scale.lower()
        if scale not in ("lin", "dec", "oct") or type(n) is not int or n < 1:
            raise ValueError("Expected ac('lin'|'dec'|'oct', n, start, stop) with positive integer n")
        return replace(self, _analysis=("--ac", scale, str(n), str(start), str(stop)))

    def dc(self, source: str, start, stop, step, *, outer=None) -> "Design":
        """Sweep one DC source in an op experiment, optionally over another (source,start,stop,step)."""
        return replace(self, _analysis=_analysis.dc(source, start, stop, step, outer))

    def sensitivity(self, wrt: str | None = None, *, compact_geometry: bool | None = None,
                    delvto: bool = False) -> "Design":
        """Differentiate measurements by one edit, or all supported fields by default."""
        args = ["--sensitivity"]
        if wrt is not None:
            if not isinstance(wrt, str) or not wrt or wrt.startswith("--"):
                raise ValueError("Expected one sensitivity parameter name")
            args.extend(("--wrt", wrt))
        if compact_geometry is not None:
            if type(compact_geometry) is not bool:
                raise ValueError("Expected compact_geometry=True or False")
            args.append("--compact-geometry" if compact_geometry else "--no-compact-geometry")
        if delvto:
            args.append("--delvto")
        if self._analysis[:1] == ("--ac",):
            args.extend(self._analysis)
        return replace(self, _analysis=tuple(args))

    def ports(self, *ports: str, freq=None, linear=None, band=None) -> "Design":
        """Measure POS,NEG,Z ports in order. Supply frequencies or a (low, high, count) grid."""
        return replace(self, _analysis=_analysis.ports(ports, freq, linear, band))

    def stb(self, probe: str | None = None, *, diff_probe=None, common_mode=False,
            band=None, wrt=()) -> "Design":
        """Measure loop gain at one 0 V probe or a pair. band is (low, high, count)."""
        return replace(self, _analysis=_analysis.stb(probe, diff_probe, common_mode, band, wrt))

    def pss(self, period=None, *, rise=None, warmup=None, probe=None, wave=False,
            pac=None, pnoise=None, phase_noise=None, crossing_noise=None, frozen_compact_noise=False,
            sample_at=None) -> "Design":
        """Shoot a driven period or use rise=(node, level) to find an oscillator period.

        For a driven orbit, pac=(source, frequency, K) or pnoise=(device, frequency, K)
        adds sidebands from -K to K. Use "@all" for all supported noise sources.
        Set sample_at to a time in the period for once-per-cycle sampled pnoise.
        With rise, phase_noise=(device, offset, K) projects asymptotic phase.
        Use crossing_noise=(device, offset, K) to sample that rising edge.
        Read either result through ask().row["phase_noise"].
        Set frozen_compact_noise=True to accept the frozen-bias approximation
        when including supported compact devices as noise sources.
        """
        args = _analysis.pss(period, rise, warmup, probe, wave, pac, pnoise, phase_noise, crossing_noise,
                             frozen_compact_noise, sample_at)
        return replace(self, _analysis=args)

    def noise(self, source: str | None = None, *, band=None, observe=(), contributors=False,
              sampled=False, kelvin=None, mute=(), inject=(), cross=(), differences=(),
              aperture=None, reference=None, source_resistor=None) -> "Design":
        """Select spectral noise for a drive, or RC sample differences (first, second, lag)."""
        return replace(self, _analysis=_analysis.noise(
            source, band, observe, contributors, sampled, kelvin, mute, inject, cross,
            differences, aperture, reference, source_resistor))

    def ask(self, /, **probes: str) -> Answer:
        """Run once, adding any named measurements to the ones in the deck."""
        answer, = self._submit((self,), probes)
        if isinstance(answer, CaseError):
            raise answer
        return answer


def ask_many(designs: Iterable[Design], *, probes: Mapping[str, str] | None = None,
             chunk_size: int = 32, jobs: int = 1) -> Iterator[Answer | CaseError]:
    """Ask independent designs from one study in order, in bounded chunks.

    A rejected case yields CaseError. A worker failure raises WorkerError.
    Use up to jobs persistent simulator processes (at most one per design).
    Each chunk is fully received and checked before yielding its first item.
    """
    if type(chunk_size) is not int or not 1 <= chunk_size <= 128:
        raise ValueError("Expected a chunk size from 1 to 128")
    if type(jobs) is not int or not 1 <= jobs <= 128:
        raise ValueError("Expected jobs from 1 to 128")
    extra = dict(probes) if probes is not None else {}
    source = iter(designs)
    submit = None
    while chunk := tuple(islice(source, chunk_size)):
        for design in chunk:
            if not isinstance(design, Design):
                raise TypeError("Expected designs from one study")
            if submit is None:
                submit = design._submit
            elif design._submit is not submit:
                raise ValueError("Expected designs from one study")
        yield from submit(chunk, extra, jobs)


def _snapshot(record, deck, generic, libraries):
    """Capture immutable identities separately from the caller's mutable reply."""
    try:
        request = record["request"]
        inputs = record["inputs"]
        loaded = modules(record)
        if libraries and tuple(path for path, _ in loaded) != tuple(map(str, libraries)):
            raise WorkerError("worker recorded a different OSDI module or load order")
        if (record["schema"] != "mirch.record.v1" or inputs[0]["path"] != deck
                or request["strategy"] != ("generic" if generic else "auto")
                or request["dialect"] != ("mi" if deck.endswith(".mi") else "native")
                or request["reuse"] is not True):
            raise WorkerError("unexpected solver or deck in the record")
        return (record["build"]["sha256"], loaded,
                frozenset((src["path"], src["sha256"]) for src in inputs))
    except (KeyError, IndexError, TypeError, AttributeError) as error:
        raise WorkerError("incomplete solver record") from error


@contextmanager
def study(path: str | Path | Circuit, *, mirch: str | Path | None = None, experiment: str | None = None,
          probes: Mapping[str, str] | None = None,
          osdi: str | Path | Iterable[str | Path] | None = None,
          generic: bool = False, record: bool = False, timeout: float = 120,
          seed: int | None = None, sampling: str = "native") -> Iterator[Design]:
    """Freeze a circuit on the first ask. Reopen to pick up file changes.

    Pass mirch=path or use find_mirch() discovery. Supply an explicit path
    or ordered paths for trusted OSDI modules. The timeout applies to each
    ask and final shutdown in seconds. Catch CaseError inside the context
    to try another edit. A WorkerError ends the study.
    """
    if isinstance(path, Circuit):
        with path.study(mirch=mirch, experiment=experiment, probes=probes, osdi=osdi, generic=generic,
                        record=record, timeout=timeout, seed=seed, sampling=sampling) as design:
            yield design
        return
    if not (timeout > 0 and isfinite(timeout)):
        raise ValueError("Expected a finite positive timeout in seconds")
    deck = str(Path(path).absolute())
    checked = deck.endswith(".mi")
    shared = dict(probes) if probes is not None else {}
    command = [find_mirch(mirch)]
    paths = (osdi,) if isinstance(osdi, (str, Path)) else osdi
    libraries = tuple(Path(p).absolute() for p in paths) if paths is not None else ()
    if paths is not None and not libraries:
        raise ValueError("Provide one or more trusted OSDI modules")
    for module in libraries:
        # A kit launcher supplies its default module unless this comes first.
        command.extend(["--osdi", module])
    command.extend(["--stream", "--reuse"])
    if checked:
        command.append("--mi")
    if generic:
        command.append("--generic")
    if record:
        command.append("--record")

    owner = current_thread()
    pid = getpid()
    pool = Pool(command, timeout, record)
    snapshot = None
    count = 0
    closed = False

    def answer(row, extra):
        nonlocal snapshot
        if record and "record" in row:
            current = _snapshot(row["record"], deck, generic, libraries)
            if snapshot is None:
                snapshot = current
            # A changed library section may need fewer frozen includes.
            if current[:2] != snapshot[:2] or not current[2] <= snapshot[2]:
                raise WorkerError("solver, module or input changed during a frozen study")
        if row["solve"] == "ok":
            # Noise can select only a subset of bound measurements. Its
            # observations are validated against the analysis request.
            if row.get("analysis") in ("bias", "scattering", "noise", "stb", "pss"):
                return Answer(row)
            sample = row["sweep"]["points"][0] if "sweep" in row else row
            missing = (shared.keys() | extra.keys()) - sample["results"].keys() - row.get("results", {}).keys()
            if missing:
                raise WorkerError(f"missing measurement {min(missing)}")
            return Answer(row)
        return CaseError(row)

    def submit(designs, extra, jobs=1):
        nonlocal count, closed
        if closed:
            raise RuntimeError("Study has closed")
        if getpid() != pid or current_thread() is not owner:
            raise RuntimeError("Use one study per process and thread")
        questions = []
        for group in (shared, extra):
            for name, expression in group.items():
                if not name or any(c.isspace() for c in name):
                    raise ValueError("Expected a measurement name without whitespace")
                text = f"{name} = {expression}" if checked else f"{name} {expression}"
                questions.extend(["--ask", text])

        # Only the first row names the file, even after a bad edit.
        def specification(index, design):
            args = [f"{name}={value}" for name, value in design.edits]
            if design._experiment:
                args.extend(["--experiment", design._experiment])
            if design._sampling != "native":
                args.extend(["--sampling", design._sampling])
            if design._seed is not None:
                args.extend(["--seed", str(design._seed)])
            args.extend(questions)
            args.extend(design._analysis)
            return str(index + 1), "-" if index else deck, args, design._experiment

        requests = prepare(specification(i, design) for i, design in enumerate(designs, count))
        try:
            rows = pool.ask(requests, jobs)
            answers = [answer(row, extra) for row in rows]
            count += len(rows)
            return answers
        except (OSError, RuntimeError) as error:
            closed = True
            pool.close()
            case = str(count + 1)
            if len(designs) > 1:
                case += "-" + str(count + len(designs))
            raise WorkerError(f"request {case}: {error}") from error
        except BaseException:
            # An interrupted transfer can leave a reply in the pipe.
            closed = True
            pool.close()
            raise

    base = Design(submit, checked).seed(seed).sampling(sampling)
    try:
        yield base if experiment is None else base.experiment(experiment)
        if getpid() == pid and count and not closed:
            pool.finish()
    finally:
        closed = True
        if getpid() == pid:
            pool.close()
