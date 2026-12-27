"""Generate a reproducible bank without marking a suspect in the deck or watch order."""
from dataclasses import dataclass
import random

from reference import N, P

@dataclass
class Trial:
    name: str
    seed: int
    high: bool = True
    width: float = 1.
    retie: bool = False
    link: float = 0.
    active: int = 2
    dense: bool = False
    shift: float = 0.
    gain: float = 1.
    supply: bool = False
    stage_load: float = 4.
    feedback: float = 0.
    receiver: float = 1.
    probe: float = 0.


def build(trial, count, step=5, tol=1e-4):
    if count < 8 or count % 4:
        raise ValueError("choose a positive multiple of four, at least 8 cells")
    rng = random.Random(trial.seed)
    names = random.Random(trial.seed + 909)
    seen = {"0"}
    def code(prefix="z"):
        while True:
            name = prefix + format(names.getrandbits(32), "08x")
            if name not in seen:
                seen.add(name)
                return name
    def field(n):
        return f"{n:.6f}".rstrip("0").rstrip(".")
    dd = code()
    top = [f"{code('V')} {dd} 0 1.8", N, P]
    cells = []
    watch = []
    def cap(a,b,c):
        cells.append(f"{code('C')} {a} {b} {field(c)}f")
    def invert(d,g,rail,w,skew=1.):
        cells.append(f"{code('M')} {d} {g} 0 0 ndev w={field(w/2)}u l=0.18u")
        cells.append(f"{code('M')} {d} {g} {rail} {rail} pdev w={field(w*skew)}u l=0.18u")
    start,end = ("1.8","0") if trial.high else ("0","1.8")
    drive = []
    for launch in (100.4,106.4+trial.shift,121.3,124.3+trial.shift):
        net = code()
        drive.append(net)
        top.append(f"{code('V')} {net} 0 pwl(0 {start} {field(launch)}p {start} "
                   f"{field(launch+20)}p {end} 700p {end})")
    order = list(range(count//4))
    rng.shuffle(order)
    gate = "0" if trial.high else dd
    quiet = dd if trial.high else "0"
    previous = None
    connection = None
    for rank in order:
        rng = random.Random(4099*trial.seed + rank)
        phase = 0 if rank % 2 == 0 else 2
        live = trial.dense or rank < trial.active
        rail = dd
        if trial.supply:
            rail = code()
            cells.append(f"{code('R')} {dd} {rail} {field(rng.uniform(9.,14.))}")
            cap(rail, "0", rng.uniform(35.,55.))
        for col in range(4):
            slot = (rank,col)
            a, x = code(), code()
            watch.extend([x,a])
            left = drive[phase] if live else quiet
            right = drive[phase+1] if live else quiet
            if slot == (0,1) and trial.retie:
                right = drive[phase]
            w = rng.uniform(.59, .72) * (trial.width if slot == (0,1) else 1)
            invert(a, gate, rail, w)
            cap(a,"0", rng.uniform(3.6,4.4))
            invert(x, a, rail, rng.uniform(1.7,2.3), trial.receiver)
            cap(x,"0", rng.uniform(.88,1.12)*trial.stage_load)
            cap(left,a,rng.uniform(4.2,4.8)*trial.gain)
            cap(right,a,rng.uniform(4.2,4.8)*trial.gain)
            if previous is not None and (col or trial.link):
                cap(previous,a,rng.uniform(.35,.7) if col else trial.link)
                if trial.feedback:
                    cap(previous_x,a,trial.feedback)
            if slot == (0,2):
                connection = previous_x, a
            previous, previous_x = a,x
    names.shuffle(watch)
    if trial.probe:
        cap(*connection, trial.probe)
    tran = f".tran to=700p maxstep={step}p rtol={tol} atol=1e-8"
    return "\n".join([*top,*cells,tran]) + "\n", watch


# Width, endpoint and timing edits are reserialized. No name or CLI override
# reveals the touched cell. Replaying the original is a separate launch.
TRIALS = [
    Trial("nominal", 14, active=1),
    Trial("width", 14, active=1, width=.91),
    Trial("restore", 14, active=1),
    Trial("retie", 14, active=1, retie=True),
    Trial("skew", 14, active=1, shift=-2.),
    Trial("regenerate", 14, active=1, stage_load=1.5, receiver=3.),
    Trial("mesh", 14, supply=True, link=.1, feedback=.15),
    Trial("opposite", 14, high=False, supply=True, link=.05, feedback=.25),
    Trial("spread", 14, active=1, supply=True, link=.5, feedback=.21, gain=1.2),
    Trial("dense", 14, dense=True, supply=True, link=.25, feedback=.17),
    Trial("graze", 14, active=1, width=.939822),
    Trial("near_miss", 14, active=1, width=.94035),
]

# Separate follow-up challenge. The peak is between input knots, at
# the receiving inverter. Keep out of the original 12-deck denominator.
INTERIOR = [
    Trial("smooth_clear", 14, active=1, stage_load=1.5, receiver=2.51214),
    Trial("smooth_hit", 14, active=1, stage_load=1.5, receiver=2.51222),
]


# A single weak receiver-to-neighbor capacitor breaks a feed-forward property.
LINKED = [
    Trial("line", 14, active=1, width=.91, link=.1),
    Trial("feedback", 14, active=1, width=.91, link=.1, probe=.001),
    Trial("stronger", 14, active=1, width=.91, link=.1, probe=.005),
]


def main():
    import argparse
    from pathlib import Path
    cases = {trial.name: trial for trial in [*TRIALS, *INTERIOR, *LINKED]}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=cases)
    parser.add_argument("prefix", help="write new PREFIX.cir and PREFIX.watch")
    parser.add_argument("--cells", type=int)
    args = parser.parse_args()
    test = cases[args.case]
    count = args.cells if args.cells is not None else (8 if test in INTERIOR else 32)
    deck, watch = build(test, count)
    paths = [Path(args.prefix + extension) for extension in (".cir", ".watch")]
    if any(path.exists() for path in paths):
        parser.error("choose a fresh output prefix")
    for path, text in zip(paths, [deck, "\n".join(watch) + "\n"]):
        with path.open("x") as f:
            f.write(text)


if __name__ == "__main__":
    main()
