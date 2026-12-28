"""Independent ngspice column for the 16-row checkerboard read."""
from itertools import pairwise
import math

from bench.asap7.sram_ref import fast_cards, precharged_read


def add_column(lines, clamps, access, shifted, offset, shift):
    # Count down the wire from the selected cell to the sense amplifier.
    # Ideal external supply & word line make the column independent. Keep
    # all the unselected cells, their junctions and the entire bit-line RC.
    for i in range(offset, offset+16):
        q, qb, l, r = (f"{p}{i}" for p in ("q", "qb", "left", "right"))
        clamps[q], clamps[qb] = (.77, 0) if i % 2 else (0, .77)
        clamps[l] = clamps[r] = .77
        if i != offset:
            lines.extend([f"Rl{i} left{i-1} {l} 5.333333333333333",
                          f"Rr{i} right{i-1} {r} 5.333333333333333"])
        gate = "0" if i != offset else "sel"
        # ngspice takes the model's signed delvtrand directly.
        p = f" delvtrand=-{shift}" if i == offset and shifted else ""
        n = f" delvtrand={shift}" if i == offset and shifted else ""
        lines.extend([f"Cl{i} {l} 0 0.75f", f"Cr{i} {r} 0 0.75f",
                      f"Na{i} {l} {gate} {q} 0 nmos_rvt l=21n nfin={access}",
                      f"Nb{i} {r} {gate} {qb} 0 nmos_rvt l=21n nfin={access}",
                      f"Np{i} {q} {qb} dd dd pmos_rvt l=21n nfin=1",
                      f"Nn{i} {q} {qb} 0 0 nmos_rvt l=21n nfin=1",
                      f"Npb{i} {qb} {q} dd dd pmos_rvt l=21n nfin=1{p}",
                      f"Nnb{i} {qb} {q} 0 0 nmos_rvt l=21n nfin=1{n}"])


def read(ngspice, process, access, shifted, step, *, feed=False, neighbors=False, shift=.045):
    lines = fast_cards(process) + [".option klu"]
    lines += ["Vrail pad 0 .77", "Rfeed pad dd 500"] if feed else ["Vrail dd 0 .77"]
    lines.append("Vselect sel 0 pulse(0 .77 15p 5p 5p 85p 10n)")
    clamps = {}
    add_column(lines, clamps, access, shifted, 0, shift)
    if neighbors:
        add_column(lines, clamps, 1, True, 16, shift)
        add_column(lines, clamps, 3, False, 32, shift)
    trace = precharged_read(ngspice, process, "\n".join(lines), clamps, step, ("i(vrail)",))
    index = {name: i for i, name in enumerate(clamps, 1)}
    close = 105e-12
    a, b = next((a, b) for a, b in pairwise(trace) if a[0] <= close <= b[0])

    def sense(row):
        return row[index["right15"]] - row[index["left15"]]

    charge = -.5*math.fsum((a[-1]+b[-1])*(b[0]-a[0]) for a, b in pairwise(trace))
    return dict(charge=charge, sense=sense(a) + (sense(b)-sense(a))*(close-a[0])/(b[0]-a[0]),
                peak=max(row[index["q0"]] for row in trace if row[0] >= 15e-12),
                q=trace[-1][index["q0"]], qb=trace[-1][index["qb0"]])
