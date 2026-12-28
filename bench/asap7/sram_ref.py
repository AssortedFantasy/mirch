"""Independent ngspice CMG read. Derive the ramp currents from a separate DC solve."""
from itertools import pairwise
import math
from pathlib import Path
import re
import tempfile

from bench.asap7.check import require, run


def simulate(folder, ngspice, net, analysis, signals):
    path = folder / "trace.dat"
    path.unlink(missing_ok=True)
    deck = f"""ASAP7 SRAM at FF
.temp 27
{net}
.option method=gear maxord=2 reltol=1e-5 abstol=1e-11 vntol=1e-8 chgtol=1e-21
.control
set num_threads=1
pre_osdi ./model.osdi
set numdgt=17
set wr_singlescale
set wr_vecnames
{analysis}
wrdata trace.dat {' '.join(signals)}
.endc
.end
"""
    run(folder, [ngspice, "-n", "-b"], deck)
    head, *lines = path.read_text().lower().splitlines()
    require(head.split()[1:] == signals, f"unexpected ngspice outputs {head}")
    rows = [list(map(float, line.split())) for line in lines]
    require(rows and all(len(row) == len(signals)+1 and all(map(math.isfinite, row))
                         for row in rows), "missing or nonfinite ngspice sample")
    return rows


def fast_cards(process):
    # Keep the original card literals. Only translate the two OSDI selectors.
    library = (process / "process.lib").read_text().lower()
    fast = library.split(".lib ff\n", 1)[1].split(".endl", 1)[0]
    cards = []
    for kind in ("nmos", "pmos"):
        prefix = f".model {kind}_rvt {kind} (level=107 "
        data, = [line[len(prefix):] for line in fast.splitlines() if line.startswith(prefix)]
        require(re.fullmatch(r"[a-z0-9_.=+ -]+\)", data), "unexpected CMG model fields")
        cards.append(f".model {kind}_rvt bsimcmg_107 (devtype={int(kind=='nmos')} {data}")
    return cards


def column(process, access, mismatch, word_line="pulse(0 .77 15p 5p 5p 85p 10n)"):
    net = fast_cards(process) + ["Vdd vdd 0 .77", f"Vwl wl 0 {word_line}",
                                "Voff gate q0 " + (".045" if mismatch == "gate" else "0")]
    clamps = {}
    for name in ("bl", "br"):
        net += [f"R{name} {name} tap{name} 80", f"C{name} {name} 0 6f", f"Ctap{name} tap{name} 0 6f"]
        clamps[name] = clamps["tap"+name] = .77
    for i in range(4):
        word = "wl" if i == 0 else "0"
        q, b = f"q{i}", f"b{i}"
        clamps[q], clamps[b] = (.77, 0) if i else (0, .77)
        for side, out, gate, line in (("l", q, b, "tapbl"), ("r", b, q if i else "gate", "tapbr")):
            shift = side == "r" and i == 0
            name = f"{side}{i}"
            net += [f"Np{name} {out} {gate} vdd vdd pmos_rvt l=21n nfin=1"
                    + (" delvtrand=-.045" if shift and mismatch in ("delvto", "p1") else ""),
                    f"Nn{name} {out} {gate} 0 0 nmos_rvt l=21n nfin=1"
                    + (" delvtrand=.045" if shift and mismatch in ("delvto", "n1") else ""),
                    f"Na{name} {line} {word} {out} 0 nmos_rvt l=21n nfin={access}"]
    return "\n".join(net), clamps


def precharged_read(ngspice, process, net, clamps, step, extra=()):
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder / "model.osdi").symlink_to(process / "process.osdi")
        fixed = "\n".join(f"Vfix{x} {x} 0 {v}" for x, v in clamps.items())
        currents = [f"i(vfix{x})" for x in clamps]
        [solution] = simulate(folder, ngspice, net+"\n"+fixed, "op", currents)
        release = "\n".join(f"Ifix{x} {x} 0 pwl(0 {i:.17g} 5p 0)"
                            for x, i in zip(clamps, solution[1:], strict=True))
        initial = ".ic " + " ".join(f"v({x})={v}" for x, v in clamps.items())
        trace = simulate(folder, ngspice, "\n".join((net, release, initial)),
                         f"tran {step}p 165p 0 {step}p", [f"v({x})" for x in clamps] + list(extra))
    require(trace[0][0] == 0 and math.isclose(trace[-1][0], 165e-12) and
            all(a[0] < b[0] for a, b in pairwise(trace)), "incomplete ngspice read")
    for v, value in zip(trace[0][1:1+len(clamps)], clamps.values(), strict=True):
        require(abs(v-value) < 1e-6, f"ngspice started at {v}, expected {value}")
    return trace


def read(ngspice, process, access, mismatch):
    net, clamps = column(process, access, mismatch)
    trace = precharged_read(ngspice, process, net, clamps, .1)
    # Interpolate the remote sense voltage exactly at the start of WL fall.
    close = 105e-12
    a, b = next((a, b) for a, b in pairwise(trace) if a[0] <= close <= b[0])
    index = {key: i for i, key in enumerate(clamps, 1)}
    diff_a = a[index["br"]]-a[index["bl"]]
    diff_b = b[index["br"]]-b[index["bl"]]
    return dict(peak=max(r[index["q0"]] for r in trace if r[0] >= 15e-12),
                sense=diff_a + (diff_b-diff_a)*(close-a[0])/(b[0]-a[0]),
                q=trace[-1][index["q0"]], qb=trace[-1][index["b0"]])


def write_then_read(ngspice, process, access):
    # Challenge the startup assumption. Begin on the opposite branch, write
    # through both access devices, precharge and disconnect the drivers.
    # Use the FF corner throughout, with no clamp current or capacitor IC.
    wl = "pwl(0 0 15p 0 20p .77 105p .77 110p 0 180p 0 185p .77 270p .77 275p 0)"
    net, _ = column(process, access, "delvto", wl)
    net += """
Vdata data 0 pwl(0 .77 8p .77 13p 0 125p 0 130p .77)
Venable en 0 pwl(0 .77 160p .77 165p 0)
Sleft data bl en 0 driver on
Sright vdd br en 0 driver on
.model driver sw(ron=10 roff=1e12 vt=.385 vh=.02)
.nodeset v(q0)=.77 v(b0)=0 v(q1)=.77 v(b1)=0 v(q2)=.77 v(b2)=0 v(q3)=.77 v(b3)=0
"""
    with tempfile.TemporaryDirectory() as tmp:
        folder = Path(tmp)
        (folder / "model.osdi").symlink_to(process / "process.osdi")
        trace = simulate(folder, ngspice, net, "tran .1p 340p 0 .1p",
                         ["v(q0)", "v(b0)", "v(bl)", "v(br)"])
    require(trace[0][0] == 0 and math.isclose(trace[-1][0], 340e-12) and
            all(a[0] < b[0] for a, b in pairwise(trace)), "incomplete ngspice cycle")
    require(trace[0][1] > .76 and trace[0][2] < .01, "expected Q high before write")
    time, q, qb, bl, br = min(trace, key=lambda row: abs(row[0]-179e-12))
    require(abs(time-179e-12) <= .1e-12 and q < .01 and min(qb, bl, br) > .76,
            "write or precharge failed before read")
    end, complement = trace[-1][1:3]
    expected = .77 if access == 3 else 0
    require(abs(end-expected) < .01 and abs(complement-(.77-expected)) < .01,
            f"unexpected bit after write and read with {access} access fins")
    return dict(access=access, q_before_V=q, q_end_V=end, qb_end_V=complement)
