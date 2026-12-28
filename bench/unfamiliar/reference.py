"""Translate just the public .cir fixtures and measure complete reference traces."""

from bisect import bisect_right
import cmath
from itertools import pairwise
import math
import re


def number(s):
    for suffix, scale in (("meg", 1e6), ("p", 1e-12), ("n", 1e-9)):
        if s.endswith(suffix):
            return float(s[:-len(suffix)]) * scale
    return float(s)


def read_deck(text):
    """Keep SPICE cards intact. Recognize only the analyses used in this suite."""
    cards, measures, settings = [], {}, {}
    for line in text.splitlines():
        tokens = line.lower().split()
        if not tokens or tokens[0] == ".end":
            continue
        if tokens[0] in (".ac", ".tran"):
            settings = dict(kv.split("=") for kv in tokens[1:])
            if set(settings) not in ({"freq"}, {"to", "maxstep"}, {"to", "maxstep", "rtol", "atol"}):
                raise ValueError(f"unexpected analysis {line}")
        elif tokens[0] == ".measure":
            _, name, expr, *args = tokens
            probes = [expr]
            if "," in expr:
                probes = [f"v({node})" for node in expr[2:-1].split(",")]
            measures[name] = (probes, {a.partition("=")[0]: a.partition("=")[2] for a in args})
        elif tokens[0].startswith(".") and tokens[0] != ".model":
            raise ValueError(f"unexpected card {line}")
        else:
            cards.append(line)
    if not settings or not measures:
        raise ValueError("missing analysis or measurements")
    return cards, settings, measures


def spice_input(deck, engine, step_scale, mixed):
    cards, settings, measures = deck
    body = "\n".join(cards)
    probes = list(dict.fromkeys(p for pins, _ in measures.values() for p in pins))
    xyce = engine == "xyce"
    ac = "freq" in settings
    cmg = "level=111" in body
    if cmg and not xyce:
        body = re.sub(r"^M(\S+\s+\S+\s+\S+\s+\S+\s+\S+\s+[np]f\s)", r"N\1",
                      body, flags=re.M)
        body = body.replace("nmos (level=111", "bsimcmg_111 (type=1")
        body = body.replace("pmos (level=111", "bsimcmg_111 (type=-1")
    lines = [body]
    if ac:
        freq = settings["freq"]
        if not xyce:
            lines.append(".options reltol=1e-9 vntol=1e-10 abstol=1e-14")
        lines.append(f".ac lin 1 {freq} {freq}")
    else:
        dt = number(settings["maxstep"]) * step_scale
        if xyce:
            lines.append(".options timeint method=trap reltol=1e-6 abstol=1e-13")
        else:
            # Keep the original fabric settings fixed for both integration methods.
            tol = ("reltol=1e-6 abstol=1e-12 vntol=1e-8 chgtol=1e-18" if mixed else
                   "reltol=1e-7 abstol=1e-13 vntol=1e-9 chgtol=1e-22")
            lines.append(f".options method={engine} maxord=2 {tol}")
        lines.append(f".tran {dt:.12g} {settings['to']} 0 {dt:.12g}")
    if xyce:
        mode = "ac" if ac else "tran"
        lines.append(f".print {mode} format=csv precision=17 " + " ".join(probes))
    else:
        lines.append(".control")
        if cmg:
            lines.append("pre_osdi ./model.osdi")
        lines += ["set numdgt=17", "set wr_singlescale", "set wr_vecnames",
                  "run", "wrdata wave.dat " + " ".join(probes), "quit", ".endc"]
    return "\n".join([*lines, ".end", ""]), probes


def scalar(times, values, args):
    """Piecewise linear interpolation on strictly increasing, complete samples."""
    def sample(t):
        i = bisect_right(times, t) - 1
        if i == len(times) - 1:
            return values[-1]
        fraction = (t - times[i]) / (times[i + 1] - times[i])
        return values[i] + fraction * (values[i + 1] - values[i])

    if set(args) == {"at"}:
        t = number(args["at"])
        if t < 0 or t > times[-1] * (1 + 1e-12):
            raise ValueError(f"sample out of range at {t}")
        return sample(t)
    if set(args) == {"integral"}:
        return math.fsum((b - a) * (x + y) / 2
                         for (a, b), (x, y) in zip(pairwise(times), pairwise(values)))
    lo, hi = number(args.get("from", "0")), number(args["to"]) if "to" in args else times[-1]
    if not 0 <= lo < hi <= times[-1] * (1 + 1e-12):
        raise ValueError(f"invalid window [{lo}, {hi}]")
    flags = set(args) - {"from", "to"}
    if flags in ({"min"}, {"max"}):
        points = [sample(lo), sample(hi)]
        points.extend(v for t, v in zip(times, values) if lo < t < hi)
        return min(points) if "min" in args else max(points)
    if flags in ({"level", "rise"}, {"level", "fall"}):
        rise = "rise" in args
        if args["rise" if rise else "fall"] != "1":
            raise ValueError("only first crossings are supported")
        level = number(args["level"])
        for (a, b), (x, y) in zip(pairwise(times), pairwise(values)):
            if (rise and x < level <= y) or (not rise and x > level >= y):
                t = a + (b - a) * (level - x) / (y - x)
                if lo <= t <= hi:
                    return t
        return None
    raise ValueError(f"unknown measurement {args}")


def read_wave(path, engine, probes, settings, measures):
    """Reject partial solves, missing probes and Xyce frequency-column mismatches."""
    ac = "freq" in settings
    xyce = engine == "xyce"
    expected = ["time", *probes]
    if ac:
        if xyce:
            expected = ["freq", *(f"{k}({p})" for p in probes for k in ("re", "im"))]
        else:
            expected = ["frequency", *(p for p in probes for _ in range(2))]
    with path.open() as stream:
        header = stream.readline().lower().replace(",", " ").split()
        if header != expected:
            raise ValueError(f"expected {expected}, received {header}")
        rows = []
        for line in stream:
            row = list(map(float, line.replace(",", " ").split()))
            if len(row) != len(header) or not all(map(math.isfinite, row)):
                raise ValueError(f"invalid reference row {len(rows) + 1}")
            rows.append(row)
    result = {}
    if ac:
        if len(rows) != 1 or not math.isclose(rows[0][0], number(settings["freq"]), rel_tol=1e-12):
            raise ValueError("missing or incorrect AC frequency")
        values = dict(zip(probes, map(complex, rows[0][1::2], rows[0][2::2])))
        for name, (pins, args) in measures.items():
            z = values[pins[0]] - (values[pins[1]] if len(pins) > 1 else 0)
            if set(args) not in ({"mag"}, {"phase"}):
                raise ValueError(f"unknown AC measurement {args}")
            result[name] = abs(z) if "mag" in args else math.degrees(cmath.phase(z))
        return result
    times = [row[0] for row in rows]
    if (len(times) < 2 or times[0] != 0 or any(a >= b for a, b in pairwise(times))
            or not math.isclose(times[-1], number(settings["to"]), rel_tol=1e-12)):
        raise ValueError(f"incomplete or unordered reference, last time {times[-1:]}")
    for name, (pins, args) in measures.items():
        i = header.index(pins[0])
        j = header.index(pins[1]) if len(pins) > 1 else None
        values = [row[i] - (row[j] if j else 0) for row in rows]
        result[name] = scalar(times, values, args)
    return result
