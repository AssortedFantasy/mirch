"""Per-case analysis selectors and validation of non-scalar replies."""

from math import hypot, isclose, isfinite


def _arguments(label, values, count):
    if isinstance(values, str):
        raise ValueError(f"Expected {count} arguments for {label}")
    words = tuple(map(str, values))
    if len(words) != count or not all(words):
        raise ValueError(f"Expected {count} arguments for {label}")
    return (label, *words)


def _many(values):
    if isinstance(values, (str, int, float)):
        return (values,)
    return values


def dc(source, start, stop, step, outer):
    args = _arguments("--dc", (source, start, stop, step), 4)
    if outer is not None:
        args += _arguments("outer", outer, 4)[1:]
    return args


def stb(probe, diff_probe, common_mode, band, wrt):
    if (probe is None) == (diff_probe is None) or common_mode and diff_probe is None:
        raise ValueError("Choose probe or diff_probe, with common_mode only for a pair")
    args = ["--stb"]
    if diff_probe is None:
        if not isinstance(probe, str) or not probe:
            raise ValueError("Expected a probe name")
        args.extend(("--probe", probe))
    else:
        pair = diff_probe.split(",") if isinstance(diff_probe, str) else tuple(diff_probe)
        if len(pair) != 2 or not all(isinstance(p, str) and p and "," not in p for p in pair):
            raise ValueError("Expected two probe names")
        args.extend(("--diff-probe", ",".join(pair)))
        if common_mode:
            args.append("--common-mode")
    if band is not None:
        args.extend(_arguments("--band", band, 3))
    for field in _many(wrt):
        args.extend(_arguments("--wrt", (field,), 1))
    return tuple(args)


def ports(specs, freq, linear, band):
    args = ["--ports"]
    if not specs or not all(isinstance(s, str) and s for s in specs):
        raise ValueError("Provide one or more 'POS,NEG,Z' ports")
    if sum(x is not None for x in (freq, linear, band)) > 1:
        raise ValueError("Choose one frequency list, linear grid or logarithmic band")
    for spec in specs:
        args.extend(("--port", spec))
    if freq is not None:
        frequencies = tuple(_many(freq))
        if not frequencies:
            raise ValueError("Expected at least one port frequency")
        for value in frequencies:
            args.extend(("--freq", str(value)))
    for flag, grid in (("--linear", linear), ("--band", band)):
        if grid is not None:
            args.extend(_arguments(flag, grid, 3))
    return tuple(args)


def noise(source, band, observe, contributors, sampled, kelvin, mute, inject, cross,
          differences, aperture, reference, source_resistor):
    args = ["--noise"]
    for flag, value in (("--input", source), ("--kelvin", kelvin), ("--aperture", aperture),
                        ("--reference", reference), ("--source-resistor", source_resistor)):
        if value is not None:
            args.extend(_arguments(flag, (value,), 1))
    if band is not None:
        args.extend(_arguments("--band", band, 3))
    for flag, values in (("--observe", observe), ("--mute-noise", mute)):
        for value in _many(values):
            args.extend(_arguments(flag, (value,), 1))
    for flag, pairs, size in (("--cross", cross, 2), ("--inject-current-noise", inject, 2),
                              ("--difference", differences, 3)):
        for pair in pairs:
            args.extend(_arguments(flag, pair, size))
    if contributors:
        args.append("--contributors")
    if sampled:
        args.append("--sampled")
    return tuple(args)


def _number(value):
    return type(value) in (int, float) and isfinite(value)


def _ports(row, args):
    ports = row["ports"]
    size = len(ports)
    if not size or size != args.count("--port") or not row["points"]:
        return False
    names = [args[i+1].split(",")[:2] for i, arg in enumerate(args) if arg == "--port"]
    if names != [[p["p"], p["n"]] for p in ports]:
        return False
    if not all(_number(p["ohms"]) and p["ohms"] > 0 for p in ports):
        return False
    for point in row["points"]:
        matrix = point["s"]
        if not (_number(point["hz"]) and point["hz"] > 0 and len(matrix) == size):
            return False
        for receiver in matrix:
            if len(receiver) != size or any(len(z) != 2 or not all(map(_number, z)) for z in receiver):
                return False
    return row["status"] == "ok"


def _name(row, name):
    exact = (row.get("record", {}).get("request", {}).get("dialect") == "mi"
             or row.get("derivative_scope", {}).get("parameter", "").startswith("checked_"))
    return name if exact or not name.isascii() else name.lower()


def _noise(row, args):
    complete = row["status"] == "ok"
    if "--difference" in args:
        values = row["differences"]
        return (len(values) == args.count("--difference") and row["unit"] == "V"
                and all((_number(p["rms"]) if p["status"] == "ok" else p["rms"] is None)
                        for p in values)
                and complete == all(p["status"] == "ok" for p in values))
    if row["input_unit"] not in ("V", "A") or not row["results"]:
        return False
    source = args[args.index("--input")+1]
    if _name(row, source) != _name(row, row["input"]):
        return False
    observed = [_name(row, args[i+1]) for i, a in enumerate(args) if a == "--observe"]
    if observed and observed != [_name(row, k) for k in row["results"]]:
        return False
    if "record" in row:
        probes = row["record"]["experiment"]["queries"]
        expected = {q["name"]: q["unit"] for q in probes
                    if not observed or _name(row, q["name"]) in observed}
        if expected != {k: trace["unit"] for k, trace in row["results"].items()}:
            return False
    for trace in row["results"].values():
        if trace["unit"] not in ("V", "A") or not trace["points"]:
            return False
        for point in trace["points"]:
            if not all(_number(point[k]) for k in ("hz", "gain_real", "gain_imag", "output_psd")):
                return False
            if point["hz"] <= 0 or point["output_psd"] < 0:
                return False
            value = point["input_psd"]
            if value is None:
                if complete or point["input_status"] == "ok":
                    return False
            elif not _number(value) or value < 0:
                return False
        if len(trace["points"]) > 1:
            for name in ("input_rms", "output_rms"):
                if not (trace[name] is None and not complete) and not _number(trace[name]):
                    return False
    return True


def _stb(row, args):
    mode = "single" if "--probe" in args else "common" if "--common-mode" in args else "differential"
    if (row["analysis"] != "stb" or row["status"] != "ok" or row["method"] != "tian"
            or row["mode"] != mode or not row["points"]):
        return False
    names = [row["probe"]] if mode == "single" else [row["probe"], row["second_probe"]]
    flag = "--probe" if mode == "single" else "--diff-probe"
    if names != args[args.index(flag)+1].split(","):
        return False
    if "--band" in args:
        count = args[args.index("--band")+3]
        if count.isdecimal() and len(row["points"]) != int(count):
            return False
    elif len(row["points"]) != 1:
        return False
    previous = 0
    for p in row["points"]:
        if not all(_number(p[k]) for k in ("hz", "real", "imag", "mag")) or p["hz"] <= previous:
            return False
        if not isclose(p["mag"], hypot(p["real"], p["imag"]), rel_tol=1e-12):
            return False
        previous = p["hz"]
    for kind, frequency, margin in (("unity", "unity_hz", "phase_margin_deg"),
                                    ("phase", "phase_crossover_hz", "gain_margin_db")):
        hits = row[kind+"_crossings"]
        if not all(_number(h["hz"]) and _number(h[margin]) and h["direction"] for h in hits):
            return False
        status = row[kind+"_status"]
        if (status == "none_in_band") != (not hits) or (status == "multiple") != (len(hits) > 1):
            return False
        if status == "unique":
            if len(hits) != 1 or row[frequency] != hits[0]["hz"] or row[margin] != hits[0][margin]:
                return False
        elif row[frequency] is not None or row[margin] is not None:
            return False
    fields = [args[i+1] for i, arg in enumerate(args) if arg == "--wrt"]
    if fields:
        slopes = row["phase_margin_gradient"]
        if row["unity_status"] == "unique" and row["unity_crossings"][0]["direction"] == "falling":
            return isinstance(slopes, dict) and list(slopes) == fields and all(map(_number, slopes.values()))
        return slopes is None
    return True


def valid_report(row, args):
    """Validate against the requested command even when recording is off."""
    if row["status"] not in ("ok", "incomplete"):
        return False
    if args[0] == "--bias":
        devices = row["devices"]
        return (row["analysis"] == "bias" and row["status"] == "ok" and _number(row["temp_c"])
                and isinstance(devices, dict)
                and (len(args) == 1 or [_name(row, k) for k in devices] == [_name(row, args[1])])
                and all(isinstance(d["terminals"], dict) and isinstance(d["type"], str)
                        for d in devices.values()))
    if args[0] == "--stb":
        return _stb(row, args)
    if not isinstance(row["stats"]["method"], str):
        return False
    if args[0] == "--ports":
        return row["analysis"] == "scattering" and _ports(row, args)
    return row["analysis"] == "noise" and _noise(row, args)
