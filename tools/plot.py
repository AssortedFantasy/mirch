"""Explore Mirch traces, Bode plots and step families in a self-contained HTML file."""
from array import array
from collections import Counter
import argparse
import base64
import bisect
import itertools
import json
import math
from pathlib import Path
import re
import sys

from trace_input import rows


def number(value):
    if type(value) not in (int, float) or not math.isfinite(value):
        raise ValueError(f"expected a finite number, got {str(value)[:80]}")
    return value


def signal(name):
    if match := re.fullmatch(r"(.+)\[([^]]+)\]", name):
        return match.groups()
    return name, {"v": "V", "i": "A", "p": "W", "delta_t": "K"}.get(name.partition("(")[0].lower(), "")


def legend(settings):
    return "  ".join(f"{name}={number(value)}" for name, value in settings.items())


def measurements(points):
    keys = list(points[0]["results"])
    if not keys:
        raise ValueError("no curves in sweep. Add a per-point probe such as --ask 'gain vdb(out)'")
    if any(point["results"].keys() != points[0]["results"].keys() for point in points):
        raise ValueError("inconsistent probes across sweep")
    for key in keys:
        unit = points[0]["results"][key]["unit"]
        values = array("d")
        for point in points:
            result = point["results"][key]
            if result["unit"] != unit:
                raise ValueError(f"{key} changed units during sweep")
            values.append(number(result["value"]) if result["status"] == "ok" else math.nan)
        yield key, unit, values


def replies(rows, axis, notes):
    scalar, repeated = {}, Counter()
    for line in rows:
        if not line.strip():
            continue
        row = json.loads(line)
        if not isinstance(row, dict):
            raise ValueError("expected a Mirch JSON object per line")
        case = row.get("case", "default")
        if row["solve"] != "ok":
            raise ValueError(f"case {case} failed. {row.get('error', row['solve'])}")
        if row["status"] != "ok":
            problems = [f"{key} {item['status']}" for key, item in row.get("results", {}).items()
                        if item["status"] != "ok"]
            notes.append(f"Case {case} is {row['status']}  " + ", ".join(problems))
        tag = "" if case == "default" else f"#{case}"
        settings = row.get("step", {})
        if axis or ("sweep" not in row and settings):
            if not settings:
                raise ValueError("--axis requires .step cases with scalar measurements")
            # SPICE step variables are case insensitive. Signal names are not.
            coordinates = {key.lower(): value for key, value in settings.items()}
            if len(coordinates) != len(settings):
                raise ValueError(f"duplicate .step axis in case {case}")
            name = axis.lower() if axis else next(iter(coordinates))
            if name not in coordinates:
                raise ValueError(f"missing .step axis {axis}")
            value = number(coordinates.pop(name))
            label = legend(coordinates)
            # Preserve repeated designs as separate curves. A repeated
            # coordinate must never hide a different answer in a cursor.
            repeated[name, label, value] += 1
            group = scalar.setdefault((name, label, repeated[name, label, value]), [])
            group.append((value, row))
            continue
        label = f"{tag}  {legend(settings)}".strip()
        if "wave_s_v" in row:
            if not row["wave_s_v"]:
                raise ValueError("empty PSS wave")
            x, y = zip(*row["wave_s_v"], strict=True)
            yield ("time", "s", False), label, array("d", map(number, x)), [
                (row["probe"], "V", array("d", map(number, y)))]
            continue
        if "sweep" not in row:
            raise ValueError("no sweep or wave_s_v. Use --trace for transients or pss --wave --json")
        sweep = row["sweep"]
        scale = sweep.get("scale", "lin")  # DC sweeps omit the scale.
        if scale not in ("lin", "dec", "oct"):
            raise ValueError(f"unknown sweep scale {scale!r} in case {case}")
        xaxis = (sweep["source"], sweep["unit"], scale != "lin")
        outer = sweep.get("outer")
        pts = sweep["points"]
        count = sweep["count"] * (outer["count"] if outer else 1)
        if not pts or len(pts) != count:
            raise ValueError(f"expected {count} sweep points, got {len(pts)}")
        for value, group in itertools.groupby(pts, key=lambda pt: pt["outer_value"] if outer else None):
            points = list(group)
            if len(points) != sweep["count"]:
                raise ValueError("incomplete inner sweep")
            extra = f"  {outer['source']}={number(value)} {outer['unit']}" if outer else ""
            x = array("d", (number(p["value"]) for p in points))
            yield xaxis, (label + extra).strip(), x, list(measurements(points))
    for (name, label, repeat), pairs in scalar.items():
        pairs.sort(key=lambda pair: pair[0])
        x, points = zip(*pairs)
        if repeat > 1:
            label = f"{label}  repeat {repeat}".strip()
        # Step parameter values have no dimension in the JSON reply.
        yield (name, "", False), label, array("d", x), list(measurements(points))


def read(path, axis, notes, only):
    with path.open("rb") as stream:
        head = stream.read(4096).removeprefix(b"\xef\xbb\xbf")
        while head.isspace():
            head = stream.read(4096)
        is_json = head.lstrip().startswith(b"{")
    if is_json:
        with path.open(encoding="utf-8-sig") as stream:
            yield from replies(stream, axis, notes)
        return
    if axis:
        raise ValueError("--axis requires .step JSON")
    data = rows(path)
    columns = next(data)
    x = array("d")
    keep = [(i, signal(col), array("d")) for i, col in enumerate(columns[1:], 1)
            if not only or signal(col)[0] in only]
    for row in data:
        x.append(row[0])
        for i, _, samples in keep:
            samples.append(row[i])
    yield ("time", "s", False), "", x, [(*name, y) for _, name, y in keep]


def encode(values):
    if sys.byteorder != "little":
        values.byteswap()
    return base64.b64encode(values).decode("ascii")


def seconds(text):
    duration = re.fullmatch(r"([+]?(?:[0-9]+(?:\.[0-9]*)?|\.[0-9]+)(?:[eE][+-]?[0-9]+)?)([munpf]s?|s)?", text)
    if duration is None:
        raise argparse.ArgumentTypeError("give seconds or a duration like 250ps")
    scale = (duration[2] or "").removesuffix("s")
    value = float(duration[1]) * {"": 1, "m": 1e-3, "u": 1e-6, "n": 1e-9, "p": 1e-12, "f": 1e-15}[scale]
    if not math.isfinite(value):
        raise argparse.ArgumentTypeError("expected a finite duration")
    return value


def windows(x, args, notes, name):
    # Calculate each boundary from the original clock. Repeated addition
    # of the UI can drift far enough to omit the final sample.
    period, origin = args.eye, args.origin or 0
    if period < 10000 * math.ulp(max(abs(x[0]), abs(x[-1]), origin)):
        raise ValueError("eye period too small for the precision of these timestamps")
    first = max(0, math.ceil((x[0]-origin)/period))
    last = math.floor((x[-1]-origin)/period)
    if last-first < 2:
        raise ValueError(f"{name} needs two complete unit intervals for an eye")
    if last-first > 4097:
        raise ValueError("more than 4096 eye overlays. Select a shorter --trace-window or later --origin")
    result = []
    gap = 0.0
    for k in range(first, last-1):
        a, b = origin+k*period, origin+(k+2)*period
        i, j = bisect.bisect_left(x, a), bisect.bisect_right(x, b)
        if i == j:
            raise ValueError(f"{name} has an entire eye window without samples. Refine the step limit")
        gap = max(gap, x[i]-a, b-x[j-1])
        for n in range(i+1, j):
            gap = max(gap, x[n]-x[n-1])
        result.append((a, i, j))
    if gap > period*.05:
        notes.append(f"{name} largest sample interval {gap/period:.4g} UI. "
                     "Refine the time grid. Segments over 0.1 UI are disconnected.")
    return dict(windows=result, gap=gap)


def payload(args):
    notes, groups = [], []
    axis = None
    for path in args.files:
        start = len(groups)
        missing = set(args.only)
        for xaxis, tag, x, signals in read(path, args.axis, notes, args.only):
            if not x:
                raise ValueError(f"no samples in {path}")
            if x[-1] < x[0]:
                x.reverse()
                for _, _, y in signals:
                    y.reverse()
            if any(a >= b for a, b in itertools.pairwise(x)):
                raise ValueError(f"nonmonotone {xaxis[0]} in {path}")
            if len(args.files) > 1:
                tag = f"{path.name}  {tag}".strip()
            traces = []
            for name, unit, y in signals:
                if args.only and name not in args.only:
                    continue
                missing.discard(name)
                gaps = sum(math.isnan(v) for v in y)
                if gaps:
                    notes.append(f"{tag} {name} has {gaps} missing samples")
                traces.append(dict(name=name, unit=unit, y=encode(y)))
            if traces:
                if axis and xaxis[:2] != axis[:2]:
                    raise ValueError(f"different horizontal axes {axis[0]} and {xaxis[0]}")
                if axis and xaxis[2] != axis[2]:
                    raise ValueError(f"cannot mix linear and logarithmic scales on {xaxis[0]}")
                axis = xaxis
                extra = {}
                if args.eye:
                    if xaxis[:2] != ("time", "s"):
                        raise ValueError("--eye requires a time trace")
                    extra = windows(x, args, notes, path.name)
                groups.append(dict(tag=tag, x=encode(x), traces=traces, **extra))
        if missing:
            raise ValueError(f"{path} missing signals " + ", ".join(sorted(missing)))
        if start == len(groups):
            raise ValueError(f"{path} has no plottable data")
    return dict(title=args.title or args.files[0].name, axis=axis, groups=groups, notes=notes, eye=args.eye)


def main():
    cli = argparse.ArgumentParser(
        prog="mirch plot", description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""From the checkout, with two new output paths
  mirch run examples/filter.mi --experiment charge --trace rise.csv
  mirch plot rise.csv --only 'v(out)' -o rise.html

For a sweep use mirch plot band.jsonl -o band.html. See docs/plot.md.""")
    cli.add_argument("files", type=Path, nargs="+", metavar="FILE",
                     help="Mirch trace (CSV, .raw, .npy), AC/DC sweep JSON, pss --wave JSON or .step JSONL")
    cli.add_argument("-o", "--output", type=Path, help="new file (default FILE.html)")
    cli.add_argument("--only", action="append", default=[], metavar="NAME",
                     help="include a signal by name, required somewhere in each file (repeatable)")
    cli.add_argument("--axis", help="plot scalar .step measurements against this step variable (case insensitive)")
    cli.add_argument("--title", help="label the plot")
    cli.add_argument("--eye", type=seconds, metavar="PERIOD",
                     help="overlay two unit intervals per window, e.g. --eye 250ps")
    cli.add_argument("--origin", type=seconds, metavar="TIME",
                     help="first clock edge for --eye (default 0s)")
    args = cli.parse_args()
    if args.eye is not None and args.eye <= 0:
        cli.error("--eye period must be positive")
    if args.origin is not None and args.eye is None:
        cli.error("--origin requires --eye")
    output = args.output or Path(str(args.files[0]) + ".html")
    try:
        data = payload(args)
        template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
        # Encode '<' even in inert JSON to prevent a data string from
        # terminating the script element. All labels render as text.
        before, after = template.split("/*TRACE_DATA*/")
        with output.open("x", encoding="utf-8") as stream:
            stream.write(before)
            for part in json.JSONEncoder(separators=(",", ":"), allow_nan=False).iterencode(data):
                stream.write(part.replace("<", r"\u003c"))
            stream.write(after)
        print(output)
    except (OSError, ValueError, TypeError, OverflowError, KeyError, AttributeError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
