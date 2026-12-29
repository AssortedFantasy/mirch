"""Explore Mirch traces, Bode plots and step families in a self-contained HTML file."""
from array import array
import argparse
import base64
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
    scalar = {}
    for line in rows:
        if not line.strip():
            continue
        row = json.loads(line)
        case = row.get("case", "default")
        if row["solve"] != "ok":
            raise ValueError(f"case {case} failed. {row.get('error', row['solve'])}")
        if row["status"] != "ok":
            notes.append(f"Case {case} is {row['status']}")
        tag = "" if case == "default" else f"#{case}"
        settings = row.get("step", {})
        if axis or ("sweep" not in row and settings):
            if not settings:
                raise ValueError("--axis requires .step cases with scalar measurements")
            name = axis or next(iter(settings))
            value = number(settings.pop(name))
            group = scalar.setdefault((name, legend(settings)), [])
            group.append((value, row))
            continue
        label = f"{tag}  {legend(settings)}".strip()
        if "wave_s_v" in row:
            x, y = zip(*row["wave_s_v"], strict=True)
            yield ("time", "s", False), label, array("d", map(number, x)), [
                (row["probe"], "V", array("d", map(number, y)))]
            continue
        if "sweep" not in row:
            raise ValueError("no sweep or wave_s_v. Use --trace for transients or pss --wave --json")
        sweep = row["sweep"]
        xaxis = (sweep["source"], sweep["unit"], sweep.get("scale") in ("dec", "oct"))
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
    for (name, label), pairs in scalar.items():
        # These are independent design points. Label repeat values as
        # distinct samples in input order, never connect across a miss.
        pairs.sort(key=lambda pair: pair[0])
        x, points = zip(*pairs)
        yield (name, "°C" if name == "temp" else "", False), label, array("d", x), list(measurements(points))


def read(path, axis, notes):
    with path.open("rb") as stream:
        is_json = stream.read(512).removeprefix(b"\xef\xbb\xbf").lstrip().startswith(b"{")
    if is_json:
        with path.open(encoding="utf-8-sig") as stream:
            yield from replies(stream, axis, notes)
        return
    if axis:
        raise ValueError("--axis requires .step JSON")
    data = rows(path)
    columns = next(data)
    values = [array("d") for _ in columns]
    for row in data:
        for column, item in zip(values, row):
            column.append(item)
    yield ("time", "s", False), "", values[0], [
        (*signal(name), y) for name, y in zip(columns[1:], values[1:])]


def encode(values):
    if sys.byteorder != "little":
        values.byteswap()
    return base64.b64encode(values).decode("ascii")


def payload(args):
    notes, groups = [], []
    axis = None
    found = set()
    for path in args.files:
        for xaxis, tag, x, signals in read(path, args.axis, notes):
            if not x:
                raise ValueError(f"no samples in {path}")
            if axis and xaxis[:2] != axis[:2]:
                raise ValueError(f"different horizontal axes {axis[0]} and {xaxis[0]}")
            axis = axis or xaxis
            if x[-1] < x[0]:
                x.reverse()
                for _, _, y in signals:
                    y.reverse()
            if any(a > b for a, b in itertools.pairwise(x)):
                raise ValueError(f"nonmonotone {xaxis[0]} in {path}")
            if len(args.files) > 1:
                tag = f"{path.name}  {tag}".strip()
            traces = []
            for name, unit, y in signals:
                if args.only and name not in args.only:
                    continue
                found.add(name)
                gaps = sum(math.isnan(v) for v in y)
                if gaps:
                    notes.append(f"{tag} {name} has {gaps} missing samples")
                traces.append(dict(name=name, unit=unit, y=encode(y)))
            if traces:
                groups.append(dict(tag=tag, x=encode(x), traces=traces))
    missing = set(args.only) - found
    if missing:
        raise ValueError("missing signals " + ", ".join(sorted(missing)))
    if not groups:
        raise ValueError("no plottable data")
    return dict(title=args.title or args.files[0].name, axis=axis, groups=groups, notes=notes)


def main():
    cli = argparse.ArgumentParser(prog="mirch plot", description=__doc__, epilog=
        "Examples: mirch plot rise.csv --only 'v(out)'   ·   mirch plot band.jsonl -o band.html")
    cli.add_argument("files", type=Path, nargs="+", metavar="FILE",
                     help="Mirch trace (CSV, .raw, .npy), AC/DC sweep JSON, pss --wave JSON or .step JSONL")
    cli.add_argument("-o", "--output", type=Path, help="new file (default FILE.html)")
    cli.add_argument("--only", action="append", default=[], metavar="NAME",
                     help="include one signal by name, repeatable")
    cli.add_argument("--axis", help="plot scalar .step measurements against this step variable")
    cli.add_argument("--title", help="label the plot")
    args = cli.parse_args()
    output = args.output or Path(str(args.files[0]) + ".html")
    try:
        data = payload(args)
        template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
        # Encode '<' even in inert JSON to prevent a data string from
        # terminating the script element. All labels render as text.
        content = json.dumps(data, separators=(",", ":"), allow_nan=False).replace("<", r"\u003c")
        with output.open("x", encoding="utf-8") as stream:
            stream.write(template.replace("/*TRACE_DATA*/", content))
        print(output)
    except (OSError, ValueError, TypeError, OverflowError, KeyError, AttributeError) as exc:
        cli.error(str(exc))


if __name__ == "__main__":
    main()
