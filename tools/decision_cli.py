"""Turn a designer's requested differences into a Mirch comparison plan."""

import json
import os
from pathlib import Path
import subprocess

from tools.cli_errors import Once, Parser, validate_threads
from mirch._worker import arguments


def options(binary):
    parser = Parser(
        prog="mirch compare", error_fields={"winner": None},
        description="Compare transient measurements. A margin is the smallest useful improvement.",
        epilog="Example: compare chain.cir --vary C6.c 10f 20f --minimize t50 1ps "
               "--energy charge Vdd 1fJ. See bench/decision/README.md for JSON plans.",
        allow_abbrev=False)
    parser.add_argument("input", help=".cir or .mi deck, or JSON plan (use - for JSON stdin)")
    dialect = parser.add_mutually_exclusive_group()
    dialect.add_argument("--mi", action="store_true", help="use checked units even without a .mi extension")
    dialect.add_argument("--legacy", action="store_true", help="skip a SPICE title and use historical scales")
    parser.add_argument("--experiment", action=Once, help="select a named .mi experiment")
    parser.add_argument("--ask", action="append", default=[], metavar="MEASUREMENT",
                        help="add a measurement to every design using the deck's syntax")
    edits = parser.add_argument_group("alternatives")
    edits.add_argument("--vary", nargs="+", metavar="ITEM", help="field followed by two or more values")
    edits.add_argument("--a", nargs="+", metavar="NAME=VALUE", help="first design edits, default unchanged")
    edits.add_argument("--b", nargs="+", metavar="NAME=VALUE", help="second design edits")
    edits.add_argument("--earlier", nargs=3, metavar=("PROBE1", "PROBE2", "MARGIN"),
                       help="compare two crossing times in one design")
    goals = parser.add_argument_group("goals")
    for option in ("minimize", "maximize"):
        goals.add_argument("--" + option, nargs=2, action="append", default=[], metavar=("MEASURE", "MARGIN"))
    for option in ("at-most", "at-least"):
        goals.add_argument("--" + option, nargs=2, action="append", default=[], metavar=("MEASURE", "LIMIT"),
                           help="require this limit before comparing objectives")
    goals.add_argument("--energy", nargs=3, action="append", default=[], metavar=("CHARGE", "SOURCE", "MARGIN"),
                       help="minimize energy delivered by a constant voltage source")
    goals.add_argument("--model", nargs=2, action="append", default=[], metavar=("GOAL", "ALLOWANCE"),
                       help="absolute uncertainty per design, e.g. --model t50 1fs")
    fmt = parser.add_mutually_exclusive_group()
    fmt.add_argument("--json", action="store_true", help="return all results in JSON (default for plans)")
    fmt.add_argument("--explain", "--text", action="store_true", help="show a readable comparison (default for decks)")
    parser.add_argument("--all", action="store_true", help="run every design through every refinement level")
    advanced = parser.add_argument_group("engine controls")
    advanced.add_argument("--mirch", type=Path, default=binary)
    advanced.add_argument("--threads", metavar="N", action=Once,
                          help="limit compact-model threads in inspection and simulation")
    advanced.add_argument("--osdi", metavar="FILE", action="append", default=[],
                          help="load one trusted compact model library during inspection and simulation")
    advanced.add_argument("--timeout", type=float, default=120, help="seconds per batch")
    advanced.add_argument("--reuse", action="store_true", help="reuse deck elaboration where possible")
    advanced.add_argument("--race", action="append", default=[], metavar="TX,TY",
                          help="ask --logic to refine two crossing probes together")
    mode = advanced.add_mutually_exclusive_group()
    for option in ("feed", "generic", "fold", "logic", "memory", "extract"):
        mode.add_argument("--" + option, action="store_const", const="--" + option, dest="mode")
    args = parser.parse_args()
    validate_threads(parser, args.threads)
    args.direct = any((args.vary, args.a, args.b, args.earlier,
                       args.minimize, args.maximize, args.energy, args.model, args.at_most, args.at_least))
    args.typed = args.mi or args.input.endswith(".mi")
    args.binding = ["--mi"] if args.mi else ["--legacy"] if args.legacy else []
    for library in args.osdi:
        args.binding.extend(["--osdi", library])
    if args.experiment is not None:
        args.binding.extend(["--experiment", args.experiment])
    for question in args.ask:
        args.binding.extend(["--ask", question])
    return args


def canonical(args, name):
    return name if args.typed else name.lower()


def edits(items):
    values = {}
    for token in items:
        key, sep, value = token.partition("=")
        if not sep or not key or not value or key in values:
            raise ValueError(f"expected unique NAME=VALUE edits, got {token}")
        values[key] = value
    return {"set": values}


ALTERNATIVES = ("for a deck, supply --vary or --b with a goal such as --minimize, "
                "or use --earlier to compare crossings")


def alternatives(args):
    if args.earlier:
        x, y, _ = args.earlier
        if (canonical(args, x) == canonical(args, y) or args.vary or args.a or args.b
                or args.minimize or args.maximize or args.energy or args.at_most or args.at_least):
            raise ValueError("--earlier compares two different probes on one unchanged deck")
        return {x: {}, y: {}}
    if args.vary:
        field, *values = args.vary
        if len(values) < 2 or len(set(values)) != len(values) or args.a or args.b:
            raise ValueError("use --vary FIELD VALUE1 VALUE2 ... with distinct values, or --a and --b")
        return {f"{field}={v}": {"set": {field: v}} for v in values}
    if not args.b:
        raise ValueError(ALTERNATIVES)
    return {"A": edits(args.a or []), "B": edits(args.b)}


def invoke(args, *tokens):
    # The quantity parser checks MIRCH_THREADS but takes no --threads.
    env = dict(os.environ, MIRCH_THREADS=args.threads) if args.threads else None
    result = subprocess.run([args.mirch.absolute(), *tokens], timeout=args.timeout,
                            text=True, capture_output=True, env=env)
    if result.returncode:
        raise ValueError(result.stderr.strip() or f"Mirch exited {result.returncode}")
    return result.stdout


def inspect(args, cases, inputs, read):
    controls, queries, sources, imports = [], {}, {}, {}
    root = str(Path(args.input).absolute())
    for case, spec in cases.items():
        edits = [f"{k}={v}" for k, v in spec.get("set", {}).items()]
        # A large deck can return megabytes per case. Consume one inspection
        # before requesting the next, sharing one process across all designs.
        (row, _), = read({arguments(root, edits): [case]})
        if row["status"] != "ok" or row["solve"] != "not_run":
            error = row.get("error", {})
            raise ValueError(f"{case} inspection {error.get('code', '')} "
                             f"{error.get('message', 'unexpected solver reply')}")
        inputs.check(row, root, f"{case} inspection")
        if models := row.get("model_imports"):
            # Edits alone omit every alias left on its declared section.
            digests = {item["path"]: item["sha256"] for item in row["record"]["inputs"]}
            imports[case] = {name: dict(model, sha256=digests[model["path"]])
                             for name, model in models.items()}
            for alias, paths in row.get("model_includes", {}).items():
                imports[case][alias]["includes"] = [
                    dict(path=path, sha256=digests[path]) for path in paths]
        observations = row["queries"] + [dict(q, metric="derived") for q in row.get("derived", [])]
        if row["analysis"] != "tran":
            raise ValueError("comparison currently requires a transient deck")
        if controls and observations != queries:
            raise ValueError(f"{case} changes measurement definitions. Check thresholds and windows.")
        queries = observations
        controls.append((row["rtol"], row["atol"], min(row["stop"], row["maxstep"] or row["stop"])))
        sources[case] = {canonical(args, k): v for k, v in row["dc_voltages"].items()}
    # Never relax a supplied control, even if its value depends on an edited parameter.
    rtol, atol, step = map(min, zip(*controls))
    # Half-decade tolerance changes reduce the chance of jumping past the
    # useful regime into a Newton stall. Allow four decades for a close call.
    levels = [dict(rtol=rtol/10**(i/2), atol=atol/10**(i/2), maxstep=step/2**i)
              for i in range(9)]
    return levels, {q["name"]: q for q in queries}, sources, imports


def build(args, inputs, read):
    cases = alternatives(args)
    if args.input == "-":
        raise ValueError("direct comparisons require a deck path. Use - for a JSON plan on stdin")
    levels, queries, sources, imports = inspect(args, cases, inputs, read)
    spelling = {canonical(args, name): name for name in queries}
    goals = {}
    amounts = []

    def add(key, probe, prefer, margin, *, energy=None):
        if any(canonical(args, k) == canonical(args, key) for k in goals):
            raise ValueError(f"duplicate goal {key}")

        def lookup(name):
            if canonical(args, name) not in spelling:
                raise ValueError(f"unknown measurement {name}. Choose from {', '.join(queries)}")
            return spelling[canonical(args, name)]

        if isinstance(probe, dict):
            probe = {case: lookup(value) for case, value in probe.items()}
            names = list(probe.values())
        else:
            probe = lookup(probe)
            names = [probe]
        first = queries[names[0]]
        unit = first["unit"]
        goal = dict(probe=probe, unit=unit)
        bound = prefer in ("at_most", "at_least")
        if not bound:
            goal["prefer"] = prefer
        if args.earlier and any(queries[k]["metric"] not in ("rise", "fall") for k in names):
            raise ValueError("--earlier needs two rising or falling crossing measurements")
        if energy:
            if (first["metric"] != "integral"
                    or canonical(args, first["probe"]) != canonical(args, f"i({energy})")):
                raise ValueError(f"{names[0]} must integrate i({energy})")
            factors = {}
            for case, devices in sources.items():
                if canonical(args, energy) not in devices:
                    raise ValueError(f"{case} requires a constant independent voltage source {energy}")
                factors[case] = -devices[canonical(args, energy)]
            goal.update(output_unit="J", factor=factors)
        goals[key] = goal
        amounts.append((key, prefer if bound else "margin", margin))

    for key, margin in args.minimize:
        add(key, key, "min", margin)
    for key, margin in args.maximize:
        add(key, key, "max", margin)
    for probe, source, margin in args.energy:
        add(source + ".energy", probe, "min", margin, energy=source)
    if args.earlier:
        add("arrival", {case: case for case in cases}, "min", args.earlier[-1])
    if not goals:
        raise ValueError("supply --minimize, --maximize or --energy with a useful margin")
    for key, limit in args.at_most:
        add(key, key, "at_most", limit)
    for key, limit in args.at_least:
        add(key, key, "at_least", limit)
    for key, value in args.model:
        key = next((k for k in goals if canonical(args, k) == canonical(args, key)), key)
        if key not in goals:
            raise ValueError(f"unknown goal {key}. Choose from {', '.join(goals)}")
        amounts.append((key, "model", value))

    literals = [entry[2] for entry in amounts]
    quantities = invoke(args, "--quantity", *literals).splitlines()
    for (key, field, text), line in zip(amounts, quantities, strict=True):
        item = json.loads(line)
        expected = goals[key].get("output_unit", goals[key]["unit"])
        if item["unit"] != expected:
            raise ValueError(f"{key} expected {expected} for {field}, got {text}")
        if field in goals[key]:
            raise ValueError(f"duplicate {field} on {key}")
        goals[key][field] = item["value"]
    plan = dict(deck=args.input, cases=cases, goals=goals, levels=levels)
    return plan, queries, imports


def display(value, unit, reference=None, *, digits=5):
    scales = ((1, ""), (1e-3, "m"), (1e-6, "µ"), (1e-9, "n"), (1e-12, "p"),
              (1e-15, "f"), (1e-18, "a"))
    magnitude = abs(reference or value)
    for size, prefix in scales:
        if not magnitude or magnitude >= size or size == 1e-18:
            return f"{value/size:.{digits}g} {prefix}{unit}"


def describe_probe(query):
    signal = query["probe"]
    metric = query["metric"]
    if metric == "derived":
        return signal
    if metric == "value":
        return f"{signal} at {display(query['at'], 's', digits=15)}"
    start, stop = (display(query[k], "s", digits=15) for k in ("from", "to"))
    unit = query.get("signal_unit", "A" if signal.lower().startswith("i(") else "V")
    if metric == "settled":
        band = signal
        if "lower" in query:
            band = display(query["lower"], unit, digits=15) + " ≤ " + band
        if "upper" in query:
            band += " ≤ " + display(query["upper"], unit, digits=15)
        return f"when {band} holds through {stop}, starting the search at {start}"
    if metric not in ("rise", "fall"):
        return f"{metric} of {signal}, {start} to {stop}"
    threshold = display(query["level"], unit, digits=15)
    edge = "rising" if metric == "rise" else "falling"
    return f"{signal}, {edge} crossing #{query['count']} at {threshold}, {start} to {stop}"


def show_sections(result):
    # Two imports of identical library text may select different sections
    # deliberately. Report the actual combination without assuming intent.
    rows = {}
    for case, models in result.get("model_imports", {}).items():
        selected, groups, trees = [], {}, {}
        for alias, model in models.items():
            if "section" in model:
                selected.append(f"{alias}={model['section']}")
                groups.setdefault(model["sha256"], set()).add(model["section"])
            if "includes" in model:
                key = model["sha256"], model.get("section")
                children = tuple(item["sha256"] for item in model["includes"])
                trees.setdefault(key, {}).setdefault(children, []).append(alias)
        if any(len(sections) > 1 for sections in groups.values()):
            selected.append(" (mixed sections of the same library text)")
        for versions in trees.values():
            if len(versions) > 1:
                names = ", ".join(alias for group in versions.values() for alias in group)
                selected.append(f" (different included bytes for {names})")
        if selected:
            rows[case] = " ".join(selected).strip()
    if not rows:
        return
    if len(set(rows.values())) == 1 and len(rows) == len(result["cases"]):
        print(f"Model sections for all cases  {next(iter(rows.values()))}")
        return
    print("Model sections")
    for index, case in enumerate(sorted(rows, key=lambda name: name != result["winner"])):
        if index == 6:
            print(f"  {len(rows)-index} more cases in --json.")
            break
        print(f"  {case}  {rows[case]}")


def explain(result):
    winner = result["winner"]
    if winner:
        print(f"Prefer {winner} under the supplied models.")
    elif result["failures"]:
        print("No selection. Some measurements are unavailable.")
    elif result["insufficient"]:
        print(f"No selection. Too few distinct refinements for {len(result['insufficient'])} designs.")
        for case, count in list(result["insufficient"].items())[:6]:
            short = [g for g, ids in result["goal_levels"][case].items() if len(ids) == count]
            print(f"  {case}  {count} of 3 distinct refinements for {', '.join(short)}")
    elif result["status"] == "infeasible":
        print("No design meets all limits.")
    elif len(result["remaining"]) == 1:
        print(f"No selection. A limit remains unresolved for {result['remaining'][0]}.")
    else:
        print(f"No clear winner among {len(result['remaining'])} remaining alternatives.")
    show_sections(result)
    for key, error in result["failures"].items():
        print(key, error["status"], error["error"])
    # Derived values can change sign under a window edit. Show the primitive
    # measurements as well, once each when several goals share the same inputs.
    queries = result.get("queries", {})
    seen = set()

    def show_probe(name):
        if name in queries and name not in seen:
            seen.add(name)
            query = queries[name]
            print(f"{name} measures {describe_probe(query)}.")
            for child in query.get("inputs", []):
                show_probe(child)

    for goal in result["goals"].values():
        probes = goal["probe"]
        for name in probes.values() if isinstance(probes, dict) else [probes]:
            show_probe(name)
    if list(result["cases"]) == ["A", "B"]:
        for key, case in result["cases"].items():
            settings = " ".join(f"{k}={v}" for k, v in case.get("set", {}).items())
            print(f"{key}  {settings or 'unchanged'}")
    checks = result["checks"]
    for key, goal in result["goals"].items():
        if goal["limit"] is None:
            continue
        unit = goal["output_unit"]
        bound = "≤" if goal["prefer"] == "min" else "≥"
        print(f"Require {key} {bound} {display(goal['limit'], unit, digits=12)}")
        remaining = set(result["remaining"])
        ordered = sorted(checks, key=lambda case: case not in remaining)
        for index, case in enumerate(ordered):
            if index == 6:
                print(f"  {len(ordered)-index} more cases in --json.")
                break
            item = checks[case][key]
            status = item["status"]
            if status == "inconclusive":
                gap = abs(item["value"] - goal["limit"])
                status = ("model uncertainty overlaps" if gap <= (goal["model"] or 0)
                          else "numerically unresolved")
            model = "" if goal["model"] is None else f", model allowance {display(goal['model'], unit)}"
            gap = item["value"] - goal["limit"]
            side = "above" if gap > 0 else "below"
            distance = f"{display(abs(gap), unit)} {side}" if gap else "at the limit"
            print(f"  {case}  {display(item['value'], unit, digits=10)}  ({status}, {distance})"
                  f"  numerical allowance {display(item['numerical'], unit)}{model}")
            if item["crossed_limit"]:
                print("    Estimates crossed the limit during refinement.")
    rows = result["comparisons"]
    order = {name: i for i, name in enumerate(result["cases"])}
    for index, (right, row) in enumerate(rows.items()):
        if index == 6:
            print(f"{len(rows)-index} more comparisons in --json.")
            break
        left = row["against"]
        # Explain a user's edit in request order, irrespective of which case won.
        baseline, edited = sorted((left, right), key=order.get)
        direction = 1 if left == edited else -1
        print(f"{edited} relative to {baseline}" + ("  tradeoff" if row["relation"] == "tradeoff" else ""))
        for key, data in row["goals"].items():
            unit = data["unit"]
            magnitude = max(abs(data["gain"]), data["margin"])
            def show(value):
                return display(value, unit, magnitude)
            gain = data["gain"] * direction
            lower = (gain > 0) == (result["goals"][key]["prefer"] == "min")
            probes = result["goals"][key]["probe"]
            probe = probes[edited] if isinstance(probes, dict) else probes
            metric = result.get("queries", {}).get(probe, {}).get("metric")
            if unit == "s":
                words = ("shorter", "longer") if metric == "derived" else ("earlier", "later")
            else:
                words = ("lower", "higher")
            delta = f"{show(abs(gain))} {words[0 if lower else 1]}"
            verdict = {"within_margin": "within margin", "model_overlap": "model uncertainty overlaps",
                       "unresolved": "numerically unresolved"}.get(
                           data["verdict"], "meets margin" if gain > 0 else "worse")
            print(f"  {key}  {delta if data['gain'] else 'equal'}  ({verdict})")
            model = "" if data["model"] is None else f", model allowance {show(data['model'])}"
            print(f"    margin {show(data['margin'])}, numerical allowance {show(data['numerical'])}{model}")
            if data["sign_changed"]:
                reason = "Ordering reversed" if data["reversal"] else "Sign changed within the margin"
                print(f"    {reason}. Gains for {edited} by level "
                      + ", ".join(show(x * direction) for x in data["paired_gains"]))
    methods = sorted({s["method"] for series in result["history"].values() for s in series if "method" in s})
    print(f"{result['solves']} solves. Empirical refinement with {', '.join(methods) or 'no valid results'}.")
    if any(len(levels) < len(result["history"][case]) for case, levels in result["effective_levels"].items()
           if case not in result["failures"]):
        print("Repeated interpolation brackets or grids count once toward refinement.")
    missing = [key for key, goal in result["goals"].items() if goal["model"] is None]
    if missing:
        print("Model uncertainty unspecified for " + ", ".join(missing) + ".")
