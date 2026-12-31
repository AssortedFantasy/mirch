"""Execute a SPICE .step plan using one frozen Mirch stream."""

import argparse
import itertools
import json
import math
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "python"), str(ROOT)]
from tools.cli_errors import Once, Parser, invalid, validate_threads
from mirch._worker import Worker, WorkerError, arguments, reply, startup_error


def options(argv):
    parser = Parser(
        prog="mirch step", json_flags=("--record",), allow_abbrev=False,
        description="Run every .step combination against one frozen SPICE deck.",
        example="step tests/step/divider.cir --json",
        epilog="""Use .step param R list 1k 2k or .step temp -40 125 5.
        The first axis varies fastest. Replay one case with mirch run DECK R=1k temp=25.
        See docs/step.md for ordering, limits and the stream interface.""")
    parser.add_argument("binary", help=argparse.SUPPRESS)  # supplied by host_command
    parser.add_argument("deck", metavar="DECK")
    parser.add_argument("edits", nargs="*", metavar="NAME=VALUE", help="fixed edits outside the axes")
    parser.add_argument("--legacy", action="store_true", help="skip a SPICE title and use legacy scales")
    parser.add_argument("--ask", action="append", default=[], metavar="MEASUREMENT")
    parser.add_argument("--generic", action="store_true")
    parser.add_argument("--osdi", action="append", default=[], metavar="MODULE")
    parser.add_argument("--seed", metavar="N", action=Once)
    parser.add_argument("--sampling", choices=("native", "ngspice47"), action=Once)
    parser.add_argument("--threads", metavar="N", action=Once, help="limit compact-model threads")
    parser.add_argument("--json", action="store_true", help="one JSON line per case, including failures")
    parser.add_argument("--record", action="store_true", help="include the solver record in JSON output")
    args = parser.parse_intermixed_args(argv)
    validate_threads(parser, args.threads)
    if args.deck == "-":
        parser.error("supply a path to freeze the deck and its includes")
    if args.seed is not None:
        seed = args.seed.lstrip("0") or "0"
        if (not args.seed.isascii() or not args.seed.isdecimal()
                or len(seed) > 20 or int(seed) >= 2**64):
            parser.error("--seed requires an unsigned 64-bit decimal integer")
        args.seed = seed
    for edit in args.edits:
        name, _, value = edit.partition("=")
        if not name or not value or name.startswith("--"):
            parser.error(f"expected NAME=VALUE, got {edit!r}")
    return args


def coordinates(axes, edits):
    names = [axis["name"] for axis in axes]
    values = [axis["values"] for axis in axes]
    if (not 1 <= len(names) <= 8 or len(set(names)) != len(names)
            or not 1 <= math.prod(map(len, values)) <= 100000):
        raise WorkerError("inconsistent .step plan")
    taken = set(names)
    for edit in edits:
        name = edit.partition("=")[0].lower()
        if name in taken:
            raise ValueError(f"duplicate edit or .step axis {name}. Replay one case with 'mirch run'.")
        taken.add(name)
    # Innermost axis first on disk. Keep duplicates, even for repeated points.
    return (dict(zip(names, reversed(point))) for point in itertools.product(*reversed(values)))


def reading(name, result):
    if result["status"] != "ok":
        return f"{name}={result['status']}"
    value = f"{name}={result['value']:.9g} {result['unit']}".rstrip()
    if "at_hz" in result and result["unit"] != "Hz":
        value += f" at {result['at_hz']:.9g} Hz"
    if "bracket_hz" in result:
        lo, hi = result["bracket_hz"]
        value += f" [{lo:.9g}, {hi:.9g}] Hz"
    if result.get("crossings", 0) > 1:
        value += f" ({result['crossings']} crossings)"
    return value


def print_case(row, point, json_lines):
    if json_lines:
        print(json.dumps({"step": point, **row}, separators=(",", ":"), allow_nan=False), flush=True)
    else:
        prefix = " ".join(f"{k}={v}" for k, v in point.items())
        print(f"{row['case']}  {prefix}  {row['status']}")
        for card, evaluator in row.get("bsim4_compatibility", {}).items():
            print(f"    BSIM4 {card} cards use the {evaluator} evaluator")
        if "stability" in row:
            print(f"    Small-signal equilibrium  {row['stability']['status']}")
        stats = row.get("stats", {})
        for key in ("dc_floating", "stack_start", "dc_stack_update_V", "ac_references"):
            if key in stats:
                print(f"    {key}  {stats[key]}")
        sweep = row.get("sweep", {})
        samples = sweep.get("points", [row])
        # AC band reductions belong to the whole case, while an explicit
        # phasor belongs to one point. A case may contain either or both.
        if sweep:
            for name, result in row.get("results", {}).items():
                print("    " + reading(name, result))
        if samples and samples[0].get("results") == {}:
            if row["solve"] == "ok" and not row.get("results"):
                print("    No measurements requested. Add a .measure card or use --ask.")
            if row.get("analysis") == "ac":
                samples = []
        for sample in samples:
            fields = []
            for key, axis in (("outer_value", sweep.get("outer")), ("value", sweep)):
                if key in sample:
                    fields.append(f"{axis.get('source', 'freq')}={sample[key]} {axis['unit']}")
            if "dc_floating" in sample:
                fields.append(f"dc_floating={sample['dc_floating']}")
            for name, result in sample.get("results", {}).items():
                fields.append(reading(name, result))
            if fields:
                print("    " + "  ".join(fields))
    if "error" in row:
        error = row["error"]
        print(f"{row['case']} {error['code']} {error['message']}", file=sys.stderr)


def reject_plan(args, plan, code=1):
    # A rejected plan has no coordinates. Preserve its stream identity
    # so a script can distinguish it from a failed first combination.
    if args.json or args.record:
        print(json.dumps(plan, separators=(",", ":"), allow_nan=False))
    error = plan["error"]
    print(error["code"], error["message"], file=sys.stderr)
    return code


def run(args):
    # Request structured startup errors even when rendering a text summary.
    options = [args.binary, "--stream", "--reuse", "--json"]
    for flag in ("legacy", "generic", "record"):
        if getattr(args, flag):
            options.append("--" + flag)
    if args.threads is not None:
        options.extend(["--threads", args.threads])
    for module in args.osdi:
        options.extend(["--osdi", module])
    fixed = list(args.edits)
    if args.sampling:
        fixed.extend(["--sampling", args.sampling])
    if args.seed is not None:
        fixed.extend(["--seed", args.seed])
    for ask in args.ask:
        fixed.extend(["--ask", ask])

    worker = Worker(options, None)
    try:
        # A single grid response can exceed the interactive study's 16 MiB
        # cap. Read one complete case at a time, independent of product size.
        def command(case, path, fields):
            return case + " " + arguments(path, fields) + "\n"

        try:
            plan = worker.start(command("plan", args.deck, ["--step-plan"]), math.inf)
            # Startup failures (e.g. model loading) precede the plan request.
            if startup_error(plan):
                # The native CLI exits after this row. Drain and reap it
                # before cleanup can race its exit on Darwin.
                worker.exit_code = 2
                worker.finish(5)
                return reject_plan(args, plan, code=worker.exit_code)
            if plan["case"] != "plan" or plan["solve"] != "not_run":
                raise WorkerError("inconsistent .step plan reply")
            if plan["status"] != "ok":
                return reject_plan(args, plan)
            points = coordinates(plan["axes"], args.edits)
        except ValueError as exc:
            return reject_plan(args, {"case": "plan", "solve": "not_run", "status": "invalid",
                                      "error": {"code": "E_STEP_PLAN", "message": str(exc)}})
        for i, point in enumerate(points, 1):
            case = str(i)
            fields = [*fixed, *(f"{name}={value}" for name, value in point.items())]
            data = worker.batch([command(case, "-", fields)], math.inf)[0]
            row = reply(data, case, "-", fields, "", args.record)
            worker.exit_code |= int(row["status"] != "ok")
            print_case(row, point, args.json or args.record)
            if row.get("error", {}).get("code") == "E_INTERNAL":
                return 1
        worker.finish(5)
        return worker.exit_code
    except WorkerError as error:
        raise WorkerError(worker.diagnostic(error)) from error
    finally:
        worker.close()


if __name__ == "__main__":
    args = options(sys.argv[1:])
    try:
        sys.exit(run(args))
    except (ValueError, WorkerError, OSError) as error:
        if args.json or args.record:
            invalid("E_STEP_PLAN", error)
        sys.exit(f"E_STEP_PLAN {error}")
