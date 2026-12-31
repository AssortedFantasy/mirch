"""Fit a passive transient subcircuit from Touchstone S parameters."""

import argparse
from dataclasses import asdict
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "python"), str(ROOT)]
from tools.cli_errors import Parser, invalid
from mirch.channel import fit_touchstone
from mirch.line_fit import fit_uniform_line


def arguments():
    cli = Parser(
        prog="mirch channel", description=__doc__, allow_abbrev=False,
        example="channel tests/exa/cases/42_exact_1pole_rc_touchstone_channel_fails_all_orders.s2p "
                "--ohms 50 50 --order 1 --max-error .01",
        epilog="""Example
  mirch channel board.s2p --ohms 50 50 --order 3 --max-error .002 -o board.inc

Use .include "board.inc" and Xline tx 0 rx 0 channel in the transient deck.
Pins follow file order, positive then negative. For a uniform line they
are near, far, common return. Without -o the subcircuit goes to stdout.
Check DC bias and flight time independently. See docs/ports.md.""",
        formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("--mirch", type=Path, default=ROOT / "out/mirch", help=argparse.SUPPRESS)
    cli.add_argument("file", type=Path, metavar="FILE")
    cli.add_argument("-o", "--output", type=Path, metavar="NEW_FILE",
                     help="save an include file without replacing any existing file")
    cli.add_argument("--name", default="channel", help="subcircuit identifier starting with a letter or digit (default channel)")
    cli.add_argument("--ohms", type=float, nargs="+", required=True, metavar="Z",
                     help="file reference resistance at each port in order")
    cli.add_argument("--max-error", type=float, required=True, metavar="EPS",
                     help="maximum absolute complex S error on every training and withheld entry")
    cli.add_argument("--passivity-tol", type=float, default=1e-12, metavar="EPS",
                     help="allow measured positive-frequency gain up to 1+EPS, keeping DC and fit strict")
    cli.add_argument("--delays-s", type=float, nargs="+", metavar="SECONDS",
                     help="one known matched fixture delay per port (default all zero)")
    bias = cli.add_mutually_exclusive_group()
    bias.add_argument("--dc", choices=["require", "extrapolate"], default="require",
                      help="require measured DC (default) or assume the fitted DC limit")
    bias.add_argument("--dc-s", type=Path, metavar="JSON_FILE",
                      help="supply missing DC as a real S matrix, receiver rows")
    model = cli.add_mutually_exclusive_group()
    model.add_argument("--order", type=int, metavar="N",
                       help="fix a common denominator order from 1 to 16 "
                            "(automatic search can also try repeated passive ladders)")
    model.add_argument("--time-constants-s", nargs="+", type=float, metavar="T",
                       help="fix positive real pole time constants in seconds")
    model.add_argument("--uniform-line", type=float, metavar="MAX_FLIGHT_S",
                       help="fit a constant-RLGC two-port with a known delay bound in seconds")
    model.add_argument("--static", action="store_true",
                       help="fit constant scattering after removing delays")
    cli.add_argument("--json", action="store_true", help="return fit data including DC and error bounds")
    return cli.parse_args()


def write_new(path, deck):
    # Publish only complete models. A failed retry cannot replace the
    # measurement file or leave half a subcircuit on the include path.
    with tempfile.NamedTemporaryFile(dir=path.parent) as file:
        file.write(deck.encode())
        file.flush()
        os.link(file.name, path)


def main():
    args = arguments()
    try:
        dc = args.dc
        if args.dc_s:
            dc = json.loads(args.dc_s.read_text(encoding="utf-8"))
            if not isinstance(dc, list):
                raise ValueError("--dc-s needs a JSON array of receiver rows")
        if args.uniform_line is not None:
            if args.delays_s is not None:
                raise ValueError("A uniform line includes its own propagation delay. Omit --delays-s")
            fit = fit_uniform_line(args.file, mirch=args.mirch, ohms=args.ohms,
                                   max_error=args.max_error, dc=dc, max_flight_s=args.uniform_line,
                                   passivity_tol=args.passivity_tol)
        else:
            fit = fit_touchstone(args.file, mirch=args.mirch, ohms=args.ohms,
                                 max_error=args.max_error, dc=dc, order=args.order,
                                 passivity_tol=args.passivity_tol,
                                 delays_s=args.delays_s or [0]*len(args.ohms),
                                 time_constants_s=() if args.static else args.time_constants_s)
        deck = fit.subckt(args.name)
        if args.output:
            write_new(args.output, deck)
        if args.json:
            result = dict(asdict(fit), name=args.name, pins=deck.splitlines()[0].split()[2:])
            if args.uniform_line is None:
                result["dc_s"] = fit.dc_s
            if args.output:
                result["output"] = str(args.output)
            else:
                result["subckt"] = deck
            print(json.dumps(result, allow_nan=False))
        elif args.output:
            print(f"Wrote {args.output}  {deck.splitlines()[0]}")
            print(f"{fit.min_hz:g} to {fit.max_hz:g} Hz, DC {fit.dc_source}, "
                  f"fit error {fit.fit_error:.6g}, withheld {fit.validation_error:.6g}")
            if fit.passivity_tol > 1e-12:
                print(f"Input gain tolerance {fit.passivity_tol}, "
                      f"samples over default {fit.samples_over_default}")
        else:
            sys.stdout.write(deck)
    except (OSError, ValueError, ArithmeticError, subprocess.TimeoutExpired) as err:
        if args.json:
            invalid("E_CHANNEL", err)
        print(f"channel: {err}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
