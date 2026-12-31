"""Inspect distributed SPEF or emit a native RC subcircuit for Mirch."""

from dataclasses import asdict
import json
import math
from pathlib import Path
import sys
import zlib

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "python"), str(ROOT)]
from tools.cli_errors import Once, Parser, invalid
from mirch.spef import SpefError, index_spef, read_assembly, read_spef


def describe(data, name):
    net = data.nets.get(name)
    if net is None:
        raise SpefError(f"unknown net {name!r} (names are case sensitive, use --list)")
    ground = math.fsum(e.value for e in net.capacitors if e.b is None)
    coupled = math.fsum(e.value for e in data.couplings(name) if e.a != e.b)
    return dict(name=name, pins=[asdict(p) for p in net.pins], declared_f=net.declared_f,
                ground_f=ground, coupling_f=coupled, neighbors_f=data.neighbors(name),
                resistors=len(net.resistors), internal={k: asdict(v) for k, v in net.internal.items()})


def bindings(path):
    def object_map(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise SpefError(f"repeated key {key!r} in {path}")
            result[key] = value
        return result

    if path is None:
        return {}
    data = json.loads(Path(path).read_text(encoding="utf-8"), object_pairs_hook=object_map)
    if not isinstance(data, dict):
        raise SpefError(f"{path}: expected an object of binding maps")
    return data


def main():
    cli = Parser(prog="mirch spef", description=__doc__, allow_abbrev=False,
                 example="spef examples/spef/pair.spef --list",
                 epilog="Inspect a net first. Include its aggressors with more --net options "
                 "or --hops 1. Use --emit wires to write a .subckt to stdout.")
    cli.add_argument("path", help="text SPEF, .spef.gz, .spefi index or - for stdin")
    cli.add_argument("--assemble", action="store_true",
                     help="read PATH as a JSON assembly of SPEF parts and pin joins")
    cli.add_argument("--corner", choices=("min", "typ", "max"), action=Once,
                     help="select one value from each triplet")
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--index", metavar="FILE.spefi", action=Once,
                      help="build a standalone all-corner index for repeated queries")
    mode.add_argument("--list", action="store_true", help="list net names in file order")
    mode.add_argument("--emit", metavar="NAME", action=Once,
                      help="write an include-ready definition with pin comments")
    mode.add_argument("--stitch", metavar="NAME", action=Once,
                      help="write a checked include connecting existing X terminals")
    cli.add_argument("--bindings", metavar="FILE", action=Once,
                     help="JSON maps for nets, instances, pins, cells or anchors with --stitch")
    cli.add_argument("--net", action="append", metavar="NET",
                     help="select exact expanded SPEF name (repeatable)")
    cli.add_argument("--hops", type=int, action=Once, help="grow extraction by coupling hops")
    cli.add_argument("--boundary", choices=("error", "ground", "ports"), action=Once,
                     help="keep cut nodes as ports, ground them or refuse the cut (default)")
    cli.add_argument("--compact", action="store_true",
                     help="combine parallel and series elements. With --reduce-hz shrink where useful")
    cli.add_argument("--reduce-hz", type=float, action=Once, metavar="FREQ",
                     help="emit a passive terminal approximation from DC to FREQ Hz")
    cli.add_argument("--error-f", type=float, action=Once, metavar="FARADS",
                     help="limit terminal admittance error divided by angular frequency")
    cli.add_argument("--max-order", type=int, action=Once,
                     help="internal projection order limit with --reduce-hz (default 24)")
    cli.add_argument("--json", action="store_true", help="include mappings and text when emitting")
    args = cli.parse_args()
    if args.assemble and (args.index is not None or args.corner or args.net or
                          args.boundary or args.hops is not None or args.path == "-"):
        cli.error("--assemble needs a JSON file with selections and corners set per part")
    if args.index is not None and (args.corner or args.net):
        cli.error("--index stores all nets and columns. Use --corner and --net when reading it")
    if args.list and args.net:
        cli.error("use --list or --net")
    if args.emit is None and args.stitch is None and (args.boundary is not None or args.hops is not None):
        cli.error("--boundary and --hops require --emit NAME or --stitch NAME")
    if args.compact and args.emit is None and args.stitch is None:
        cli.error("--compact requires --emit NAME or --stitch NAME")
    if args.reduce_hz is not None or args.error_f is not None or args.max_order is not None:
        if args.reduce_hz is None or args.error_f is None:
            cli.error("supply both --reduce-hz and --error-f for passive reduction")
        if args.emit is None and args.stitch is None:
            cli.error("--reduce-hz requires --emit NAME or --stitch NAME")
    if args.bindings is not None and args.stitch is None:
        cli.error("--bindings requires --stitch NAME")
    try:
        if args.assemble:
            return assembled(args, read_assembly(args.path))
        source = sys.stdin if args.path == "-" else args.path
        if args.index is not None:
            info = index_spef(source, args.index)
            if args.json:
                print(json.dumps(dict(status="ok", index=args.index, **info)))
            else:
                print(f"{args.index}  {info['net_count']} distributed nets, "
                      f"{info['mirrored_copies']} mirrored coupling records")
            return 0
        with read_spef(source, corner=args.corner) as data:
            return render(args, data)
    except (OSError, ValueError, EOFError, OverflowError, zlib.error) as exc:
        message = f"{args.path}: {exc}"
        if args.json:
            invalid("E_SPEF", message)
        else:
            print(f"E_SPEF: {message}", file=sys.stderr)
        return 1


def assembled(args, network):
    result = dict(status="ok", net_count=len(network.nets))
    if args.emit is not None or args.stitch is not None:
        return emit(args, network, result)
    if args.json:
        result.update(dict(nets=network.nets) if args.list else network.manifest())
        print(json.dumps(result, allow_nan=False))
    elif args.list:
        print("\n".join(network.nets))
    else:
        print(f"{len(network.assembly['parts'])} parts, {len(network.nets)} logical nets, "
              f"{len(network.pins)} exposed pins")
        for net, pins in network._by_net.items():
            print(f"{net}  " + " ".join(p.name for p in pins))
    return 0


def emit(args, network, result):
    if args.compact:
        network = network.compact(band_hz=args.reduce_hz, error_f=args.error_f,
                                  max_order=args.max_order)
    elif args.reduce_hz is not None:
        network = network.reduce(args.reduce_hz, error_f=args.error_f,
                                 max_order=24 if args.max_order is None else args.max_order)
    if args.stitch is not None:
        link = network.stitch(args.stitch, bindings=bindings(args.bindings))
        deck = link.deck
        result.update(instance=link.instance, bindings=link.bindings, host_nodes=link.nodes,
                      include=deck)
    else:
        deck = network.subckt(args.emit)
        result["subckt"] = deck
    if args.json:
        result.update(network.manifest())
        print(json.dumps(result, allow_nan=False))
    else:
        print(deck, end="")
    return 0


def render(args, data):
    result = dict(status="ok", design=data.headers.get("*DESIGN"), corner=data.corner,
                  design_flow=data.headers.get("*DESIGN_FLOW"), units=data.units,
                  net_count=len(data.nets), mirrored_copies=data.mirrors)
    if hasattr(data, "text_sha256"):
        result["text_sha256"] = data.text_sha256
    if args.emit is not None or args.stitch is not None:
        network = data.extract(*(args.net or ()), hops=args.hops or 0,
                               boundary=args.boundary or "error")
        return emit(args, network, result)
    elif args.list:
        if not args.json:
            for name in data.nets:
                print(name)
            return 0
        result["nets"] = list(data.nets)
    elif args.net:
        result["nets"] = [describe(data, name) for name in args.net]
        if not args.json:
            for net in result["nets"]:
                print(f"{net['name']}  {net['resistors']} resistors, "
                      f"{net['ground_f']*1e15:.7g} fF ground, "
                      f"{net['coupling_f']*1e15:.7g} fF coupling")
                for pin in net["pins"]:
                    print(f"  {pin['kind']} {pin['direction']}  {pin['name']}")
                for other, c in net["neighbors_f"].items():
                    print(f"  {c*1e15:.7g} fF to {other}")
            return 0
    else:
        if not args.json:
            print(f"{result['design'] or 'SPEF'}  {len(data.nets)} distributed nets, "
                  f"{data.mirrors} mirrored coupling records")
            print("Use --list for names, --net NET for pins and neighbors, "
                  "--emit NAME for a subcircuit.")
            return 0
    print(json.dumps(result, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
