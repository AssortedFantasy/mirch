"""Check split and uniform process bindings against original-order ASAP7 CDL."""
from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import re
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(ROOT / "python")]
from bench.asap7 import cards, cdl, check
from examples.asap7.path_check import LIMITS, measures, original
from mirch import ProcessCorners, study


def mixed(root):
    # Keep the original extracted pins. Rename just the receiver's two
    # model references so the TT and SS card sets can coexist in ngspice.
    text = cdl.source(root / "cells", cdl.VIEWS["extracted"].format("R"))
    mux, split, inv = original(text, 5).partition("XMUX2x1 ")
    check.require(split and len(re.findall("mos_rvt", mux, re.I)) == 11, "unexpected mux")
    inv, count = re.subn("mos_rvt", "mos_rvt_rx", inv, flags=re.I)
    check.require(count == 2, "expected two receiver transistors")
    slow = cards.parse(cards.source(root, "ss"))
    for name in ("nmos_rvt", "pmos_rvt"):
        params = " ".join(f"{k}={v}" for k, v in slow[name].items())
        inv += f"\n.model {name}_rx bsimcmg_107 (devtype={int(name.startswith('n'))} {params})"
    return mux + split + inv


def main(args):
    module = args.project / "process.osdi"
    check.require(sha256(module.read_bytes()).hexdigest() == check.MODULE, "unverified CMG module")
    data = mixed(args.root)
    with TemporaryDirectory() as temp:
        path = Path(temp)
        (path / "model.osdi").symlink_to(module)
        reference = []
        for step in (".2p", ".1p"):
            lines = check.ngspice(args, path, "tt", 25, data, f"tran {step} 300p 0 {step}",
                                  "v(mux_out) v(recv) i(vdd)")
            reference.append(measures(lines, True))
        cdl_text = cdl.source(args.root / "cells", cdl.VIEWS["extracted"].format("R"))
        lines = check.ngspice(args, path, "tt", 25, original(cdl_text, 5),
                              "tran .1p 300p 0 .1p", "v(mux_out) v(recv) i(vdd)")
        nominal = measures(lines, True)
    units = dict(dip="s", recovery="s", mux_high="V", recv_low="V", charge="C")
    ready = "settled(step.v(sink.Y), lower=rail/2, from=20ps, to=200ps)"
    with study(args.project / "stages.mi", mirch=args.mirch, osdi=module, record=True) as base:
        mixed_board = base.edit("receiver.process.section", "ss")
        fine = (mixed_board.edit("step.maxstep", "500fs")
                .edit("step.rtol", "5e-5").edit("step.atol", "100nV"))
        runs = [mixed_board.ask(), fine.ask()]
        actual = [{name: row.value(name, unit) for name, unit in units.items()} for row in runs]
        group = ProcessCorners.bind(args.project, runs[0])
        slow = group.ask(base, "ss", ready=ready)
        check.require(slow.status("dip") == slow.status("recovery") == "no_crossing_in_window"
                      and slow.value("ready", "s") == 20e-12, "expected no SS pulse")
        # Fifth compare refinement. The almost unbiased CMG gates just after
        # the 20 ps ramp start used to drive Newton down to one time ULP.
        tight = (base.edit("step.maxstep", "62.5fs")
                 .edit("step.rtol", "1e-6").edit("step.atol", "10nV"))
        tt = group.ask(tight, "tt", ready=ready)
        measured = {name: tt.value(name, unit) for name, unit in units.items()}
        check.compare("refined TT", measured, nominal, LIMITS)
        # The reference trace has exactly one dip and one recovery, so
        # the last entry above 350 mV must be that recovery.
        check.require(abs(tt.value("ready", "s") - nominal["recovery"]) <= LIMITS["recovery"],
                      "TT did not settle on the reference recovery")
    check.compare("ngspice refinement", *reference, LIMITS, .2)
    check.compare("Mirch refinement", *actual, LIMITS, .2)
    check.compare("mixed path", actual[0], reference[1], LIMITS)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    for key in ("root", "project", "mirch", "ngspice"):
        parser.add_argument(key, type=lambda x: Path(x).resolve())
    main(parser.parse_args())
