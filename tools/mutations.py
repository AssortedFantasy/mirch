"""Challenge focused selection with one fault at a time in a disposable copy of HEAD."""

import argparse
from dataclasses import dataclass
from pathlib import Path
import subprocess
import sys
import tempfile


ROOT = Path(__file__).resolve().parents[1]


@dataclass(frozen=True)
class Fault:
    source: str
    good: str
    bad: str
    check: str
    diagnostic: str
    partial: bool = False


FAULTS = {
    "frequency": Fault("ac_sensitivity.cpp", "experiment.frequency_contribution(qi, dphi_df);",
                       "experiment.frequency_contribution(qi, -dphi_df);",
                       "cli/gradients/ac", "filter/amp/tone.freq"),
    "confirmation": Fault("derived.cpp", "std::max(a.confirmed_at, b.confirmed_at)",
                          "b.confirmed_at", "cli/trig_targ", "confirmed_at"),
    "orientation": Fault("bipolar.cpp", "J be{sign*drop(b,e)", "J be{sign*drop(e,b)",
                         "unit/bipolar", "central derivative"),
    "cache": Fault("session.cpp", " || !data->deck.unchanged()", "",
                   "unit/session", "unexpected 'rise=1 level={v}'"),
    "boundary": Fault("source.cpp", "return i < args.size() ? args[i] : infinity;",
                      "return i + 2 < args.size() ? args[i + 2] : infinity;",
                      "unit/meter", "piecewise linear knots", partial=True),
    "units": Fault("quantity.cpp", '{"m",-3}', '{"m",6}', "unit/quantity", "2mΩ"),
    "charge": Fault("physics_models.cpp", "b.add_Q(1, sign * qg);", "",
                    "unit/compiler", "EKV charge conservation"),
    "settling": Fault("settling.cpp", 'far(right) ? "not_settled" : "uncertain_settling"',
                      '"ok"', "unit/settled", "uncertain_settling"),
}


def challenge(root, runner, name):
    fault = FAULTS[name]
    path = root / "src" / fault.source
    original = path.read_text()
    if original.count(fault.good) != 1:
        sys.exit(f"{name} no longer matches {fault.source} uniquely. Update the fault.")
    path.write_text(original.replace(fault.good, fault.bad))
    try:
        command = [*runner, "--changed"]
        if fault.partial:
            command.append("--partial")
        result = subprocess.run(command, cwd=root, capture_output=True, text=True)
        # A build failure, an unrelated failed check or a refusal to focus
        # must never count as detection.
        if (result.returncode != 1 or f"{fault.check} failed (" not in result.stderr
                or fault.diagnostic not in result.stderr):
            sys.exit(f"{name} expected {fault.check} to report {fault.diagnostic!r}, "
                     f"got exit {result.returncode}. Replay with python3 tools/mutations.py {name}\n"
                     + result.stdout + result.stderr)
    finally:
        path.write_text(original)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("faults", nargs="*", help="default all of " + ", ".join(FAULTS))
    parser.add_argument("-j", type=int, default=2, help="build jobs (default 2)")
    args = parser.parse_args()
    names = args.faults or list(FAULTS)
    if args.j < 1 or set(names) - FAULTS.keys():
        parser.error("use positive -j and choose from " + ", ".join(FAULTS))
    runner = [sys.executable, "tools/test.py", f"-j{args.j}"]
    revision = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=ROOT, text=True).strip()
    with tempfile.TemporaryDirectory(prefix="mirch-mutations-") as tmp:
        root = Path(tmp)
        subprocess.run(["git", "clone", "-q", "--shared", "--no-checkout", ROOT, root], check=True)
        subprocess.run(["git", "checkout", "-q", "--detach", revision], cwd=root, check=True)
        # First establish that the expected detectors pass on the unmodified tree.
        subprocess.run([*runner, *(FAULTS[name].check for name in names)], cwd=root, check=True)
        for name in names:
            challenge(root, runner, name)


if __name__ == "__main__":
    main()
