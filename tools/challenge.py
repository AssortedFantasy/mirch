"""Draw a Mirch research question, a goal and one way to attack it."""

import argparse
import random
import secrets
from dataclasses import dataclass


@dataclass(frozen=True)
class Problem:
    question: str
    start: str
    ideas: tuple[str, ...]
    hazard: str


# Keep each idea tied to a physical question. The goal can travel between fields.
PROBLEMS = {
    "memory": Problem(
        "Can writing one bit disturb a distant cell before its neighbor?",
        "examples/sram/write.cir",
        ("Bound charge entering each quiet cell through its shared lines.",
         "Group symmetric cells, then split groups as their voltage ranges diverge."),
        "Add shared supply resistance and weaken a single cell far from the write.",
    ),
    "logic": Problem(
        "Can a gate that never changes its final bit fool the next stage?",
        "examples/mi/charge_sharing.mi",
        ("Derive a voltage bound from the charge trapped inside the stack.",
         "Sweep input skew to find the shortest glitch a second gate propagates."),
        "Change the internal charge while keeping every external initial voltage fixed.",
    ),
    "routing": Problem(
        "Does a stronger FPGA routing switch get the signal there sooner?",
        "examples/coffe/README.md",
        ("Build a tiny pass gate and wire model. Separate channel and wire delay.",
         "Use sensitivities to predict when added load cancels the drive gain."),
        "Recompute parasitics after each width edit. Try the reverse transition too.",
    ),
    "analog": Problem(
        "When does a ringing amplifier enter its error band for the last time?",
        "bench/analog/settle.cir",
        ("Enclose all later peaks using a decaying envelope.",
         "Track stationary points as a third pole enters the passband."),
        "Put a late peak just outside the band between two samples inside it.",
    ),
    "timing": Problem(
        "Can a latch resolve a tiny initial imbalance before its deadline?",
        "bench/analog/latch.cir",
        ("Separate common and differential modes before estimating growth.",
         "Continue the decision time as a function of the log of the initial imbalance."),
        "Check the decision at the deadline as well as the eventual bit.",
    ),
    "rf": Problem(
        "Which tiny spur survives a pair of nearly equal carrier frequencies?",
        "tests/rf/mixer.cir",
        ("Derive the complex mixing products and filter each tone analytically.",
         "Project a settled transient onto the target tone over a common period."),
        "Vary relative phase. Refine harmonic order separately from sample count.",
    ),
    "noise": Problem(
        "Which component dominates noise after the bandwidth changes?",
        "bench/noise/README.md",
        ("Integrate each source's spectrum through a small transfer function.",
         "Use one adjoint solve per frequency to trace noise back to its sources."),
        "Move a narrow resonance between two widely spaced frequency samples.",
    ),
    "wires": Problem(
        "Which quiet wire sees the largest glitch in a coupled mesh?",
        "bench/extracted/README.md",
        ("Reduce the mesh while bounding the response at omitted nodes.",
         "Propagate a local drive change with a matrix exponential on a small mesh."),
        "Skew two aggressors that cancel when they switch together.",
    ),
    "channel": Problem(
        "How much bit history can a receiver safely forget?",
        "lab/channel/README.md",
        ("Bound the contribution of all later reflections by a geometric tail.",
         "Search for two histories with the same suffix but opposite decisions."),
        "Make the round trip slightly longer than an integer number of bits.",
    ),
    "rails": Problem(
        "Which bypass network keeps a noisy rail below its ripple limit?",
        "bench/power/README.md",
        ("Locate extrema of squared impedance as a rational function of frequency.",
         "Bound peaks across intervals of frequency and component tolerance."),
        "Shift a sharp peak just beyond a nominal test frequency.",
    ),
    "converter": Problem(
        "Can we skip a million switching cycles and still catch the worst droop?",
        "lab/converter/README.md",
        ("Compose the affine maps between switching events.",
         "Enclose all future cycles in a shrinking invariant region."),
        "Nudge the load until the controller changes its decision one cycle earlier.",
    ),
    "heat": Problem(
        "Can a pulsed diode exceed its temperature limit at fixed mean power?",
        "examples/physics/thermal.cir",
        ("Integrate the thermal response to an independently measured power trace.",
         "Compare the fixed points of the thermal cycle map and their stability."),
        "Change the duty cycle. Verify actual dissipated power after self-heating.",
    ),
    "motion": Problem(
        "How much work does moving a charged capacitor plate take?",
        "examples/physics/motion.cir",
        ("Close the energy balance using source work and stored field energy.",
         "Derive mechanical work from the force along the prescribed trajectory."),
        "Replace the voltage clamp with a finite resistance and reverse the motion.",
    ),
    "magnetics": Problem(
        "Which switch-on phase gives the worst transformer inrush?",
        "bench/magnetics/README.md",
        ("Track extrema of winding current with respect to closing phase.",
         "Bound flux over a phase interval before simulating individual cases."),
        "Push the core into saturation and look for competing peaks.",
    ),
    "corners": Problem(
        "Which combination of resistor errors reverses a voltage difference?",
        "lab/corner/README.md",
        ("Use the signs of adjoint sensitivities to eliminate corners.",
         "Bound the feasible node voltages using conservation of current."),
        "Add a bridge whose current can reverse inside the tolerance box.",
    ),
    "models": Problem(
        "Can a tiny geometry edit silently select a different transistor model?",
        "tests/parser/bins.py",
        ("Partition the width and length plane into regions of constant selection.",
         "Compare an automatic choice with explicitly named synthetic cards."),
        "Cross a bin boundary, change finger count, then return to the first geometry.",
    ),
    "scripts": Problem(
        "Can an interactive sweep reuse old work without reusing a stale answer?",
        "bench/session/README.md",
        ("Track parameter dependencies through one nested component edit.",
         "Compare low-rank updates to fresh solves after a termination change."),
        "Interleave topology edits with value edits. Revisit the original circuit.",
    ),
    "language": Problem(
        "Can a caller tell a slow edge from an edge that never arrives?",
        "examples/filter.mi",
        ("Use the analytic RC crossing to place the deadline on either side.",
         "Scale time and capacitance together and check which answers must change."),
        "Keep a second measurement valid in the same run. Try a failed solve too.",
    ),
    "inference": Problem(
        "What extra experiment reveals a hidden node's voltage?",
        "lab/observability/README.md",
        ("Find a family of conductance matrices with the same terminal response.",
         "Bound the hidden voltage given finite precision in two load tests."),
        "Make the two test loads nearly equal and perturb one reading.",
    ),
    "wild": Problem(
        "What decision would a designer in a field missing here ask Mirch to make?",
        "docs/workloads.md",
        ("Borrow a conservation law from that field and build a tiny circuit.",
         "Find a symmetry that turns one hand calculation into a family of tests."),
        "Remove the simplifying assumption that made the first case solvable.",
    ),
}

GOALS = (
    "Make one decision much sooner. Time the whole script at matched error.",
    "Catch a convincing wrong answer. Shrink the evidence to a hand-checkable case.",
    "Find the cheapest observation that could rule out the opposite verdict.",
    "Give a calling script enough evidence to distinguish success from uncertainty.",
    "Find where a shortcut stops paying after setup, validation and retries.",
    "Keep peak memory under control as the circuit grows. Count what must be stored.",
    "Find the smallest physical change that reverses the decision.",
    "Rule out a tempting approach. Show exactly which assumption fails and when.",
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    options = parser.add_mutually_exclusive_group()
    options.add_argument("--list", action="store_true", help="show domains and questions")
    options.add_argument("--domain", choices=PROBLEMS, metavar="NAME", help="use a domain from --list")
    parser.add_argument("--seed", type=int, help="repeat a draw from this revision")
    args = parser.parse_args()
    if args.list:
        for name, problem in PROBLEMS.items():
            print(f"{name:12} {problem.question}")
        return

    seed = secrets.randbits(32) if args.seed is None else args.seed
    rng = random.Random(seed)
    # Consume the same draw even when a domain is pinned. A seed can travel
    # across domains to compare approaches to the same goal.
    drawn = rng.choice(list(PROBLEMS))
    domain = args.domain or drawn
    problem = PROBLEMS[domain]
    replay = f"python3 tools/challenge.py --seed {seed}"
    if args.domain:
        replay += f" --domain {domain}"

    print(f"[{domain}] {problem.question}")
    print(f"Start   {problem.start}")
    print(f"Goal    {rng.choice(GOALS)}")
    print(f"Try     {rng.choice(problem.ideas)}")
    print(f"Test    {problem.hazard}")
    print(f"Replay  {replay}")


if __name__ == "__main__":
    main()
