"""Change a pass transistor, detect a false pulse and measure how long it lasts."""
from pathlib import Path
import sys
from study import study


def early(answer):
    return answer.value("first", "s") < answer.value("input", "s")


def report(label, answer):
    delay = answer.value("response", "s") - answer.value("input", "s")
    first = answer.value("first", "s")
    print(f"{label}    first fall {first*1e9:.3f} ns    data delay {delay*1e12:.3f} ps")
    if early(answer):
        if answer.status("up") == "no_crossing_in_window":
            print("  Output went low before the data edge and did not recover by 3 ns")
        else:
            pulse = answer.value("up", "s") - answer.value("down", "s")
            print(f"  False pulse lasts {pulse * 1e12:.2f} ps")
    return delay


def measure(mirch):
    deck = Path(__file__).with_name("which_transition.cir")
    with study(deck, mirch=mirch) as nominal:
        wide = nominal.edit("Mpass.w", "1.5u")
        before, after = nominal.ask(), wide.ask()
        follow_up = {}
        if early(before) or early(after):
            # Ask both designs the same follow-up. A missing pulse is a
            # valid outcome and the data delay is still measurable.
            follow_up = dict(down="v(out) fall=1 level=.9 to=3n",
                             up="v(out) rise=1 level=.9 to=3n")
            before, after = nominal.ask(**follow_up), wide.ask(**follow_up)
        return before, after, nominal.ask(**follow_up)


def main(mirch):
    before, after, restored = measure(mirch)
    a = report("Nominal, 500 nm", before)
    b = report("Wider, 1.5 µm", after)
    print(f"Delay change {(b-a)*1e12:+.3f} ps")
    report("Original again", restored)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "out/mirch")
