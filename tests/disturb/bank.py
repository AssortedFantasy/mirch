"""Generate a connected bank of nonidentical CMOS pairs and one short injection."""
import argparse
from pathlib import Path


def bank(count, coupling=.1, skew=5, source=6, shared=False, columns=0, feedback=0):
    gate = count * 2 // 5
    lines = ["Vdd supply 0 1.2", f"Vkick drive 0 pwl(0 1.2 80p 1.2 {80+skew}p 0)",
             ".model n nmos (level=1 vto=.35 kp=200u lambda=.04)",
             ".model p pmos (level=1 vto=-.35 kp=100u lambda=.04)"]
    rail = "supply"
    if shared:
        lines.extend(["Ri supply rail 125", "Cf rail 0 50f"])
        rail = "rail"
    for i in range(count):
        lines.extend([f"Mn{i} a{i} 0 0 0 n w=240n l=180n",
                      f"Mp{i} a{i} 0 {rail} {rail} p w={250+(7*i%29)}n l=180n",
                      f"Mc{i} z{i} a{i} 0 0 n w={430+i%83}n l=180n",
                      f"Md{i} z{i} a{i} {rail} {rail} p w=940n l=180n",
                      f"Ca{i} a{i} 0 {4000+3*(i%103)}e-18",
                      f"Cz{i} z{i} 0 2f"])
        if i and (not columns or i % columns):
            lines.append(f"Ch{i} a{i} a{i-1} {coupling}f")
            if feedback:
                lines.append(f"Cbh{i} a{i} z{i-1} {feedback}f")
        if columns and i >= columns:
            lines.append(f"Cv{i} a{i} a{i-columns} {coupling}f")
            if feedback:
                lines.append(f"Cbv{i} a{i} z{i-columns} {feedback}f")
    lines.extend([f"Cin drive a{gate} {source}f",
                  ".tran to=400p maxstep=5p rtol=1e-4 atol=1e-8", ""])
    watch = "".join(f"z{i}\na{i}\n" for i in reversed(range(count)))
    return "\n".join(lines), watch


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("base", type=Path)
    p.add_argument("--count", type=int, default=256)
    p.add_argument("--columns", type=int, default=0)
    p.add_argument("--coupling", type=float, default=.1, help="adjacent coupling in fF")
    p.add_argument("--feedback", type=float, default=0, help="adjacent feedback in fF")
    p.add_argument("--shared", action="store_true", help="add common supply impedance")
    p.add_argument("--source", type=float, default=6, help="aggressor capacitance in fF")
    args = p.parse_args()
    text, watch = bank(args.count, args.coupling, source=args.source, shared=args.shared,
                       columns=args.columns, feedback=args.feedback)
    args.base.with_suffix(".cir").write_text(text)
    args.base.with_suffix(".watch").write_text(watch)
