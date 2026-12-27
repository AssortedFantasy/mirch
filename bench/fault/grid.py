"""Generate a grounded square resistor grid with a near-corner probe."""
import argparse


def grid(width, height=None):
    height = height or width
    lines = ["Iload 0 n0 1", f"Ranchor n{width*height-1} 0 1"]
    for i in range(width*height):
        if i % width:
            lines.append(f"Rmesh_{i-1}_{i} n{i-1} n{i} 1")
        if i >= width:
            lines.append(f"Rmesh_{i-width}_{i} n{i-width} n{i} 1")
    lines += [".op", f".measure output v(n{(height-1)*width + width//3})"]
    return "\n".join(lines) + "\n"


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("width", type=int)
    ap.add_argument("height", type=int, nargs="?")
    args = ap.parse_args()
    if args.width < 2 or args.height is not None and args.height < 2:
        ap.error("require at least two rows and two columns")
    print(grid(args.width, args.height), end="")
