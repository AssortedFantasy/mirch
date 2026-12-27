"""Generate a unit-resistor mesh. Ground the last vertex."""

import sys


def grid(n, drive=0, probe=None):
    if probe is None:
        probe = n*n - n + n//3
    v = [f"p{i}" for i in range(n*n-1)] + ["0"]
    yield f"I1 0 {v[drive]} 1"
    for i in range(n*n):
        for step in (1, n):
            j = i + step
            if j < n*n and (step == n or j % n):
                yield f"R{i}_{j} {v[i]} {v[j]} 1"
    yield ".op"
    yield f".measure output v({v[probe]})"


if __name__ == "__main__":
    for line in grid(*map(int, sys.argv[1:])):
        print(line)
