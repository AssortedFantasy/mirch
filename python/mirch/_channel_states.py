"""Scaled derivative chains and the even and odd modes of a symmetric two-port."""

from dataclasses import dataclass
import math


def states(f, times):
    # x_k = (s T1)...(s Tk) x_0 and sum(x_0 ... x_n) = incident.
    # Only x_0 ... x_(n-1) need state variables in the solver.
    values = [1.]
    for t in times:
        values.append(values[-1] * (1j*math.tau*f*t))
    denominator = sum(values)
    if not 0 < abs(denominator) < math.inf:
        raise ValueError("Unresolved denominator on the frequency grid")
    return [v/denominator for v in values]


def emit_chain(lines, times, j):
    # T_k dx_(k-1)/dt = x_k, ending the chain with
    # x_n = incident - sum(x_0 ... x_(n-1)). The caller adds the
    # incident drive to the last state.
    end = f"x{len(times)}_{j}"
    for k, t in enumerate(times, 1):
        x = f"x{k}_{j}"
        lines.extend([f"C{x} {x} 0 {t}", f"Gd{x} {end} 0 {x} 0 1"])
        if x != end:
            lines.append(f"Gt{x} 0 {x} x{k+1}_{j} 0 1")
    return end


@dataclass(frozen=True)
class ReflectionMode:
    """Scalar reflection for even or odd excitation of a symmetric two-port."""

    direct: float
    residues: tuple[float, ...]
    state_times_s: tuple[float, ...]
    endpoint_constraints: tuple[str, str] | None

    def response(self, f):
        values = states(f, self.state_times_s)[:-1]
        return self.direct + sum(x*y for x, y in zip(self.residues, values))

    def emit(self, lines, pairs, j):
        label = "even" if j == 1 else "odd"
        lines.append(f"* {label} reflection, order {len(self.state_times_s)}")
        if self.endpoint_constraints:
            low, high = self.endpoint_constraints
            lines.append(f"* {label} constraints, DC {low}, infinite frequency {high}")
        # Input H(V+u)/2, output H^T b. Use exact half factors on
        # the inputs so the certified modal gains are stored unchanged.
        lines.append(f"Ra{j} a{j} 0 1")
        for i, pair in enumerate(pairs, 1):
            sign = -1 if i == j == 2 else 1
            lines.extend([f"Ga{j}_{i} 0 a{j} {pair} {sign/2}",
                          f"Gb{j}_{i} 0 a{j} u{i} 0 {sign/2}"])
            if self.direct:
                lines.append(f"Gd{j}_{i} u{i} 0 a{j} 0 {sign*self.direct}")
            for k, gain in enumerate(self.residues, 1):
                if gain:
                    lines.append(f"Gx{j}_{i}_{k} u{i} 0 x{k}_{j} 0 {sign*gain}")
        if self.state_times_s:
            end = emit_chain(lines, self.state_times_s, j)
            lines.append(f"Gv{end} 0 {end} a{j} 0 1")


def two_port(even, odd):
    reflection, transmission = (even+odd)/2, (even-odd)/2
    return reflection, transmission, transmission, reflection
