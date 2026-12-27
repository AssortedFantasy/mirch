"""Independent numerical integrators, quadrature, and complex-step derivatives.

Completely independent of Mirch (SDIRK2), ngspice (Gear/Trap), and Xyce.
Zero external dependencies (Python standard library only) so the verifier
is self-contained, auditable, and portable.

Provided methods:
  - gl3_ode: 3-stage, 6th-order A-stable symplectic Gauss-Legendre IRK
  - gl2_ode: 2-stage, 4th-order A-stable symplectic Gauss-Legendre IRK
  - rk4_ode: Classic 4th-order explicit Runge-Kutta (independent explicit check)
  - quad_gl8: Composite 8-point Gauss-Legendre quadrature (exact to deg 15)
  - complex_step_jacobian: Machine-precision derivatives without cancellation
  - richardson_fd_jacobian: 4th-order centered finite-difference cross-check
  - linear_solve: Dense Gaussian elimination with partial pivoting
"""

from __future__ import annotations

import cmath
import math
from typing import Callable, Sequence


# 8-point Gauss-Legendre nodes and weights on [-1, 1] (exact to 17 digits)
_GL8_X = (
    -0.96028985649753623168356086856947,
    -0.79666647741362673959155393647583,
    -0.52553240991632898581773904918925,
    -0.18343464249564980493947614236018,
    0.18343464249564980493947614236018,
    0.52553240991632898581773904918925,
    0.79666647741362673959155393647583,
    0.96028985649753623168356086856947,
)
_GL8_W = (
    0.10122853629037625915253135430996,
    0.22238103445337447054435599442624,
    0.31370664587788728733796220198660,
    0.36268378337836198296515044927719,
    0.36268378337836198296515044927719,
    0.31370664587788728733796220198660,
    0.22238103445337447054435599442624,
    0.10122853629037625915253135430996,
)


def quad_gl8(fn: Callable[[float], float], a: float, b: float, panels: int = 64) -> float:
    """Composite 8-point Gauss-Legendre quadrature over [a, b]."""
    if a == b:
        return 0.0
    h = (b - a) / panels
    total = 0.0
    for k in range(panels):
        x0 = a + k * h
        mid = x0 + 0.5 * h
        half = 0.5 * h
        s = 0.0
        for xi, wi in zip(_GL8_X, _GL8_W):
            s += wi * fn(mid + half * xi)
        total += half * s
    return total


def linear_solve(A: list[list[float]], b: list[float]) -> list[float]:
    """Solve Ax = b using Gaussian elimination with partial pivoting."""
    n = len(b)
    M = [row[:] + [rhs] for row, rhs in zip(A, b)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        if abs(M[piv][col]) == 0.0:
            raise ValueError(f"Singular linear system at column {col}")
        if piv != col:
            M[col], M[piv] = M[piv], M[col]
        diag = M[col][col]
        row_c = M[col]
        for r in range(col + 1, n):
            factor = M[r][col] / diag
            if factor == 0.0:
                continue
            row_r = M[r]
            row_r[col] = 0.0
            for j in range(col + 1, n + 1):
                row_r[j] -= factor * row_c[j]
    x = [0.0] * n
    for r in range(n - 1, -1, -1):
        s = M[r][n]
        row_r = M[r]
        for j in range(r + 1, n):
            s -= row_r[j] * x[j]
        x[r] = s / row_r[r]
    return x


def complex_step_jacobian(
    fn: Callable[[Sequence[complex]], Sequence[complex]],
    x: Sequence[float],
    h: float = 1e-30,
) -> list[list[float]]:
    """Estimate Jacobian df_i/dx_j via complex-step differentiation.

    Requires fn to be holomorphic (real-analytic) using cmath / arithmetic ops.
    Avoids subtractive cancellation completely.
    """
    n = len(x)
    x_c = [complex(v, 0.0) for v in x]
    cols: list[list[float]] = []
    m = None
    for j in range(n):
        xp = x_c[:]
        xp[j] = complex(x[j], h)
        yp = fn(xp)
        if m is None:
            m = len(yp)
        cols.append([y.imag / h for y in yp])
    if m is None:
        return []
    return [[cols[j][i] for j in range(n)] for i in range(m)]


def richardson_fd_jacobian(
    fn: Callable[[Sequence[float]], Sequence[float]],
    x: Sequence[float],
    h: float | None = None,
) -> list[list[float]]:
    """4th-order Richardson-extrapolated centered finite-difference Jacobian."""
    n = len(x)
    f0 = fn(list(x))
    m = len(f0)
    J = [[0.0] * n for _ in range(m)]
    for j in range(n):
        step = h if h is not None else (1e-4 * abs(x[j]) if x[j] != 0.0 else 1e-6)
        xm2, xm1, xp1, xp2 = list(x), list(x), list(x), list(x)
        xm2[j] -= 2.0 * step
        xm1[j] -= step
        xp1[j] += step
        xp2[j] += 2.0 * step
        fm2, fm1, fp1, fp2 = fn(xm2), fn(xm1), fn(xp1), fn(xp2)
        denom = 12.0 * step
        for i in range(m):
            J[i][j] = (fm2[i] - 8.0 * fm1[i] + 8.0 * fp1[i] - fp2[i]) / denom
    return J


def _fd_jac_t(
    rhs: Callable[[float, Sequence[float]], list[float]],
    t: float,
    y: Sequence[float],
    y_scale: Sequence[float] | None = None,
) -> list[list[float]]:
    """Scale-aware centered FD Jacobian df/dy at fixed t for implicit RK Newton steps."""
    n = len(y)
    J = [[0.0] * n for _ in range(n)]
    for j in range(n):
        ref = abs(y[j])
        if y_scale is not None:
            ref = max(ref, y_scale[j])
        h = 1e-7 * ref if ref > 0.0 else 1e-12
        yp = list(y)
        ym = list(y)
        yp[j] += h
        ym[j] -= h
        fp = rhs(t, yp)
        fm = rhs(t, ym)
        inv = 0.5 / h
        for i in range(n):
            J[i][j] = (fp[i] - fm[i]) * inv
    return J


def rk4_ode(
    rhs: Callable[[float, Sequence[float]], list[float]],
    y0: Sequence[float],
    t0: float,
    t1: float,
    steps: int,
    breakpoints: Sequence[float] = (),
) -> tuple[list[float], list[list[float]]]:
    """Classic 4th-order explicit Runge-Kutta honoring exact breakpoints."""
    knots = _build_grid(t0, t1, steps, breakpoints)
    ts = [knots[0]]
    ys = [list(y0)]
    y = list(y0)
    n = len(y)
    for k in range(len(knots) - 1):
        t = knots[k]
        t_next = knots[k + 1]
        h = t_next - t
        # Evaluate k4 at exact left limit t_next^- so piecewise discontinuities at
        # breakpoints never contaminate the preceding segment!
        t_end_eval = math.nextafter(t_next, t) if breakpoints else t_next
        k1 = rhs(t, y)
        y2 = [y[i] + 0.5 * h * k1[i] for i in range(n)]
        k2 = rhs(t + 0.5 * h, y2)
        y3 = [y[i] + 0.5 * h * k2[i] for i in range(n)]
        k3 = rhs(t + 0.5 * h, y3)
        y4 = [y[i] + h * k3[i] for i in range(n)]
        k4 = rhs(t_end_eval, y4)
        y = [y[i] + (h / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(n)]
        ts.append(t_next)
        ys.append(y)
    return ts, ys


# Butcher tableaux for 2-stage (order 4) and 3-stage (order 6) Gauss-Legendre IRK
_SQRT3 = math.sqrt(3.0)
_GL2_C = (0.5 - _SQRT3 / 6.0, 0.5 + _SQRT3 / 6.0)
_GL2_B = (0.5, 0.5)
_GL2_A = (
    (0.25, 0.25 - _SQRT3 / 6.0),
    (0.25 + _SQRT3 / 6.0, 0.25),
)

_SQRT15 = math.sqrt(15.0)
_GL3_C = (0.5 - _SQRT15 / 10.0, 0.5, 0.5 + _SQRT15 / 10.0)
_GL3_B = (5.0 / 18.0, 4.0 / 9.0, 5.0 / 18.0)
_GL3_A = (
    (5.0 / 36.0, 2.0 / 9.0 - _SQRT15 / 15.0, 5.0 / 36.0 - _SQRT15 / 30.0),
    (5.0 / 36.0 + _SQRT15 / 24.0, 2.0 / 9.0, 5.0 / 36.0 - _SQRT15 / 24.0),
    (5.0 / 36.0 + _SQRT15 / 30.0, 2.0 / 9.0 + _SQRT15 / 15.0, 5.0 / 36.0),
)


def _build_grid(
    t0: float, t1: float, steps: int, breakpoints: Sequence[float]
) -> list[float]:
    if not t1 > t0 or steps <= 0:
        raise ValueError("Expected increasing time interval and positive step count")
    pts = sorted({t0, t1, *(b for b in breakpoints if t0 < b < t1)})
    total = t1 - t0
    knots = [pts[0]]
    for a, b in zip(pts, pts[1:]):
        sub = max(1, int(math.ceil(steps * (b - a) / total)))
        for k in range(1, sub):
            knots.append(a + (b - a) * k / sub)
        knots.append(b)  # Preserve the exact side of a slope discontinuity.
    return knots


def _irk_ode(
    rhs: Callable[[float, Sequence[float]], list[float]],
    y0: Sequence[float],
    t0: float,
    t1: float,
    steps: int,
    A_tab: Sequence[Sequence[float]],
    b_tab: Sequence[float],
    c_tab: Sequence[float],
    jac: Callable[[float, Sequence[float]], list[list[float]]] | None = None,
    breakpoints: Sequence[float] = (),
    tol: float = 1e-14,
    max_iter: int = 24,
) -> tuple[list[float], list[list[float]], list[list[list[float]]]]:
    """Implicit Gauss-Legendre Runge-Kutta solver for y' = rhs(t, y).

    Returns (ts, ys, stage_states) where stage_states[k][s] is the converged
    state vector at t_k + c_s * h_k, allowing 2s-order exact quadrature of any
    derived functional (energy, charge, mechanical work) over every step!
    """
    s_cnt = len(c_tab)
    n = len(y0)
    knots = _build_grid(t0, t1, steps, breakpoints)
    ts = [knots[0]]
    ys = [list(y0)]
    stages_out: list[list[list[float]]] = []
    y = list(y0)
    global_scale = [max(abs(v), 1e-30) for v in y0]

    for step_idx in range(len(knots) - 1):
        t = knots[step_idx]
        h = knots[step_idx + 1] - t
        # Work in stage increments Z_i = h * K_i (same physical units as y,
        # completely invariant to nanosecond vs second time scales!).
        f0 = rhs(t, y)
        Z = [[h * f0[r] for r in range(n)] for _ in range(s_cnt)]
        for r in range(n):
            global_scale[r] = max(global_scale[r], abs(y[r]), abs(h * f0[r]))
        y_scale = list(global_scale)

        # Solve G_i(Z) = Z_i - h * rhs(t + c_i*h, y + sum_j a_ij Z_j) = 0
        dim = s_cnt * n
        for it in range(max_iter):
            Y_stage = [
                [
                    y[r] + sum(A_tab[i][j] * Z[j][r] for j in range(s_cnt))
                    for r in range(n)
                ]
                for i in range(s_cnt)
            ]
            F_stage = [rhs(t + c_tab[i] * h, Y_stage[i]) for i in range(s_cnt)]
            res = [Z[i][r] - h * F_stage[i][r] for i in range(s_cnt) for r in range(n)]
            for r in range(n):
                y_scale[r] = max(y_scale[r], max(abs(Y_stage[i][r]) for i in range(s_cnt)))
            # Build block Jacobian dG/dZ = I - h * (A (x) J_i)
            Js = [
                jac(t + c_tab[i] * h, Y_stage[i]) if jac is not None
                else _fd_jac_t(rhs, t + c_tab[i] * h, Y_stage[i], y_scale)
                for i in range(s_cnt)
            ]
            # Scale-normalized residual check (also accounting for stiff h*J*eps roundoff)
            max_rel_res = 0.0
            for i in range(s_cnt):
                Ji = Js[i]
                for r in range(n):
                    stiff_floor = 16.0 * 2.22e-16 * sum(
                        abs(h * Ji[r][c]) * y_scale[c] for c in range(n)
                    )
                    budget = tol * y_scale[r] + stiff_floor
                    ratio = abs(res[i * n + r]) / budget
                    if not math.isfinite(ratio):
                        raise ArithmeticError(f"Nonfinite Gauss-Legendre residual at t={t}, h={h}")
                    max_rel_res = max(max_rel_res, ratio)
            if max_rel_res <= 1.0:
                break
            M = [[0.0] * dim for _ in range(dim)]
            for i in range(s_cnt):
                Ji = Js[i]
                for j in range(s_cnt):
                    a_ij = h * A_tab[i][j]
                    for r in range(n):
                        row_idx = i * n + r
                        for c in range(n):
                            val = -a_ij * Ji[r][c]
                            if i == j and r == c:
                                val += 1.0
                            M[row_idx][j * n + c] = val
            dZ = linear_solve(M, [-v for v in res])
            for i in range(s_cnt):
                for r in range(n):
                    Z[i][r] += dZ[i * n + r]
        else:
            raise RuntimeError(
                f"Gauss-Legendre IRK Newton failed to converge at t={t:.6e}, h={h:.3e}"
            )

        y = [
            y[r] + sum(b_tab[i] * Z[i][r] for i in range(s_cnt))
            for r in range(n)
        ]
        ts.append(knots[step_idx + 1])
        ys.append(y)
        stages_out.append(Y_stage)

    return ts, ys, stages_out


def gl2_ode(
    rhs: Callable[[float, Sequence[float]], list[float]],
    y0: Sequence[float],
    t0: float,
    t1: float,
    steps: int,
    jac: Callable[[float, Sequence[float]], list[list[float]]] | None = None,
    breakpoints: Sequence[float] = (),
) -> tuple[list[float], list[list[float]], list[list[list[float]]]]:
    """4th-order A-stable symplectic 2-stage Gauss-Legendre IRK."""
    return _irk_ode(rhs, y0, t0, t1, steps, _GL2_A, _GL2_B, _GL2_C, jac, breakpoints)


def gl3_ode(
    rhs: Callable[[float, Sequence[float]], list[float]],
    y0: Sequence[float],
    t0: float,
    t1: float,
    steps: int,
    jac: Callable[[float, Sequence[float]], list[list[float]]] | None = None,
    breakpoints: Sequence[float] = (),
) -> tuple[list[float], list[list[float]], list[list[list[float]]]]:
    """6th-order A-stable symplectic 3-stage Gauss-Legendre IRK."""
    return _irk_ode(rhs, y0, t0, t1, steps, _GL3_A, _GL3_B, _GL3_C, jac, breakpoints)


def gl3_integrate_functional(
    ts: Sequence[float],
    stages: Sequence[Sequence[Sequence[float]]],
    integrand: Callable[[float, Sequence[float]], float],
) -> float:
    """Integrate a functional g(t, y(t)) to 6th order using GL3 stage nodes/weights."""
    total = 0.0
    for k in range(len(stages)):
        t = ts[k]
        h = ts[k + 1] - t
        Y_s = stages[k]
        s = 0.0
        for i in range(3):
            s += _GL3_B[i] * integrand(t + _GL3_C[i] * h, Y_s[i])
        total += h * s
    return total


def first_crossing(
    ts: Sequence[float],
    ys: Sequence[float],
    level: float,
    direction: str = "rising",
) -> float | None:
    """Locate the first threshold crossing via linear interpolation on fine samples."""
    for i in range(len(ts) - 1):
        y0, y1 = ys[i], ys[i + 1]
        if direction == "rising" and y0 < level <= y1:
            return ts[i] + (ts[i + 1] - ts[i]) * (level - y0) / (y1 - y0)
        if direction == "falling" and y0 > level >= y1:
            return ts[i] + (ts[i + 1] - ts[i]) * (level - y0) / (y1 - y0)
    return None


def self_test() -> None:
    """Verify integrators and AD against analytical solutions to < 1e-12."""
    if not __debug__:
        raise RuntimeError("Run the verifier without Python optimization (-O disables checks)")
    # 1. Harmonic oscillator: y'' + y = 0 -> y(t) = cos(t), y'(t) = -sin(t)
    # Symplectic GL3 preserves H = (y0^2 + y1^2)/2 to machine precision!
    rhs = lambda t, y: [y[1], -y[0]]
    T = 2.0 * math.pi
    _, ys_32, _ = gl3_ode(rhs, [1.0, 0.0], 0.0, T, steps=32)
    ts_c, ys_c, st_c = gl3_ode(rhs, [1.0, 0.0], 0.0, T, steps=64)
    ts, ys, st = gl3_ode(rhs, [1.0, 0.0], 0.0, T, steps=128)
    err_32 = max(abs(ys_32[-1][0] - 1.0), abs(ys_32[-1][1] - 0.0))
    err_c = max(abs(ys_c[-1][0] - 1.0), abs(ys_c[-1][1] - 0.0))
    err_y = max(abs(ys[-1][0] - 1.0), abs(ys[-1][1] - 0.0))
    err_H = abs(0.5 * (ys[-1][0] ** 2 + ys[-1][1] ** 2) - 0.5)
    assert err_y < 1e-12, f"GL3 harmonic error {err_y}"
    assert 60.0 < err_32 / err_c < 68.0, f"Expected 6th-order convergence (64x), got {err_32 / err_c}"
    assert err_H < 5e-14, f"GL3 symplectic energy error {err_H}"

    # 2. Functional integral: int_0^{2pi} cos^2(t) dt = pi (exact O(h^6) convergence!)
    I_c = gl3_integrate_functional(ts_c, st_c, lambda t, y: y[0] * y[0])
    I_cos2 = gl3_integrate_functional(ts, st, lambda t, y: y[0] * y[0])
    assert abs(I_cos2 - math.pi) < 5e-12, f"GL3 functional error {abs(I_cos2 - math.pi)}"
    assert 60.0 < abs(I_c - math.pi) / abs(I_cos2 - math.pi) < 68.0

    # 3. RK4 cross-check (exact O(h^4) convergence: 16x per halving)
    _, ys_rk_c = rk4_ode(rhs, [1.0, 0.0], 0.0, T, steps=512)
    _, ys_rk = rk4_ode(rhs, [1.0, 0.0], 0.0, T, steps=1024)
    err_rk_c = max(abs(ys_rk_c[-1][0] - 1.0), abs(ys_rk_c[-1][1]))
    err_rk = max(abs(ys_rk[-1][0] - 1.0), abs(ys_rk[-1][1]))
    assert err_rk < 1e-10, f"RK4 error {err_rk}"
    assert 15.0 < err_rk_c / err_rk < 17.0, f"Expected 4th-order RK4 convergence, got {err_rk_c / err_rk}"

    # 4. Complex-step vs Richardson FD vs analytical Jacobian
    fn_c = lambda x: [cmath.exp(x[0] * x[1]), x[0] ** 3 - cmath.sin(x[1])]
    fn_r = lambda x: [math.exp(x[0] * x[1]), x[0] ** 3 - math.sin(x[1])]
    pt = [1.3, -0.7]
    Jc = complex_step_jacobian(fn_c, pt)
    Jf = richardson_fd_jacobian(fn_r, pt)
    e = math.exp(pt[0] * pt[1])
    Jex = [[pt[1] * e, pt[0] * e], [3.0 * pt[0] ** 2, -math.cos(pt[1])]]
    for i in range(2):
        for j in range(2):
            assert abs(Jc[i][j] - Jex[i][j]) < 1e-14
            assert abs(Jf[i][j] - Jex[i][j]) < 1e-11

    # 5. GL8 quadrature: int_0^1 exp(x) dx = e - 1
    q = quad_gl8(math.exp, 0.0, 1.0, panels=4)
    assert abs(q - (math.e - 1.0)) < 1e-15


if __name__ == "__main__":
    self_test()
    print("integrators.py self-test OK")
