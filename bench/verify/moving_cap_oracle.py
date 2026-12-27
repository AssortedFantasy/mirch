"""Independent reference calculations for time-varying and nonlinear laws.

Provides exact analytical solutions, independent 6th-order symplectic Gauss-Legendre
(GL3) and explicit RK4 references, complex-step differentiation Jacobian checks, and physical
conservation verifiers for:

  Suite A — Moving Capacitor C(t) (charge-conserving Q(v,t) = C(t)*v):
    - A1: Voltage-clamped linear ramp 1pF -> 2pF in 1us at 1V
    - A2: Voltage-clamped reversed motion 2pF -> 1pF (mechanical -> electrical return)
    - A3a/b/c: Series R + C(t) forward, reverse (voltage boosting!), and ramping V(t)
               with exact analytical integrating-factor solutions
    - A4: Piecewise-linear trapezoidal C(t) (slope corners + cyclic mechanical pumping)
    - A5: MEMS parametric varactor pumped at 2*omega_0 (damped Mathieu amplification)
    - A6: Analytical sensitivities d/d(C0, dC, R, V0) verified via complex-step differentiation

  Suite B — Saturating Inductor:
    Phi(i) = L0 * Is * tanh(i / Is), U_mag(i) = L0*Is*(i*tanh(i/Is) - Is*ln(cosh(i/Is)))
    - B1: Voltage-driven deep saturation (exact closed-form artanh solution)
    - B2: Series RL with bipolar step/reversal (exact quadrature + GL3 + RK4)
    - B3: Saturating nonlinear RLC oscillator (anharmonic shift + energy conservation)

  Suite C — Charge-Conserving Compact MOS:
    Simplified EKV charge-sheet model with exact Ward-Dutton 4-terminal
    charge partitioning (no 0/0 singularity at Vds=0, exact 40/60 saturation and
    1/3:2/3 weak-inversion limits, exact D<->S symmetry, non-reciprocal C_jk).
    - C1: 10-regime bias Jacobian verification (analytical vs complex-step vs FD)
    - C2: EKV CMOS inverter transient cross-checked between voltage-state GL3,
          charge-state GL3, and explicit RK4 with Miller overshoot and charge conservation.

Usage:
  python3 bench/verify/moving_cap_oracle.py --self-test
  python3 bench/verify/moving_cap_oracle.py --dump-json [OUT.json]
  python3 bench/verify/moving_cap_oracle.py --check-trace CASE TRACE.csv [--vcol ...] [--icol ...]
"""

from __future__ import annotations

import argparse
import cmath
import csv
import json
import math
import sys
from dataclasses import dataclass
from itertools import pairwise
from pathlib import Path
from typing import Any, Sequence

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

from integrators import (  # noqa: E402
    complex_step_jacobian,
    first_crossing,
    gl3_integrate_functional,
    gl3_ode,
    quad_gl8,
    richardson_fd_jacobian,
    rk4_ode,
    self_test as integrators_self_test,
)


# =============================================================================
# SUITE A: MOVING CAPACITOR C(t), Q(v, t) = C(t) * v
# =============================================================================


def clamped_moving_cap_analytic(
    c0: float = 1e-12,
    c1: float = 2e-12,
    t_stop: float = 1e-6,
    v_clamp: float = 1.0,
) -> dict[str, Any]:
    """Exact analytical solution for voltage-clamped moving capacitor.

    C(t) = c0 + alpha * t, alpha = (c1 - c0) / t_stop, V(t) === v_clamp.
    SPICE sign convention: I_src enters + terminal of voltage source V_src,
    so I_src(t) = -I_cap(t) = -v_clamp * alpha.

    Exact energy balance:
      E_src  = int_0^T V * (-I_src) dt = (c1 - c0) * V^2
      dU_e   = 0.5 * (c1 - c0) * V^2
      W_mech = int_0^T 0.5 * V^2 * C'(t) dt = 0.5 * (c1 - c0) * V^2
      E_src === dU_e + W_mech  (positive W_mech = work done BY field ON actuator)
    """
    dc = c1 - c0
    alpha = dc / t_stop
    i_cap = v_clamp * alpha
    i_src = -i_cap
    q_initial = c0 * v_clamp
    q_final = c1 * v_clamp
    q_delivered = dc * v_clamp          # -int I_src dt
    q_src_integral = -q_delivered       # +int I_src dt (Mirch .measure integral)
    e_src = dc * v_clamp * v_clamp
    du_e = 0.5 * dc * v_clamp * v_clamp
    w_mech = 0.5 * dc * v_clamp * v_clamp
    return {
        "params": {"c0": c0, "c1": c1, "t_stop": t_stop, "v_clamp": v_clamp, "alpha": alpha},
        "v_cap": v_clamp,
        "i_cap": i_cap,
        "i_src": i_src,
        "q_initial": q_initial,
        "q_final": q_final,
        "q_delivered": q_delivered,
        "q_src_integral": q_src_integral,
        "e_src": e_src,
        "du_e": du_e,
        "w_mech": w_mech,
        "energy_balance_residual": e_src - (du_e + w_mech),
        "sensitivities": {
            "d_i_cap_d_c0": 0.0,
            "d_i_cap_d_dc": v_clamp / t_stop,
            "d_q_delivered_d_c0": 0.0,
            "d_q_delivered_d_dc": v_clamp,
            "d_e_src_d_v": 2.0 * dc * v_clamp,
            "d_du_e_d_dc": 0.5 * v_clamp * v_clamp,
            "d_w_mech_d_dc": 0.5 * v_clamp * v_clamp,
        },
        # What a buggy non-conservative simulator (I = C(t) * dv/dt) would wrongly report:
        "naive_buggy_i_cap": 0.0,
        "naive_buggy_q_delivered": 0.0,
        # What an SDIRK2 stage-time bug (evaluating Q at t_end instead of t + gamma*h) gives:
        "stage_time_bug_factor": (2.0 * (1.0 - math.sqrt(0.5)) - 1.0) / ((1.0 - math.sqrt(0.5)) ** 2),
    }


def series_rc_moving_cap_analytic(
    r: float,
    c0: float,
    c1: float,
    t_stop: float,
    v_a: float,
    v_slope: float = 0.0,
    v_init: float = 0.0,
    verify_numerical: bool = True,
) -> dict[str, Any]:
    """Exact integrating-factor solution for R in series with linear moving C(t).

    Circuit: V_src(t) = v_a + v_slope * t  ---[ R ]--- vc ---[ C(t) ]--- 0
    where C(t) = c0 + alpha * t, alpha = (c1 - c0) / t_stop, C(t) > 0 on [0, t_stop].

    Conservative ODE in charge q(t) = C(t) * v_c(t):
      R * dq/dt + q / C(t) = V_src(t)
    Integrating factor: mu(t) = C(t)^beta where beta = 1 / (R * alpha).
    Exact solution for V_src(t) = A + B * C(t), where:
      B = v_slope / alpha,   A = v_a - v_slope * c0 / alpha:
      d/dt [ C^beta * q ] = (1/R) * (A * C^beta + B * C^(beta+1))
    Integrating in C from c0 to C(t) (dC = alpha dt):
      int C^p dC = (C^(p+1) - c0^(p+1)) / (p+1)   if p != -1, else ln(C / c0).

    Exact energy conservation:
      E_src = int_0^T V_src(t) * I(t) dt = dU_e + E_R + W_mech
      where I(t) = (V_src(t) - v_c(t)) / R,
            dU_e = 0.5 * C(T) * v_c(T)^2 - 0.5 * c0 * v_init^2,
            E_R  = int_0^T R * I(t)^2 dt,
            W_mech = int_0^T 0.5 * v_c(t)^2 * alpha dt.
    """
    alpha = (c1 - c0) / t_stop
    if c0 <= 0 or c1 <= 0:
        raise ValueError("C(t) must remain strictly positive on [0, t_stop]")
    if abs(alpha) == 0.0:
        raise ValueError("Use nonzero alpha for moving capacitor oracle")
    ra = r * alpha
    beta = 1.0 / ra
    q0 = c0 * v_init

    # Express V_src(t) = A + B * C(t)
    B = v_slope / alpha
    A = v_a - B * c0

    def _pow_int(p: float, c: float) -> float:
        """Return int_{c0}^{c} u^p du / c^beta."""
        # A reverse ramp can put p arbitrarily close to -1. Subtracting
        # two nearly equal powers lost 29 µV at R=500k*(1+1e-12).
        exponent = p + 1.0
        log_ratio = math.log(c0 / c)
        factor = -log_ratio if exponent == 0 else -math.expm1(exponent * log_ratio) / exponent
        # Only the two integrating factors p=beta and p=beta+1 occur.
        return (c if p == beta else c*c) * factor

    def vc_exact(t: float) -> float:
        c = c0 + alpha * t
        hom = q0 * ((c0 / c) ** beta)
        part_a = (A / ra) * _pow_int(beta, c)
        part_b = (B / ra) * _pow_int(beta + 1.0, c) if B != 0.0 else 0.0
        q = hom + part_a + part_b
        return q / c

    def i_exact(t: float) -> float:
        vs = v_a + v_slope * t
        return (vs - vc_exact(t)) / r

    vc_T = vc_exact(t_stop)
    i_T = i_exact(t_stop)
    q_final = c1 * vc_T
    q_delivered = q_final - q0  # Exact charge conservation: int I dt = q(T) - q(0)!
    q_int_check = quad_gl8(i_exact, 0.0, t_stop, panels=64)
    e_src = quad_gl8(lambda t: (v_a + v_slope * t) * i_exact(t), 0.0, t_stop, panels=64)
    e_r = quad_gl8(lambda t: r * (i_exact(t) ** 2), 0.0, t_stop, panels=64)
    w_mech = quad_gl8(lambda t: 0.5 * (vc_exact(t) ** 2) * alpha, 0.0, t_stop, panels=64)
    du_e = 0.5 * c1 * vc_T * vc_T - 0.5 * c0 * v_init * v_init

    # Midpoint sample & voltage extrema
    vc_mid = vc_exact(0.5 * t_stop)
    i_mid = i_exact(0.5 * t_stop)

    result: dict[str, Any] = {
        "params": {
            "r": r, "c0": c0, "c1": c1, "t_stop": t_stop,
            "v_a": v_a, "v_slope": v_slope, "v_init": v_init,
            "alpha": alpha, "r_alpha": ra, "beta": beta,
        },
        "vc_mid": vc_mid,
        "vc_final": vc_T,
        "i_cap_mid": i_mid,
        "i_cap_final": i_T,
        "i_src_final": -i_T,
        "q_delivered": q_delivered,
        "q_src_integral": -q_delivered,
        "q_integral_residual": q_int_check - q_delivered,
        "e_src": e_src,
        "du_e": du_e,
        "e_r": e_r,
        "w_mech": w_mech,
        "energy_balance_residual": e_src - (du_e + e_r + w_mech),
        "sample_points": [
            {"t": t_stop * k / 10.0, "vc": vc_exact(t_stop * k / 10.0), "i_src": -i_exact(t_stop * k / 10.0)}
            for k in range(11)
        ],
    }

    if verify_numerical:
        # Cross-check exact analytical solution with independent GL3 AND RK4 in charge coordinate!
        def rhs_q(t: float, y: Sequence[float]) -> list[float]:
            c = c0 + alpha * t
            vs = v_a + v_slope * t
            return [(vs - y[0] / c) / r]

        ts_gl, ys_gl, st_gl = gl3_ode(rhs_q, [q0], 0.0, t_stop, steps=128)
        _, ys_rk = rk4_ode(rhs_q, [q0], 0.0, t_stop, steps=512)
        vc_gl = ys_gl[-1][0] / c1
        vc_rk = ys_rk[-1][0] / c1
        e_src_gl = gl3_integrate_functional(
            ts_gl, st_gl,
            lambda t, y: (v_a + v_slope * t) * ((v_a + v_slope * t) - y[0] / (c0 + alpha * t)) / r,
        )
        result["cross_check"] = {
            "gl3_vc_err": vc_gl - vc_T,
            "rk4_vc_err": vc_rk - vc_T,
            "gl3_e_src_err": e_src_gl - e_src,
        }
    return result


def piecewise_trapezoid_moving_cap(
    r: float = 200e3,
    c_low: float = 1e-12,
    c_high: float = 2e-12,
    t1: float = 0.4e-6,
    t2: float = 0.6e-6,
    t3: float = 1.0e-6,
    v0: float = 1.0,
) -> dict[str, Any]:
    """Piecewise-linear cyclic C(t): ramp up [0,t1], hold [t1,t2], ramp down [t2,t3].

    Tests:
      1. Exact handling of C'(t) discontinuities at t1 and t2.
      2. Cyclic pumping: C(0) == C(t3) == c_low, starting from equilibrium vc(0)=v0.
         Even though C returns to c_low, net mechanical work over the cycle is NEGATIVE
         (external actuator pumps net work INTO the electrical circuit -> E_R + dU_e - E_src)!
    """
    # Segment 1: linear ramp c_low -> c_high on [0, t1]
    s1 = series_rc_moving_cap_analytic(r, c_low, c_high, t1, v0, 0.0, v0, verify_numerical=False)
    vc1 = s1["vc_final"]

    # Segment 2: constant C = c_high on [t1, t2], classic exponential decay toward v0
    dt2 = t2 - t1
    tau2 = r * c_high
    exp2 = math.exp(-dt2 / tau2)
    vc2 = v0 + (vc1 - v0) * exp2
    q2_del = c_high * (vc2 - vc1)
    e_src2 = v0 * q2_del
    du_e2 = 0.5 * c_high * (vc2 * vc2 - vc1 * vc1)
    # int_0^{dt2} R * ((v0 - vc(t))/R)^2 dt = (v0 - vc1)^2 / R * (tau2 / 2) * (1 - exp(-2*dt2/tau2))
    e_r2 = 0.5 * c_high * ((v0 - vc1) ** 2) * (1.0 - exp2 * exp2)
    w_mech2 = 0.0

    # Segment 3: linear ramp c_high -> c_low on [t2, t3]
    dt3 = t3 - t2
    s3 = series_rc_moving_cap_analytic(r, c_high, c_low, dt3, v0, 0.0, vc2, verify_numerical=False)
    vc3 = s3["vc_final"]

    e_src = s1["e_src"] + e_src2 + s3["e_src"]
    du_e = s1["du_e"] + du_e2 + s3["du_e"]
    e_r = s1["e_r"] + e_r2 + s3["e_r"]
    w_mech = s1["w_mech"] + w_mech2 + s3["w_mech"]
    q_del = s1["q_delivered"] + q2_del + s3["q_delivered"]

    # Independent GL3 cross-check honoring exact breakpoints [t1, t2]
    def cap_at(t: float) -> tuple[float, float]:
        if t <= t1:
            a = (c_high - c_low) / t1
            return c_low + a * t, a
        if t <= t2:
            return c_high, 0.0
        a = (c_low - c_high) / (t3 - t2)
        return c_high + a * (t - t2), a

    def rhs_q(t: float, y: Sequence[float]) -> list[float]:
        c, _ = cap_at(t)
        return [(v0 - y[0] / c) / r]

    ts_gl, ys_gl, st_gl = gl3_ode(rhs_q, [c_low * v0], 0.0, t3, steps=200, breakpoints=(t1, t2))
    vc_gl = ys_gl[-1][0] / c_low
    w_mech_gl = gl3_integrate_functional(
        ts_gl, st_gl, lambda t, y: 0.5 * ((y[0] / cap_at(t)[0]) ** 2) * cap_at(t)[1]
    )

    return {
        "params": {"r": r, "c_low": c_low, "c_high": c_high, "t1": t1, "t2": t2, "t3": t3, "v0": v0},
        "vc_at_t1": vc1,
        "vc_at_t2": vc2,
        "vc_final": vc3,
        "i_cap_t1_minus": s1["i_cap_final"],
        "i_cap_t1_plus": (v0 - vc1) / r,
        "i_cap_t2_minus": (v0 - vc2) / r,
        "i_cap_t2_plus": (v0 - vc2) / r,
        "i_cap_final": s3["i_cap_final"],
        "q_delivered": q_del,
        "q_src_integral": -q_del,
        "e_src": e_src,
        "du_e": du_e,
        "e_r": e_r,
        "w_mech": w_mech,
        "energy_balance_residual": e_src - (du_e + e_r + w_mech),
        "cross_check": {
            "gl3_vc_final_err": vc_gl - vc3,
            "gl3_w_mech_err": w_mech_gl - w_mech,
        },
    }


def mems_parametric_pump_oracle(
    l_ind: float = 1e-6,
    c0: float = 1e-12,
    r: float = 20.0,
    m_mod: float = 0.25,
    v_init: float = 0.01,
    n_cycles: int = 8,
) -> dict[str, Any]:
    """MEMS varactor parametric amplifier pumped at 2 * omega_0 (damped Mathieu).

    Elastance S(t) = 1 / C(t) = (1 / c0) * (1 + m_mod * sin(2 * omega_0 * t)),
    so C(t) = c0 / (1 + m_mod * sin(2 * omega_0 * t)).
    Circuit: closed series L - R - C(t) loop with ZERO electrical source!
    State y = [q, i] where:
      dq/dt = i
      di/dt = -(R * i + q / C(t)) / L

    Small-modulation estimate of the parametric gain condition: m_mod > 2 * R * sqrt(c0 / L) = 2 / Q.
    Exact energy conservation with zero electrical source:
      dU_e + dU_m + E_R + W_mech === 0
      where U_e = q^2 / (2 C(t)), U_m = 0.5 L i^2,
            E_R = int R i^2 dt, W_mech = int 0.5 * (q/C(t))^2 * C'(t) dt.
    """
    omega0 = 1.0 / math.sqrt(l_ind * c0)
    period = 2.0 * math.pi / omega0
    t_stop = n_cycles * period
    q0 = c0 * v_init
    q_factor = math.sqrt(l_ind / c0) / r

    def cap_and_dot(t: float) -> tuple[float, float]:
        denom = 1.0 + m_mod * math.sin(2.0 * omega0 * t)
        c = c0 / denom
        cdot = -c0 * (2.0 * omega0 * m_mod * math.cos(2.0 * omega0 * t)) / (denom * denom)
        return c, cdot

    def rhs(t: float, y: Sequence[float]) -> list[float]:
        q, i = y
        c, _ = cap_and_dot(t)
        return [i, -(r * i + q / c) / l_ind]

    def jac(t: float, y: Sequence[float]) -> list[list[float]]:
        c, _ = cap_and_dot(t)
        return [[0.0, 1.0], [-1.0 / (l_ind * c), -r / l_ind]]

    # Solve with GL3 at two resolutions AND explicit RK4 for independent verification
    steps_fine = n_cycles * 128
    ts_c, ys_c, _ = gl3_ode(rhs, [q0, 0.0], 0.0, t_stop, steps=steps_fine // 2, jac=jac)
    ts, ys, st = gl3_ode(rhs, [q0, 0.0], 0.0, t_stop, steps=steps_fine, jac=jac)
    _, ys_rk = rk4_ode(rhs, [q0, 0.0], 0.0, t_stop, steps=n_cycles * 1024)

    q_f, i_f = ys[-1]
    c_f, _ = cap_and_dot(t_stop)
    vc_f = q_f / c_f
    u_e0 = 0.5 * q0 * q0 / c0
    u_e_f = 0.5 * q_f * q_f / c_f
    u_m_f = 0.5 * l_ind * i_f * i_f
    e_r = gl3_integrate_functional(ts, st, lambda t, y: r * y[1] * y[1])
    w_mech = gl3_integrate_functional(
        ts, st,
        lambda t, y: 0.5 * ((y[0] / cap_and_dot(t)[0]) ** 2) * cap_and_dot(t)[1],
    )
    peak_v = max(abs(y[0] / cap_and_dot(t)[0]) for t, y in zip(ts, ys))
    energy_res = (u_e_f - u_e0) + u_m_f + e_r + w_mech

    return {
        "params": {
            "l_ind": l_ind, "c0": c0, "r": r, "m_mod": m_mod,
            "v_init": v_init, "omega0": omega0, "t_stop": t_stop,
            "Q_factor": q_factor, "threshold_m": 2.0 / q_factor,
        },
        "vc_final": vc_f,
        "i_final": i_f,
        "peak_abs_vc": peak_v,
        "amplification_ratio": peak_v / abs(v_init),
        "du_e": u_e_f - u_e0,
        "du_m": u_m_f,
        "e_r": e_r,
        "w_mech": w_mech,
        "energy_balance_residual": energy_res,
        "cross_check": {
            "gl3_refinement_vc_err": ys_c[-1][0] / c_f - vc_f,
            "rk4_vc_err": ys_rk[-1][0] / c_f - vc_f,
            "rk4_i_err": ys_rk[-1][1] - i_f,
        },
    }


def moving_cap_sensitivity_oracle(
    r: float = 500e3,
    c0: float = 1e-12,
    dc: float = 1e-12,
    t_stop: float = 1e-6,
    v0: float = 1.0,
) -> dict[str, Any]:
    """Exact sensitivities of series R + moving C(t) verified via complex-step differentiation.

    For v_init = v0, C(t) = c0 + (dc / t_stop) * t, alpha = dc / t_stop:
      vc(T) = v0 / (1 + R*alpha) + v0 * (R*alpha / (1 + R*alpha)) * (1 + dc/c0)^(-(1 + 1/(R*alpha)))
      q_del = (c0 + dc) * vc(T) - c0 * v0
    Differentiating with respect to [c0, dc, r, v0] via complex-step differentiation gives
    a Jacobian that can be checked against a closed-form partial derivative.
    """
    def eval_complex(p: Sequence[complex]) -> list[complex]:
        c0_, dc_, r_, v0_ = p
        alpha = dc_ / t_stop
        ra = r_ * alpha
        exp_p = -(1.0 + 1.0 / ra)
        ratio = (c0_ + dc_) / c0_
        ss = v0_ / (1.0 + ra)
        vc_T = ss + (v0_ - ss) * (ratio ** exp_p)
        q_del = (c0_ + dc_) * vc_T - c0_ * v0_
        i_T = (v0_ - vc_T) / r_
        return [vc_T, q_del, i_T]

    def eval_real(p: Sequence[float]) -> list[float]:
        return [z.real for z in eval_complex([complex(x, 0.0) for x in p])]

    pt = [c0, dc, r, v0]
    Jc = complex_step_jacobian(eval_complex, pt)
    Jf = richardson_fd_jacobian(eval_real, pt)

    # Also verify exact closed-form derivative d(vc)/d(c0):
    alpha = dc / t_stop
    ra = r * alpha
    p_exp = 1.0 + 1.0 / ra
    ratio = (c0 + dc) / c0
    # vc = ss + (v0 - ss) * ratio^{-p_exp}, d(ratio)/dc0 = -dc / c0^2
    ss = v0 / (1.0 + ra)
    dvc_dc0_closed = (v0 - ss) * (-p_exp) * (ratio ** (-p_exp - 1.0)) * (-dc / (c0 * c0))

    max_fd_rel = 0.0
    for i in range(3):
        for j in range(4):
            denom = max(1e-30, abs(Jc[i][j]))
            max_fd_rel = max(max_fd_rel, abs(Jc[i][j] - Jf[i][j]) / denom)

    names = ["c0", "dc", "r", "v0"]
    out_names = ["vc_final", "q_delivered", "i_cap_final"]
    sens = {
        out_names[i]: {names[j]: Jc[i][j] for j in range(4)}
        for i in range(3)
    }
    return {
        "params": {"r": r, "c0": c0, "dc": dc, "t_stop": t_stop, "v0": v0},
        "values": dict(zip(out_names, eval_real(pt))),
        "sensitivities": sens,
        "cross_check": {
            "dvc_dc0_closed_vs_complex_rel_err": abs(dvc_dc0_closed - Jc[0][0]) / abs(Jc[0][0]),
            "max_complex_vs_fd_rel_err": max_fd_rel,
        },
    }


# =============================================================================
# SUITE B: SATURATING NONLINEAR INDUCTOR, Phi(i) = L0 * Is * tanh(i / Is)
# =============================================================================


def nl_inductor_flux(i: float, l0: float, i_sat: float) -> float:
    return l0 * i_sat * math.tanh(i / i_sat)


def nl_inductor_current(phi: float, l0: float, i_sat: float) -> float:
    u = phi / (l0 * i_sat)
    if abs(u) >= 1.0:
        raise ValueError(f"Flux |phi|={abs(phi)} exceeds saturation limit L0*Is={l0*i_sat}")
    return i_sat * math.atanh(u)


def nl_inductor_linc(i: float, l0: float, i_sat: float) -> float:
    x = i / i_sat
    if abs(x) > 300.0:
        return 0.0
    ch = math.cosh(x)
    return l0 / (ch * ch)


def nl_inductor_energy(i: float, l0: float, i_sat: float) -> float:
    """Exact stored magnetic energy U_mag(i) = int_0^i i' dPhi(i').

    U_mag(i) = L0 * Is * [i * tanh(i/Is) - Is * ln(cosh(i/Is))]
    Note: ln(cosh(x)) = |x| + log1p(exp(-2|x|)) - ln(2) avoids overflow!
    """
    x = i / i_sat
    ax = abs(x)
    lncosh = ax + math.log1p(math.exp(-2.0 * ax)) - math.log(2.0)
    return l0 * i_sat * (i * math.tanh(x) - i_sat * lncosh)


def nl_inductor_voltage_driven_oracle(
    l0: float = 1e-6,
    i_sat: float = 0.1,
    v0: float = 1.0,
    t_stop: float = 95e-9,
) -> dict[str, Any]:
    """Exact closed-form voltage-driven saturating inductor driven into deep saturation.

    v_L(t) = v0 constant -> Phi(t) = v0 * t.
    At t_stop = 95 ns, Phi / (L0 * Is) = 0.95 -> tanh(x)=0.95 -> i = 1.83178 * Is,
    L_inc drops from L0 to 0.0975 * L0 (>10x inductance collapse!).
    Exact energy: E_src = int_0^T v0 * i(t) dt === U_mag(i(T))!
    """
    phi_T = v0 * t_stop
    i_T = nl_inductor_current(phi_T, l0, i_sat)
    u_mag = nl_inductor_energy(i_T, l0, i_sat)
    e_src = quad_gl8(lambda t: v0 * nl_inductor_current(v0 * t, l0, i_sat), 0.0, t_stop, panels=64)
    linc_T = nl_inductor_linc(i_T, l0, i_sat)
    naive_half_phi_i = 0.5 * phi_T * i_T
    return {
        "params": {"l0": l0, "i_sat": i_sat, "v0": v0, "t_stop": t_stop},
        "phi_final": phi_T,
        "saturation_fraction": phi_T / (l0 * i_sat),
        "i_final": i_T,
        "l_inc_final": linc_T,
        "u_mag_final": u_mag,
        "e_src": e_src,
        "energy_balance_residual": e_src - u_mag,
        "naive_linear_energy_wrong": naive_half_phi_i,
    }


def nl_inductor_rl_pulse_oracle(
    r: float = 10.0,
    l0: float = 1e-6,
    i_sat: float = 0.1,
    v_pos: float = 1.5,
    v_neg: float = -1.5,
    t_switch: float = 100e-9,
    t_stop: float = 200e-9,
) -> dict[str, Any]:
    """Series R + saturating inductor under bipolar voltage step (+v_pos then v_neg).

    State in flux coordinate Phi(t):
      dPhi/dt = V_src(t) - R * Is * artanh(Phi / (L0 * Is))
    Verified by:
      1. Exact separable integral on [0, t_switch]: t(i) = int_0^i L_inc(u)/(v_pos - R*u) du
      2. GL3 (6th order) vs RK4 (4th order) across full bipolar transient
      3. Exact flux conservation: Phi(T) = int_0^T (V_src - R*i) dt
      4. Exact energy conservation: E_src = U_mag(i(T)) + E_R
    """
    def v_src(t: float) -> float:
        return v_pos if t < t_switch else v_neg

    def rhs(t: float, y: Sequence[float]) -> list[float]:
        phi = y[0]
        i = nl_inductor_current(phi, l0, i_sat)
        return [v_src(t) - r * i]

    def jac(t: float, y: Sequence[float]) -> list[list[float]]:
        phi = y[0]
        u = phi / (l0 * i_sat)
        # di/dPhi = 1 / L_inc = 1 / (L0 * (1 - u^2))
        return [[-r / (l0 * (1.0 - u * u))]]

    ts, ys, st = gl3_ode(rhs, [0.0], 0.0, t_stop, steps=256, jac=jac, breakpoints=(t_switch,))
    _, ys_rk = rk4_ode(rhs, [0.0], 0.0, t_stop, steps=2048, breakpoints=(t_switch,))

    # Locate t_switch index
    idx_sw = min(range(len(ts)), key=lambda k: abs(ts[k] - t_switch))
    phi_sw = ys[idx_sw][0]
    i_sw = nl_inductor_current(phi_sw, l0, i_sat)

    # Independent exact separable integral check for t(i_sw) == t_switch!
    t_from_i_sw = quad_gl8(
        lambda u: nl_inductor_linc(u, l0, i_sat) / (v_pos - r * u),
        0.0, i_sw, panels=64,
    )

    phi_f = ys[-1][0]
    i_f = nl_inductor_current(phi_f, l0, i_sat)
    i_f_rk = nl_inductor_current(ys_rk[-1][0], l0, i_sat)

    def _i_of_y(y: Sequence[float]) -> float:
        return nl_inductor_current(y[0], l0, i_sat)

    e_src = gl3_integrate_functional(ts, st, lambda t, y: v_src(t) * _i_of_y(y))
    e_r = gl3_integrate_functional(ts, st, lambda t, y: r * (_i_of_y(y) ** 2))
    flux_rhs_int = gl3_integrate_functional(ts, st, lambda t, y: v_src(t) - r * _i_of_y(y))
    u_mag_f = nl_inductor_energy(i_f, l0, i_sat)

    # Zero-crossing time of current after reversal
    i_series = [nl_inductor_current(y[0], l0, i_sat) for y in ys]
    t_zero = first_crossing(ts[idx_sw:], i_series[idx_sw:], 0.0, direction="falling")

    return {
        "params": {
            "r": r, "l0": l0, "i_sat": i_sat, "v_pos": v_pos, "v_neg": v_neg,
            "t_switch": t_switch, "t_stop": t_stop,
        },
        "i_at_switch": i_sw,
        "phi_at_switch": phi_sw,
        "i_zero_crossing": t_zero,
        "i_final": i_f,
        "phi_final": phi_f,
        "u_mag_final": u_mag_f,
        "e_src": e_src,
        "e_r": e_r,
        "flux_balance_residual": phi_f - flux_rhs_int,
        "energy_balance_residual": e_src - (u_mag_f + e_r),
        "cross_check": {
            "separable_t_switch_err": t_from_i_sw - t_switch,
            "rk4_i_final_err": i_f_rk - i_f,
        },
    }


def nl_inductor_rlc_ring_oracle(
    r: float = 2.0,
    l0: float = 1e-6,
    i_sat: float = 0.05,
    c: float = 1e-9,
    v_init: float = 2.0,
    t_stop: float = 400e-9,
) -> dict[str, Any]:
    """Undriven saturating RLC oscillator starting from charged capacitor v_c(0) = v_init.

    State y = [v_c, phi]:
      dv_c/dt = -i(phi) / C
      dphi/dt = v_c - R * i(phi)
    Linear resonant period would be 2*pi*sqrt(L0*C) = 198.69 ns; saturation stiffens
    the core and shortens the effective half-period!
    Exact energy conservation: U_e(0) === U_e(T) + U_mag(T) + E_R.
    """
    def rhs(t: float, y: Sequence[float]) -> list[float]:
        vc, phi = y
        i = nl_inductor_current(phi, l0, i_sat)
        return [-i / c, vc - r * i]

    def jac(t: float, y: Sequence[float]) -> list[list[float]]:
        _, phi = y
        u = phi / (l0 * i_sat)
        inv_l = 1.0 / (l0 * (1.0 - u * u))
        return [[0.0, -inv_l / c], [1.0, -r * inv_l]]

    ts, ys, st = gl3_ode(rhs, [v_init, 0.0], 0.0, t_stop, steps=768, jac=jac)
    _, ys_rk = rk4_ode(rhs, [v_init, 0.0], 0.0, t_stop, steps=4096)

    vc_f, phi_f = ys[-1]
    i_f = nl_inductor_current(phi_f, l0, i_sat)
    u_e0 = 0.5 * c * v_init * v_init
    u_e_f = 0.5 * c * vc_f * vc_f
    u_m_f = nl_inductor_energy(i_f, l0, i_sat)
    e_r = gl3_integrate_functional(
        ts, st, lambda t, y: r * (nl_inductor_current(y[1], l0, i_sat) ** 2)
    )
    vc_list = [y[0] for y in ys]
    i_list = [nl_inductor_current(y[1], l0, i_sat) for y in ys]
    t_vc_zero = first_crossing(ts, vc_list, 0.0, direction="falling")
    i_peak = max(i_list)
    linear_quarter_period = 0.5 * math.pi * math.sqrt(l0 * c)

    return {
        "params": {"r": r, "l0": l0, "i_sat": i_sat, "c": c, "v_init": v_init, "t_stop": t_stop},
        "vc_final": vc_f,
        "i_final": i_f,
        "i_peak": i_peak,
        "vc_first_zero": t_vc_zero,
        "linear_quarter_period": linear_quarter_period,
        "u_e_init": u_e0,
        "u_e_final": u_e_f,
        "u_mag_final": u_m_f,
        "e_r": e_r,
        "energy_balance_residual": u_e0 - (u_e_f + u_m_f + e_r),
        "cross_check": {
            "rk4_vc_final_err": ys_rk[-1][0] - vc_f,
            "rk4_phi_final_err": ys_rk[-1][1] - phi_f,
        },
    }


# =============================================================================
# SUITE C: INDEPENDENT CHARGE-CONSERVING COMPACT MOS (EKV + WARD-DUTTON)
# =============================================================================


@dataclass(frozen=True)
class EkvParams:
    """Parameters for an simplified charge-conserving EKV MOSFET."""
    polarity: int = 1        # +1 for NMOS, -1 for PMOS
    vto: float = 0.40        # Threshold voltage magnitude (V, positive for NMOS, negative for PMOS if signed; we use signed vto)
    n: float = 1.25          # Slope factor (> 1.0)
    kp: float = 200e-6       # mu * Cox (A/V^2)
    cox: float = 12e-3       # Gate oxide capacitance per area (F/m^2)
    w: float = 1e-6          # Width (m)
    l: float = 180e-9        # Length (m)
    cgd_ov: float = 0.2e-15  # Gate-drain overlap capacitance (F)
    cgs_ov: float = 0.2e-15  # Gate-source overlap capacitance (F)
    ut: float = 0.02586492   # Thermal voltage kT/q at 300.15 K (V)


def _solve_ekv_q_real(x: float) -> tuple[float, float]:
    """Solve 2*q + ln(q) = x for q > 0, returning (q, dq/dx).

    Exact relation: 2*q = W_0(2 * exp(x)).
    Derivative: (2 + 1/q) * dq/dx = 1  =>  dq/dx = q / (2*q + 1).
    Overflow-safe for all x in [-700, +1e6]!
    """
    if x < -40.0:
        # q = exp(x) * (1 - 2*exp(x) + ...) -> asymptotically exact to float64
        ex = math.exp(x)
        q = ex * (1.0 - 2.0 * ex)
        return q, q / (2.0 * q + 1.0)
    # For x < 0 start at the upper bound exp(x). Starting too high can
    # overshoot and drive a Halley iteration toward the singularity at q=0.
    if x > 4.0:
        q = 0.5 * (x - math.log(0.5 * x))
    elif x < 0.0:
        q = math.exp(x)
    else:
        q = math.log1p(math.exp(0.5 * x))
    q = max(q, 1e-300)
    # Halley/Newton iteration on f(q) = 2*q + ln(q) - x = 0 (relative accuracy on q!)
    for _ in range(16):
        f = 2.0 * q + math.log(q) - x
        fp = 2.0 + 1.0 / q
        fpp = -1.0 / (q * q)
        step = f / (fp - 0.5 * f * fpp / fp)
        q_next = q - step
        if q_next <= 0.0:
            q_next = 0.5 * q
        q = q_next
        if abs(step) <= 1e-15 * q:
            break
    if abs(2.0 * q + math.log(q) - x) > 1e-14 * max(1.0, abs(x)):
        raise ArithmeticError(f"EKV charge failed to converge at x={x}")
    return q, q / (2.0 * q + 1.0)


def _solve_ekv_q_complex(x: complex) -> complex:
    """Holomorphic complex solver for 2*q + ln(q) = x (for complex-step differentiation)."""
    # Solve in u = log(q). A seed from the analytical dq/dx would make
    # the complex-step check reuse the very derivative under test.
    u = x if x.real < 0 else cmath.log(0.5 * (x + 1.0))
    for _ in range(20):
        e = 2 * cmath.exp(u)
        delta = (e + u - x) / (e + 1)
        u -= delta
        if abs(delta) < 1e-15 * max(1.0, abs(u)):
            return cmath.exp(u)
    raise ArithmeticError(f"Complex EKV charge failed to converge at x={x}")



def _ekv_core_complex(p: EkvParams, v_dgsb: Sequence[complex]) -> tuple[list[complex], list[complex]]:
    """Complex-step-capable EKV evaluation returning ([Id, Ig, Is, Ib], [Qd, Qg, Qs, Qb]).

    Terminal order: [D, G, S, B], current & charge entering each terminal.
    """
    s = float(p.polarity)
    vd, vg, vs, vb = v_dgsb
    # Transform PMOS to equivalent NMOS with negated voltages
    v_g = s * (vg - vb)
    v_s = s * (vs - vb)
    v_d = s * (vd - vb)
    vto_eff = s * p.vto
    vp = (v_g - vto_eff) / p.n
    xf = (vp - v_s) / p.ut
    xr = (vp - v_d) / p.ut
    qf = _solve_ekv_q_complex(xf)
    qr = _solve_ekv_q_complex(xr)

    i_spec = 2.0 * p.n * p.kp * (p.w / p.l) * (p.ut * p.ut)
    ids = i_spec * ((qf * qf + qf) - (qr * qr + qr))

    # Exact Ward-Dutton 4-terminal intrinsic charges
    q_norm = 2.0 * p.n * p.w * p.l * p.cox * p.ut
    S = qf + qr + 1.0
    qi_bar = -(4.0 * (qf * qf + qf * qr + qr * qr) + 3.0 * (qf + qr)) / (6.0 * S)
    qd_num = (
        16.0 * qf**3 + 32.0 * qf**2 * qr + 48.0 * qf * qr**2 + 24.0 * qr**3
        + 25.0 * qf**2 + 50.0 * qf * qr + 45.0 * qr**2
        + 10.0 * qf + 20.0 * qr
    )
    qd_bar = -qd_num / (60.0 * S * S)
    qs_bar = qi_bar - qd_bar

    qd_int = q_norm * qd_bar
    qs_int = q_norm * qs_bar
    qi_int = q_norm * qi_bar
    # Bulk depletion charge: exact charge-sheet coupling
    # Q_B = -Cox*W*L*((n-1)/n)*(v_g - vto_eff) - ((n-1)/n)*Q_I
    frac = (p.n - 1.0) / p.n
    qb_int = -p.cox * p.w * p.l * frac * (v_g - vto_eff) - frac * qi_int
    qg_int = -(qd_int + qs_int + qb_int)

    # Add linear overlap capacitances (conserving charge across G-D and G-S)
    q_ov_gd = p.cgd_ov * (v_g - v_d)
    q_ov_gs = p.cgs_ov * (v_g - v_s)
    qd = s * (qd_int - q_ov_gd)
    qs = s * (qs_int - q_ov_gs)
    qg = s * (qg_int + q_ov_gd + q_ov_gs)
    qb = s * qb_int

    I = [s * ids, complex(0.0, 0.0), -s * ids, complex(0.0, 0.0)]
    Q = [qd, qg, qs, qb]
    return I, Q


def ekv_eval(p: EkvParams, v_dgsb: Sequence[float]) -> dict[str, Any]:
    """Analytical EKV + Ward-Dutton evaluation with exact analytical G and C matrices.

    Returns dict with:
      I: [Id, Ig, Is, Ib]
      Q: [Qd, Qg, Qs, Qb]
      G: 4x4 matrix dI_j/dV_k
      C: 4x4 matrix dQ_j/dV_k
    """
    s = float(p.polarity)
    vd, vg, vs, vb = v_dgsb
    v_g = s * (vg - vb)
    v_s = s * (vs - vb)
    v_d = s * (vd - vb)
    vto_eff = s * p.vto
    vp = (v_g - vto_eff) / p.n
    xf = (vp - v_s) / p.ut
    xr = (vp - v_d) / p.ut
    qf, dqf_dxf = _solve_ekv_q_real(xf)
    qr, dqr_dxr = _solve_ekv_q_real(xr)

    # Derivatives of xf, xr w.r.t. [vd, vg, vs, vb]
    inv_ut = 1.0 / p.ut
    inv_nut = 1.0 / (p.n * p.ut)
    # xf = s * ((vg - vb)/n - (vs - vb)) / ut - vto_eff/(n*ut)
    #    = s/ut * (vg/n - vs + (1 - 1/n)*vb) - const
    dxf_dv = [0.0, s * inv_nut, -s * inv_ut, s * (inv_ut - inv_nut)]
    dxr_dv = [-s * inv_ut, s * inv_nut, 0.0, s * (inv_ut - inv_nut)]
    dqf_dv = [dqf_dxf * x for x in dxf_dv]
    dqr_dv = [dqr_dxr * x for x in dxr_dv]

    i_spec = 2.0 * p.n * p.kp * (p.w / p.l) * (p.ut * p.ut)
    ids = i_spec * ((qf * qf + qf) - (qr * qr + qr))
    dids_dqf = i_spec * (2.0 * qf + 1.0)
    dids_dqr = -i_spec * (2.0 * qr + 1.0)
    dids_dv = [s * (dids_dqf * dqf_dv[k] + dids_dqr * dqr_dv[k]) for k in range(4)]

    I = [s * ids, 0.0, -s * ids, 0.0]
    G = [
        dids_dv[:],
        [0.0, 0.0, 0.0, 0.0],
        [-g for g in dids_dv],
        [0.0, 0.0, 0.0, 0.0],
    ]

    # Charges and analytical derivatives w.r.t. qf, qr
    q_norm = 2.0 * p.n * p.w * p.l * p.cox * p.ut
    S = qf + qr + 1.0
    S2 = S * S
    S3 = S2 * S

    # qi_bar = -N_i / (6 * S)
    N_i = 4.0 * (qf * qf + qf * qr + qr * qr) + 3.0 * (qf + qr)
    dNi_dqf = 8.0 * qf + 4.0 * qr + 3.0
    dNi_dqr = 4.0 * qf + 8.0 * qr + 3.0
    qi_bar = -N_i / (6.0 * S)
    dqi_dqf = -(dNi_dqf * S - N_i) / (6.0 * S2)
    dqi_dqr = -(dNi_dqr * S - N_i) / (6.0 * S2)

    # qd_bar = -N_d / (60 * S^2)
    N_d = (
        16.0 * qf**3 + 32.0 * qf**2 * qr + 48.0 * qf * qr**2 + 24.0 * qr**3
        + 25.0 * qf**2 + 50.0 * qf * qr + 45.0 * qr**2
        + 10.0 * qf + 20.0 * qr
    )
    dNd_dqf = (
        48.0 * qf**2 + 64.0 * qf * qr + 48.0 * qr**2
        + 50.0 * qf + 50.0 * qr + 10.0
    )
    dNd_dqr = (
        32.0 * qf**2 + 96.0 * qf * qr + 72.0 * qr**2
        + 50.0 * qf + 90.0 * qr + 20.0
    )
    qd_bar = -N_d / (60.0 * S2)
    dqd_dqf = -(dNd_dqf * S - 2.0 * N_d) / (60.0 * S3)
    dqd_dqr = -(dNd_dqr * S - 2.0 * N_d) / (60.0 * S3)

    qs_bar = qi_bar - qd_bar
    dqs_dqf = dqi_dqf - dqd_dqf
    dqs_dqr = dqi_dqr - dqd_dqr

    qd_int = q_norm * qd_bar
    qs_int = q_norm * qs_bar
    qi_int = q_norm * qi_bar
    frac = (p.n - 1.0) / p.n
    c_dep_scale = p.cox * p.w * p.l * frac
    qb_int = -c_dep_scale * (v_g - vto_eff) - frac * qi_int
    qg_int = -(qd_int + qs_int + qb_int)

    # Chain rule to terminal voltages [D, G, S, B]
    dvg_dv = [0.0, s, 0.0, -s]
    dvs_dv = [0.0, 0.0, s, -s]
    dvd_dv = [s, 0.0, 0.0, -s]

    dqd_int = [q_norm * (dqd_dqf * dqf_dv[k] + dqd_dqr * dqr_dv[k]) for k in range(4)]
    dqs_int = [q_norm * (dqs_dqf * dqf_dv[k] + dqs_dqr * dqr_dv[k]) for k in range(4)]
    dqi_int = [q_norm * (dqi_dqf * dqf_dv[k] + dqi_dqr * dqr_dv[k]) for k in range(4)]
    dqb_int = [-c_dep_scale * dvg_dv[k] - frac * dqi_int[k] for k in range(4)]
    dqg_int = [-(dqd_int[k] + dqs_int[k] + dqb_int[k]) for k in range(4)]

    # Overlap capacitances
    q_ov_gd = p.cgd_ov * (v_g - v_d)
    q_ov_gs = p.cgs_ov * (v_g - v_s)
    dq_ov_gd = [p.cgd_ov * (dvg_dv[k] - dvd_dv[k]) for k in range(4)]
    dq_ov_gs = [p.cgs_ov * (dvg_dv[k] - dvs_dv[k]) for k in range(4)]

    Q = [
        s * (qd_int - q_ov_gd),
        s * (qg_int + q_ov_gd + q_ov_gs),
        s * (qs_int - q_ov_gs),
        s * qb_int,
    ]
    C = [
        [s * (dqd_int[k] - dq_ov_gd[k]) for k in range(4)],
        [s * (dqg_int[k] + dq_ov_gd[k] + dq_ov_gs[k]) for k in range(4)],
        [s * (dqs_int[k] - dq_ov_gs[k]) for k in range(4)],
        [s * dqb_int[k] for k in range(4)],
    ]
    return {"I": I, "Q": Q, "G": G, "C": C}


def ekv_jacobian_verification_suite() -> dict[str, Any]:
    """Verify analytical EKV+Ward-Dutton Jacobian across 10 diverse bias regimes."""
    nmos = EkvParams(polarity=1, vto=0.40, n=1.25, kp=200e-6, w=1e-6, l=180e-9)
    pmos = EkvParams(polarity=-1, vto=-0.42, n=1.30, kp=100e-6, w=2e-6, l=180e-9)

    regimes = [
        ("nmos_cutoff", nmos, [1.2, 0.0, 0.0, 0.0]),
        ("nmos_subthreshold", nmos, [0.8, 0.30, 0.0, 0.0]),
        ("nmos_moderate_inv", nmos, [0.5, 0.45, 0.0, 0.0]),
        ("nmos_strong_linear", nmos, [0.05, 1.2, 0.0, 0.0]),
        ("nmos_strong_sat", nmos, [1.2, 1.0, 0.0, 0.0]),
        ("nmos_vds_zero", nmos, [0.4, 1.0, 0.4, 0.0]),
        ("nmos_sd_reversal", nmos, [0.1, 1.1, 0.9, 0.0]),
        ("nmos_body_high_cm", nmos, [401.2, 401.0, 400.2, 400.0]),
        ("pmos_strong_sat", pmos, [0.0, 0.2, 1.2, 1.2]),
        ("pmos_sd_reversal", pmos, [1.4, 0.3, 1.2, 1.2]),
    ]

    worst_cs_rel = 0.0
    worst_fd_rel = 0.0
    worst_q_sum = 0.0
    worst_row_col_sum = 0.0
    worst_sym_err = 0.0
    nonrecip_ratio = 0.0

    for name, dev, v in regimes:
        an = ekv_eval(dev, v)

        # Complex-step Jacobian on [I0..I3, Q0..Q3]
        def _flat_c(vc: Sequence[complex]) -> list[complex]:
            Ic, Qc = _ekv_core_complex(dev, vc)
            return Ic + Qc

        def _flat_r(vr: Sequence[float]) -> list[float]:
            res = ekv_eval(dev, vr)
            return res["I"] + res["Q"]

        Jcs = complex_step_jacobian(_flat_c, v)
        Jfd = richardson_fd_jacobian(_flat_r, v, h=1e-5)

        g_norm = max(1e-18, max(abs(an["G"][i][j]) for i in range(4) for j in range(4)))
        c_norm_reg = max(1e-24, max(abs(an["C"][i][j]) for i in range(4) for j in range(4)))
        for r_idx in range(4):
            for c_idx in range(4):
                g_an = an["G"][r_idx][c_idx]
                c_an = an["C"][r_idx][c_idx]
                g_cs, c_cs = Jcs[r_idx][c_idx], Jcs[4 + r_idx][c_idx]
                g_fd, c_fd = Jfd[r_idx][c_idx], Jfd[4 + r_idx][c_idx]
                # Complex-step avoids subtracting nearby evaluations.
                g_scale = max(1e-18, abs(g_an), abs(g_cs))
                c_scale = max(1e-24, abs(c_an), abs(c_cs))
                worst_cs_rel = max(worst_cs_rel, abs(g_an - g_cs) / g_scale, abs(c_an - c_cs) / c_scale)
                # FD suffers O(eps*|V|/h) cancellation at 400V common mode: normalize by matrix norm
                worst_fd_rel = max(worst_fd_rel, abs(g_an - g_fd) / g_norm, abs(c_an - c_fd) / c_norm_reg)

        # Conservation checks
        q_scale = max(1e-24, sum(abs(q) for q in an["Q"]))
        worst_q_sum = max(worst_q_sum, abs(sum(an["Q"])) / q_scale)
        c_norm = max(1e-24, max(abs(an["C"][i][j]) for i in range(4) for j in range(4)))
        for idx in range(4):
            row_s = abs(sum(an["C"][idx][j] for j in range(4))) / c_norm
            col_s = abs(sum(an["C"][i][idx] for i in range(4))) / c_norm
            worst_row_col_sum = max(worst_row_col_sum, row_s, col_s)

        # D <-> S symmetry check
        v_swap = [v[2], v[1], v[0], v[3]]
        an_sw = ekv_eval(dev, v_swap)
        i_scale = max(1e-18, abs(an["I"][0]))
        worst_sym_err = max(
            worst_sym_err,
            abs(an["I"][0] + an_sw["I"][0]) / i_scale,
            abs(an["Q"][0] - an_sw["Q"][2]) / q_scale,
            abs(an["Q"][2] - an_sw["Q"][0]) / q_scale,
        )

        if name == "nmos_strong_sat":
            # Check non-reciprocity: C_dg vs C_gd (row 0 col 1 vs row 1 col 0)
            c_dg = an["C"][0][1]
            c_gd = an["C"][1][0]
            nonrecip_ratio = abs(c_dg - c_gd) / max(abs(c_dg), abs(c_gd))

    return {
        "regime_count": len(regimes),
        "worst_analytical_vs_complex_step_rel": worst_cs_rel,
        "worst_analytical_vs_richardson_fd_rel": worst_fd_rel,
        "worst_charge_neutrality_rel": worst_q_sum,
        "worst_transcap_row_col_sum_rel": worst_row_col_sum,
        "worst_ds_symmetry_rel": worst_sym_err,
        "sat_nonreciprocity_ratio": nonrecip_ratio,
    }


def ekv_inverter_transient_oracle(
    vdd: float = 1.2,
    c_load: float = 5e-15,
    c_miller: float = 0.5e-15,
    t_delay: float = 100e-12,
    t_rise: float = 40e-12,
    t_width: float = 400e-12,
    t_fall: float = 40e-12,
    t_stop: float = 1.0e-9,
) -> dict[str, Any]:
    """Independent transient reference for a charge-conserving EKV CMOS inverter.

    Cross-checks TWO completely different mathematical formulations:
      Formulation 1 (Voltage-state GL3):
        C_eff(vo, vi) * dvo/dt = -I_out(vo, vi) - C_in(vo, vi) * dvi/dt
      Formulation 2 (Charge-state GL3 — integrates total nodal charge q_out directly!):
        dq_out/dt = -I_out(vo(q_out, vi), vi)  with Newton inversion Q_out(vo, vi) = q_out
      Formulation 3 (Explicit RK4 on voltage-state)

    Verifies:
      - Exact agreement between voltage-state GL3, charge-state GL3, and RK4
      - Miller overshoot above Vdd (forcing PMOS into D<->S reversal!)
      - Exact nodal charge conservation: int I_out dt + Q_out(T) - Q_out(0) == 0
      - Exact global 3-terminal charge conservation: Q_vdd + Q_vin + Q_gnd == 0
    """
    nmos = EkvParams(polarity=1, vto=0.35, n=1.25, kp=220e-6, w=1.0e-6, l=180e-9)
    pmos = EkvParams(polarity=-1, vto=-0.35, n=1.28, kp=110e-6, w=2.0e-6, l=180e-9)

    t1 = t_delay
    t2 = t_delay + t_rise
    t3 = t2 + t_width
    t4 = t3 + t_fall
    bps = (t1, t2, t3, t4)

    def vin_and_dot(t: float) -> tuple[float, float]:
        if t < t1:
            return 0.0, 0.0
        if t < t2:
            return vdd * (t - t1) / t_rise, vdd / t_rise
        if t < t3:
            return vdd, 0.0
        if t < t4:
            return vdd * (1.0 - (t - t3) / t_fall), -vdd / t_fall
        return 0.0, 0.0

    def node_eval(vo: float, vi: float) -> tuple[float, float, float, float]:
        """Return (I_out, Q_out, dQ_out/dvo, dQ_out/dvi)."""
        en = ekv_eval(nmos, [vo, vi, 0.0, 0.0])
        ep = ekv_eval(pmos, [vo, vi, vdd, vdd])
        i_out = en["I"][0] + ep["I"][0]
        q_out = c_load * vo + c_miller * (vo - vi) + en["Q"][0] + ep["Q"][0]
        dq_dvo = c_load + c_miller + en["C"][0][0] + ep["C"][0][0]
        dq_dvi = -c_miller + en["C"][0][1] + ep["C"][0][1]
        return i_out, q_out, dq_dvo, dq_dvi

    # Find exact DC operating point at t=0 (vi = 0)
    vo0 = vdd
    for _ in range(30):
        en = ekv_eval(nmos, [vo0, 0.0, 0.0, 0.0])
        ep = ekv_eval(pmos, [vo0, 0.0, vdd, vdd])
        f = en["I"][0] + ep["I"][0]
        df = en["G"][0][0] + ep["G"][0][0]
        step = f / df
        vo0 -= step
        if abs(step) < 1e-15:
            break
    else:
        raise ArithmeticError("EKV DC operating point failed to converge")
    _, q_out0, _, _ = node_eval(vo0, 0.0)

    # Formulation 1: Voltage-state GL3
    def rhs_v(t: float, y: Sequence[float]) -> list[float]:
        vi, vidot = vin_and_dot(t)
        i_out, _, dq_dvo, dq_dvi = node_eval(y[0], vi)
        return [-(i_out + dq_dvi * vidot) / dq_dvo]

    ts_v, ys_v, st_v = gl3_ode(rhs_v, [vo0], 0.0, t_stop, steps=800, breakpoints=bps)
    ts_rk, ys_rk = rk4_ode(rhs_v, [vo0], 0.0, t_stop, steps=2000, breakpoints=bps)

    # Formulation 2: Charge-state GL3 (state is q_out directly!)
    vo_guess = [vo0]

    def invert_vo(q_target: float, vi: float) -> float:
        vo = vo_guess[0]
        for _ in range(25):
            _, q_cur, dq_dvo, _ = node_eval(vo, vi)
            err = q_cur - q_target
            step = err / dq_dvo
            vo -= step
            if abs(step) <= 1e-14:
                break
        else:
            raise ArithmeticError(f"EKV transient charge inversion failed at q={q_target}")
        vo_guess[0] = vo
        return vo

    def rhs_q(t: float, y: Sequence[float]) -> list[float]:
        vi, _ = vin_and_dot(t)
        vo = invert_vo(y[0], vi)
        i_out, _, _, _ = node_eval(vo, vi)
        return [-i_out]

    ts_q, ys_q, _ = gl3_ode(rhs_q, [q_out0], 0.0, t_stop, steps=800, breakpoints=bps)
    vo_f_v = ys_v[-1][0]
    # Comparing only the last settled sample can mask a wrong transition.
    if ts_v != ts_q:
        raise ValueError("Expected identical GL3 stage grids")
    vo_from_q = [invert_vo(q[0], vin_and_dot(t)[0]) for t, q in zip(ts_q, ys_q)]
    vo_f_q = vo_from_q[-1]
    vo_f_rk = ys_rk[-1][0]

    # Observables from voltage-state GL3
    vo_list = [y[0] for y in ys_v]
    t_fall_50 = first_crossing(ts_v, vo_list, 0.5 * vdd, direction="falling")
    t_rise_50 = first_crossing(ts_v, vo_list, 0.5 * vdd, direction="rising")
    peak_v = max(vo_list)
    trough_v = min(vo_list)

    # Check exact nodal charge conservation: int_0^T I_out dt + Q_out(T) - Q_out(0) == 0
    _, q_out_T, _, _ = node_eval(vo_f_v, 0.0)
    int_i_out = gl3_integrate_functional(ts_v, st_v, lambda t, y: node_eval(y[0], vin_and_dot(t)[0])[0])
    nodal_q_residual = int_i_out + (q_out_T - q_out0)

    # Supply charge delivered by Vdd:
    # i_vdd = -(I_s_pmos + I_b_pmos + d(Q_s_pmos + Q_b_pmos)/dt)
    # Using exact integral of static + endpoint change of charge:
    ep0 = ekv_eval(pmos, [vo0, 0.0, vdd, vdd])
    epT = ekv_eval(pmos, [vo_f_v, 0.0, vdd, vdd])
    en0 = ekv_eval(nmos, [vo0, 0.0, 0.0, 0.0])
    enT = ekv_eval(nmos, [vo_f_v, 0.0, 0.0, 0.0])

    int_is_pmos = gl3_integrate_functional(
        ts_v, st_v, lambda t, y: ekv_eval(pmos, [y[0], vin_and_dot(t)[0], vdd, vdd])["I"][2]
    )
    int_is_nmos = gl3_integrate_functional(
        ts_v, st_v, lambda t, y: ekv_eval(nmos, [y[0], vin_and_dot(t)[0], 0.0, 0.0])["I"][2]
    )
    # Charge leaving Vdd into circuit (i.e. -int i(Vdd) dt where i(Vdd) enters + pin):
    q_vdd_delivered = int_is_pmos + ((epT["Q"][2] + epT["Q"][3]) - (ep0["Q"][2] + ep0["Q"][3]))
    # Charge entering circuit from Vin:
    q_vin_in = (
        (enT["Q"][1] + epT["Q"][1] + c_miller * (0.0 - vo_f_v))
        - (en0["Q"][1] + ep0["Q"][1] + c_miller * (0.0 - vo0))
    )
    # Charge entering circuit from GND:
    q_gnd_in = (
        int_is_nmos
        + ((enT["Q"][2] + enT["Q"][3] - c_load * vo_f_v) - (en0["Q"][2] + en0["Q"][3] - c_load * vo0))
    )
    # The terminal charges sum to zero, so the external charges must balance.
    global_charge_residual = q_vdd_delivered + q_vin_in + q_gnd_in

    return {
        "params": {
            "vdd": vdd, "c_load": c_load, "c_miller": c_miller,
            "t_delay": t_delay, "t_rise": t_rise, "t_width": t_width, "t_fall": t_fall, "t_stop": t_stop,
        },
        "vo_dc": vo0,
        "vo_final": vo_f_v,
        "fall_50": t_fall_50,
        "rise_50": t_rise_50,
        "peak_v": peak_v,
        "trough_v": trough_v,
        "pmos_reversal_overshoot_v": peak_v - vdd,
        "nmos_reversal_undershoot_v": -trough_v,
        "q_vdd_delivered": q_vdd_delivered,
        "q_vdd_src_integral": -q_vdd_delivered,
        "e_vdd_delivered": vdd * q_vdd_delivered,
        "nodal_charge_conservation_residual": nodal_q_residual,
        "global_charge_conservation_residual": global_charge_residual,
        "cross_check": {
            "max_charge_vs_voltage_v": max(abs(a-b) for a, b in zip(vo_from_q, vo_list)),
            "rk4_minus_gl3_fall_s": first_crossing(ts_rk, [v[0] for v in ys_rk], 0.5*vdd, "falling") - t_fall_50,
            "rk4_minus_gl3_rise_s": first_crossing(ts_rk, [v[0] for v in ys_rk], 0.5*vdd, "rising") - t_rise_50,
            "charge_state_vs_voltage_state_vo_err": vo_f_q - vo_f_v,
            "rk4_vs_gl3_vo_err": vo_f_rk - vo_f_v,
        },
    }


# =============================================================================
# MASTER ORACLE SUITE BUILDER & TRACE CHECKER
# =============================================================================


TRANSIENTS = {
    "A1_clamped_ramp_forward": clamped_moving_cap_analytic,
    "A2_clamped_ramp_reverse": lambda: clamped_moving_cap_analytic(2e-12, 1e-12),
    "A3a_series_rc_forward": lambda: series_rc_moving_cap_analytic(500e3, 1e-12, 2e-12, 1e-6, 1.0, v_init=1.0),
    "A3b_series_rc_reverse_boost": lambda: series_rc_moving_cap_analytic(250e3, 2e-12, 1e-12, 1e-6, 1.0, v_init=1.0),
    "A3c_series_rc_ramp_v": lambda: series_rc_moving_cap_analytic(500e3, 1e-12, 2e-12, 1e-6, 0.0, v_slope=1e6),
    "A4_piecewise_trapezoid": piecewise_trapezoid_moving_cap,
    "A5_mems_parametric_pump": mems_parametric_pump_oracle,
    "B1_voltage_driven_sat": nl_inductor_voltage_driven_oracle,
    "B2_rl_bipolar_pulse": nl_inductor_rl_pulse_oracle,
    "B3_rlc_anharmonic_ring": nl_inductor_rlc_ring_oracle,
    "C2_inverter_transient": ekv_inverter_transient_oracle,
}


def build_all_oracles() -> dict[str, Any]:
    """Generate reference values and cross-checks in SI units."""
    data = {}
    for prefix, name in [("A", "suite_a_moving_cap"), ("B", "suite_b_saturating_inductor"),
                         ("C", "suite_c_ekv_ward_dutton_mos")]:
        data[name] = {key: fn() for key, fn in TRANSIENTS.items() if key.startswith(prefix)}
    data["suite_a_moving_cap"]["A6_sensitivities"] = moving_cap_sensitivity_oracle()
    data["suite_c_ekv_ward_dutton_mos"]["C1_jacobian_and_conservation"] = ekv_jacobian_verification_suite()
    return data


def check_trace_csv(
    case_name: str,
    trace_path: Path,
    vcol: str | None = None,
    icol: str | None = None,
    rtol: float = 1e-3,
    atol_v: float = 1e-6,
    atol_i: float = 1e-9,
    atol_q: float = 1e-15,
    atol_e: float = 1e-15,
) -> dict[str, Any]:
    """Check SI-unit time, voltage and current samples against a transient case.

    Use source current (positive entering the source) for A1–A4 and C2.
    A5 and B use loop current in the direction defined by their equations.
    """
    if not all(math.isfinite(x) and x >= 0 for x in (rtol, atol_v, atol_i, atol_q, atol_e)):
        raise ValueError("Expected finite, nonnegative error tolerances")
    if case_name not in TRANSIENTS:
        raise ValueError(f"Expected a transient case from {sorted(TRANSIENTS)}")
    voltage_needed = case_name[:2] not in ("B1", "B2")
    if not icol or bool(vcol) != voltage_needed:
        required = "--vcol and --icol" if voltage_needed else "only --icol"
        raise ValueError(f"{case_name} requires {required}")
    with trace_path.open(newline="") as f:
        reader = csv.reader(f)
        header = [h.strip() for h in next(reader, [])]
        if not header or len(set(header)) != len(header):
            raise ValueError("Trace must have a header with distinct column names")
        if icol == vcol or icol not in header[1:] or (vcol and vcol not in header[1:]):
            raise ValueError(f"Missing or repeated signal name in header {header}")
        rows = []
        for line, row in enumerate(reader, 2):
            if not row:
                continue
            vals = list(map(float, row))
            if len(vals) != len(header) or not all(map(math.isfinite, vals)):
                raise ValueError(f"Trace row {line} is ragged or nonfinite")
            if rows and vals[0] <= rows[-1][0]:
                raise ValueError(f"Trace time must increase strictly at row {line}")
            rows.append(vals)
    if len(rows) < 2:
        raise ValueError("Trace needs at least two samples")

    ref = TRANSIENTS[case_name]()
    p = ref["params"]
    ts = [row[0] for row in rows]
    end = p.get("t_stop", p.get("t3"))
    if ts[0] != 0.0 or not math.isclose(ts[-1], end, rel_tol=1e-12):
        raise ValueError(f"Expected trace on [0, {end}], got [{ts[0]}, {ts[-1]}]")
    i_index = header.index(icol)
    v_index = header.index(vcol) if vcol else None
    current = [row[i_index] for row in rows]
    voltage = [row[v_index] for row in rows] if v_index is not None else []
    errors = {}

    def verify(key, got, expected, atol):
        limit = atol + rtol * abs(expected)
        err = None if got is None else got - expected
        errors[key] = dict(got=got, expected=expected, err=err, limit=limit,
                           ok=err is not None and abs(err) <= limit)

    def integrate(samples):
        return math.fsum(0.5 * (b - a) * (x + y)
                         for (a, x), (b, y) in pairwise(zip(ts, samples)))

    if "q_src_integral" in ref:
        verify("q_src_integral", integrate(current), ref["q_src_integral"], atol_q)
        if "v_cap" in ref:
            verify("v_cap", max(voltage, key=lambda v: abs(v-ref["v_cap"])), ref["v_cap"], atol_v)
            verify("i_src", max(current, key=lambda i: abs(i-ref["i_src"])), ref["i_src"], atol_i)
            drive = [p["v_clamp"]] * len(ts)
            capacitance = [p["c0"] + p["alpha"] * t for t in ts]
        else:
            verify("vc_final", voltage[-1], ref["vc_final"], atol_v)
            verify("i_src_final", current[-1], -ref["i_cap_final"], atol_i)
            if "t3" in p:
                drive = [p["v0"]] * len(ts)
                capacitance = [
                    p["c_low"] + (p["c_high"] - p["c_low"])
                    * min(1.0, t / p["t1"], (p["t3"] - t) / (p["t3"] - p["t2"]))
                    for t in ts
                ]
            else:
                drive = [p["v_a"] + p["v_slope"] * t for t in ts]
                capacitance = [p["c0"] + p["alpha"] * t for t in ts]
            kcl = max(abs(i - (v - src) / p["r"]) for i, v, src in zip(current, voltage, drive))
            verify("max_kcl_error", kcl, 0, atol_i + rtol * max(map(abs, current)))
        delivered = -integrate([v*i for v, i in zip(drive, current)])
        field = 0.5 * (capacitance[-1]*voltage[-1]**2 - capacitance[0]*voltage[0]**2)
        work = math.fsum(0.25 * (cb-ca) * (va**2 + vb**2)
                         for (ca, va), (cb, vb) in pairwise(zip(capacitance, voltage)))
        resistor = p.get("r", 0.0) * integrate([i*i for i in current])
        for key, got in [("e_src", delivered), ("du_e", field), ("w_mech", work), ("e_r", resistor)]:
            verify(key, got, ref.get(key, 0.0), atol_e)
        verify("energy_balance", delivered-field-work-resistor, 0, atol_e + rtol*abs(ref["e_src"]))
    elif case_name.startswith("C2"):
        verify("q_vdd_src_integral", integrate(current), ref["q_vdd_src_integral"], atol_q)
        verify("peak_v", max(voltage), ref["peak_v"], atol_v)
        verify("trough_v", min(voltage), ref["trough_v"], atol_v)
        verify("vo_final", voltage[-1], ref["vo_final"], atol_v)
        for edge, direction in (("rise", "rising"), ("fall", "falling")):
            at = first_crossing(ts, voltage, 0.5 * p["vdd"], direction)
            verify(edge+"_50", at, ref[edge+"_50"], 1e-13)
    else:
        verify("i_final", current[-1], ref["i_final"], atol_i)
        if voltage:
            verify("vc_final", voltage[-1], ref["vc_final"], atol_v)
        if case_name.startswith("A5"):
            verify("peak_abs_vc", max(map(abs, voltage)), ref["peak_abs_vc"], atol_v)
        elif case_name.startswith("B1"):
            verify("e_src", p["v0"] * integrate(current), ref["e_src"], atol_e)
        elif case_name.startswith("B2"):
            verify("i_at_switch", max(current), ref["i_at_switch"], atol_i)
            verify("i_zero_crossing", first_crossing(ts, current, 0, "falling"), ref["i_zero_crossing"], 1e-13)
        elif case_name.startswith("B3"):
            verify("i_peak", max(current), ref["i_peak"], atol_i)
            verify("vc_first_zero", first_crossing(ts, voltage, 0, "falling"), ref["vc_first_zero"], 1e-13)
    return dict(case=case_name, samples=len(rows), t_end=ts[-1], errors=errors,
                passed=bool(errors) and all(e["ok"] for e in errors.values()))


def self_test() -> dict[str, Any]:
    """Cross-check reference values against analytic and numerical controls."""
    integrators_self_test()
    data = build_all_oracles()

    # Suite A assertions
    a1 = data["suite_a_moving_cap"]["A1_clamped_ramp_forward"]
    assert abs(a1["i_cap"] - 1e-6) < 1e-21
    assert abs(a1["q_delivered"] - 1e-12) < 1e-27
    assert abs(a1["e_src"] - 1e-12) < 1e-27
    assert abs(a1["du_e"] - 0.5e-12) < 1e-27
    assert abs(a1["w_mech"] - 0.5e-12) < 1e-27
    assert abs(a1["energy_balance_residual"]) < 1e-27

    a2 = data["suite_a_moving_cap"]["A2_clamped_ramp_reverse"]
    assert abs(a2["i_cap"] + 1e-6) < 1e-21
    assert abs(a2["e_src"] + 1e-12) < 1e-27
    assert abs(a2["energy_balance_residual"]) < 1e-27

    a3a = data["suite_a_moving_cap"]["A3a_series_rc_forward"]
    # Exact rational check: R*alpha = 0.5, beta = 2 -> vc(T) = 17/24 V!
    assert abs(a3a["vc_final"] - 17.0 / 24.0) < 1e-15, f"Expected 17/24, got {a3a['vc_final']}"
    assert abs(a3a["q_integral_residual"]) < 1e-24
    assert abs(a3a["energy_balance_residual"]) < 1e-24
    assert abs(a3a["cross_check"]["gl3_vc_err"]) < 1e-12
    assert abs(a3a["cross_check"]["rk4_vc_err"]) < 1e-11

    a3b = data["suite_a_moving_cap"]["A3b_series_rc_reverse_boost"]
    # Exact rational check: R*alpha = -0.25, beta = -4 -> vc(T) = 31/24 V (voltage boost > 1V!)
    assert abs(a3b["vc_final"] - 31.0 / 24.0) < 1e-14, f"Expected 31/24, got {a3b['vc_final']}"
    assert a3b["e_src"] < 0.0, "Reversed motion must return net electrical energy to source"
    assert abs(a3b["energy_balance_residual"]) < 1e-24
    assert abs(a3b["cross_check"]["gl3_vc_err"]) < 1e-12

    a3c = data["suite_a_moving_cap"]["A3c_series_rc_ramp_v"]
    assert abs(a3c["energy_balance_residual"]) < 1e-24
    assert abs(a3c["cross_check"]["gl3_vc_err"]) < 1e-12
    assert abs(a3c["cross_check"]["rk4_vc_err"]) < 1e-11

    # Each power primitive has a logarithmic limit on a reverse ramp.
    for resistance in (500e3, 1e6):
        for offset in (0.0, -1e-12, 1e-12):
            near = series_rc_moving_cap_analytic(resistance*(1 + offset), 2e-12, 1e-12,
                                                  1e-6, 0.0, 1e6)
            assert abs(near["cross_check"]["gl3_vc_err"]) < 1e-12, near

    a4 = data["suite_a_moving_cap"]["A4_piecewise_trapezoid"]
    assert abs(a4["energy_balance_residual"]) < 1e-24
    assert a4["w_mech"] < 0.0, "Cyclic C(t) pumping must absorb net mechanical work"
    assert abs(a4["cross_check"]["gl3_vc_final_err"]) < 1e-12
    assert abs(a4["cross_check"]["gl3_w_mech_err"]) < 1e-22

    a5 = data["suite_a_moving_cap"]["A5_mems_parametric_pump"]
    assert a5["amplification_ratio"] > 5.0, f"Expected parametric amplification, got {a5['amplification_ratio']}"
    assert a5["w_mech"] < 0.0, "Parametric pump must convert mechanical work into electrical energy"
    assert abs(a5["energy_balance_residual"]) < 1e-20
    assert abs(a5["cross_check"]["gl3_refinement_vc_err"]) < 1e-10
    assert abs(a5["cross_check"]["rk4_vc_err"]) < 1e-9

    a6 = data["suite_a_moving_cap"]["A6_sensitivities"]
    assert a6["cross_check"]["dvc_dc0_closed_vs_complex_rel_err"] < 1e-14
    assert a6["cross_check"]["max_complex_vs_fd_rel_err"] < 1e-9

    # Suite B assertions
    b1 = data["suite_b_saturating_inductor"]["B1_voltage_driven_sat"]
    assert abs(b1["energy_balance_residual"]) < 1e-20
    assert abs(b1["u_mag_final"] - b1["naive_linear_energy_wrong"]) / b1["u_mag_final"] > 0.25

    b2 = data["suite_b_saturating_inductor"]["B2_rl_bipolar_pulse"]
    assert abs(b2["flux_balance_residual"]) < 1e-18
    assert abs(b2["energy_balance_residual"]) < 1e-18
    assert abs(b2["cross_check"]["separable_t_switch_err"]) < 1e-16
    assert abs(b2["cross_check"]["rk4_i_final_err"]) < 1e-10

    b3 = data["suite_b_saturating_inductor"]["B3_rlc_anharmonic_ring"]
    assert abs(b3["energy_balance_residual"]) / b3["u_e_init"] < 1e-10
    assert abs(b3["cross_check"]["rk4_vc_final_err"]) < 1e-8
    assert b3["vc_first_zero"] < b3["linear_quarter_period"], "Saturation must accelerate zero crossing"

    # A high seed previously gave q=4.016e-9 after 16 failed Halley steps.
    x = -3.775625441717975
    q, _ = _solve_ekv_q_real(x)
    assert abs(2*q + math.log(q) - x) < 1e-14
    assert abs(q - _solve_ekv_q_complex(complex(x))) < 1e-14

    # Suite C assertions
    c1 = data["suite_c_ekv_ward_dutton_mos"]["C1_jacobian_and_conservation"]
    assert c1["worst_analytical_vs_complex_step_rel"] < 1e-12, c1
    assert c1["worst_analytical_vs_richardson_fd_rel"] < 1e-8, c1
    assert c1["worst_charge_neutrality_rel"] < 1e-14, c1
    assert c1["worst_transcap_row_col_sum_rel"] < 1e-13, c1
    assert c1["worst_ds_symmetry_rel"] < 1e-14, c1
    assert c1["sat_nonreciprocity_ratio"] > 0.25, c1

    c2 = data["suite_c_ekv_ward_dutton_mos"]["C2_inverter_transient"]
    assert abs(c2["nodal_charge_conservation_residual"]) < 1e-18, c2
    assert abs(c2["global_charge_conservation_residual"]) < 1e-18, c2
    assert abs(c2["cross_check"]["charge_state_vs_voltage_state_vo_err"]) < 1e-12, c2
    assert abs(c2["cross_check"]["rk4_vs_gl3_vo_err"]) < 1e-11, c2
    assert c2["cross_check"]["max_charge_vs_voltage_v"] < 1e-6, c2
    assert abs(c2["cross_check"]["rk4_minus_gl3_fall_s"]) < 1e-13, c2
    assert abs(c2["cross_check"]["rk4_minus_gl3_rise_s"]) < 1e-13, c2
    assert c2["pmos_reversal_overshoot_v"] > 0.01, "Expected Miller overshoot driving PMOS reversal"

    # Negative-control check on check_trace_csv: must PASS exact trace and REJECT naive I=C*dv/dt=0 bug
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        good_csv = Path(tmp) / "good.csv"
        bad_csv = Path(tmp) / "bad_naive.csv"
        good_csv.write_text("time,v(out),i(Vsrc)\n0,1.0,-1e-6\n5e-7,1.0,-1e-6\n1e-6,1.0,-1e-6\n")
        bad_csv.write_text("time,v(out),i(Vsrc)\n0,1.0,0.0\n5e-7,1.0,0.0\n1e-6,1.0,0.0\n")
        ok_rep = check_trace_csv("A1_clamped_ramp_forward", good_csv, vcol="v(out)", icol="i(Vsrc)")
        bad_rep = check_trace_csv("A1_clamped_ramp_forward", bad_csv, vcol="v(out)", icol="i(Vsrc)")
        assert ok_rep["passed"], f"Exact synthetic A1 trace failed check: {ok_rep}"
        assert not bad_rep["passed"] and not bad_rep["errors"]["q_src_integral"]["ok"], \
            f"Naive I=0 bug was NOT caught by check_trace_csv: {bad_rep}"

        for malformed in ("0,1,-1e-6\n5e-7,1,-1e-6", "0,1,-1e-6\n1e-6,nan,-1e-6"):
            bad_csv.write_text(f"time,v(out),i(Vsrc)\n{malformed}\n")
            try:
                check_trace_csv("A1_clamped_ramp_forward", bad_csv, "v(out)", "i(Vsrc)")
            except ValueError:
                pass
            else:
                raise AssertionError("Invalid trace accepted")
        for case in ("A1_clamped_ramp_forward", "A6_sensitivities"):
            try:
                check_trace_csv(case, good_csv)
            except ValueError:
                pass
            else:
                raise AssertionError("Trace with no comparable samples accepted")

    return data


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="Cross-check the references")
    parser.add_argument("--dump-json", nargs="?", const="-", help="Emit full JSON truth table")
    parser.add_argument("--check-trace", nargs=2, metavar=("CASE", "CSV"), help="Check a CSV trace against CASE")
    parser.add_argument("--vcol", help="Voltage column name in CSV trace")
    parser.add_argument("--icol", help="Source current column name in CSV trace")
    parser.add_argument("--rtol", type=float, default=1e-3)
    args = parser.parse_args()

    data = None
    if args.self_test or (not args.dump_json and not args.check_trace):
        data = self_test()
        if not args.dump_json:
            print("13 reference calculations passed self-checks")
            a1 = data["suite_a_moving_cap"]["A1_clamped_ramp_forward"]
            a3a = data["suite_a_moving_cap"]["A3a_series_rc_forward"]
            a3b = data["suite_a_moving_cap"]["A3b_series_rc_reverse_boost"]
            a5 = data["suite_a_moving_cap"]["A5_mems_parametric_pump"]
            b2 = data["suite_b_saturating_inductor"]["B2_rl_bipolar_pulse"]
            c1 = data["suite_c_ekv_ward_dutton_mos"]["C1_jacobian_and_conservation"]
            c2 = data["suite_c_ekv_ward_dutton_mos"]["C2_inverter_transient"]
            print(f"  A1 clamped ramp    : I={a1['i_cap']*1e6:.6f} uA, Q={a1['q_delivered']*1e12:.6f} pC, "
                  f"E_src={a1['e_src']*1e12:.6f} pJ = dUe({a1['du_e']*1e12:.6f}) + W_mech({a1['w_mech']*1e12:.6f})")
            print(f"  A3a series RC fwd  : vc(T)={a3a['vc_final']:.12f} V (exact 17/24), "
                  f"GL3 err={a3a['cross_check']['gl3_vc_err']:+.2e}, E_res={a3a['energy_balance_residual']:+.2e}")
            print(f"  A3b series RC rev  : vc(T)={a3b['vc_final']:.12f} V (exact 31/24 boost!), "
                  f"E_src={a3b['e_src']*1e12:+.6f} pJ (returned)")
            print(f"  A5 MEMS param pump : gain={a5['amplification_ratio']:.3f}x, "
                  f"W_mech={a5['w_mech']*1e15:+.4f} fJ, E_res={a5['energy_balance_residual']:+.2e}")
            print(f"  B2 sat-L RL pulse  : i(tsw)={b2['i_at_switch']*1e3:.4f} mA, t_zero={b2['i_zero_crossing']*1e9:.4f} ns, "
                  f"sep_err={b2['cross_check']['separable_t_switch_err']:+.2e}, E_res={b2['energy_balance_residual']:+.2e}")
            print(f"  C1 EKV-WD Jacobian : max_cs_rel={c1['worst_analytical_vs_complex_step_rel']:.2e}, "
                  f"Q_sum={c1['worst_charge_neutrality_rel']:.2e}, C_rc_sum={c1['worst_transcap_row_col_sum_rel']:.2e}")
            print(f"  C2 EKV inverter    : fall={c2['fall_50']*1e12:.3f} ps, rise={c2['rise_50']*1e12:.3f} ps, "
                  f"overshoot={c2['pmos_reversal_overshoot_v']*1e3:.2f} mV, peak Q vs V error={c2['cross_check']['max_charge_vs_voltage_v']:.2e} V")
    if args.dump_json:
        data = data or build_all_oracles()
        txt = json.dumps(data, indent=2, allow_nan=False)
        if args.dump_json == "-":
            print(txt)
        else:
            Path(args.dump_json).write_text(txt + "\n")
    if args.check_trace:
        case_name, csv_path = args.check_trace
        try:
            report = check_trace_csv(case_name, Path(csv_path), vcol=args.vcol, icol=args.icol, rtol=args.rtol)
        except (OSError, ValueError, csv.Error) as exc:
            parser.error(str(exc))
        print(json.dumps(report, indent=2, allow_nan=False))
        return 0 if report["passed"] else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
