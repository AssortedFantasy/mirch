# A pulse on the quiet wire

Drive a 10 cm pair from a stiff source on A. Hold B at the return
voltage. Which sign of crosstalk will the far-end receiver on B see?

```sh
python3 tests/coupled/check.py out/mirch
```

Use the [example pair](../../docs/ports.md#couple-two-traces) with a
1.8 V ramp between 100 and 160 ps. Terminate each far pin with 60 Ω
to the common return and bridge them with 240 Ω. Measured relative to
that return, the two independent propagation coordinates are
`Ve = (Va + Vb)/2` and `Vo = (Va − Vb)/2`. Each gets a 0.9 V ramp.
With both winding dots at TX, the per-length parameters become

| Mode | L | C | R | G | Impedance | Flight |
|---|---:|---:|---:|---:|---:|---:|
| Even | 360 nH/m | 100 pF/m | 36 Ω/m | 10 mS/m | 60 Ω | 600 ps |
| Odd | 200 nH/m | 125 pF/m | 36 Ω/m | 22.5 mS/m | 40 Ω | 500 ps |

The even mode adds the mutual inductance to self L. The odd mode
subtracts it and adds twice the inter-wire admittance to each shunt.
Each mode satisfies R/L = G/C, so loss causes pure attenuation, with
no change of pulse shape. The bridge sees zero even-mode voltage and
looks like two 120 Ω resistors to virtual ground in the odd mode.
Both modes therefore see matched loads.

The receiver on B sees Ve − Vo. While only the odd mode has arrived,
expect −0.9 exp(−0.09) V. Once both have arrived expect
0.9 [exp(−0.06) − exp(−0.09)] V. In the [test](check.py) of the
split-delay model the corresponding samples at 698 and 890 ps were
−822.538 mV and +25.050 mV. The modal transform at each end returns
Ia = Ie + Io and Ib = Ie − Io. Terminal power is twice the sum of
modal powers, with the same scale at both ends.

The π ladder exposes a bandwidth trap. At a 320 MHz design limit and
0.005 absolute S tolerance, doubling from 8 to 16 sections cuts the
largest error in the 4×4 S matrix about fourfold on nine independent
frequencies. But the 60 ps ramp contains much higher frequencies.
At 590 ps, 10 ps before any signal could arrive, the same ladders
predict −133 and −97 mV. Even at 64 sections (1 GHz and 0.002),
BDF with a 4 ps step ceiling still gives about −24 mV and the 890 ps
sample is only +7 mV. The choice of spatial mesh and the transient
error budget require separate checks. These are schematic examples
with a common ideal return. They omit rail coupling, radiation and
measured conductor asymmetry.

For a nonlinear transmitter, see [the NMOS drive and polarity
reversal](../../bench/ports/recover.md#when-does-a-quiet-pin-change-polarity).
The same example checks the dispersive four-port through an independent
matrix exponential.

## Dispersion

The [dispersive 40 mm example](../../docs/ports.md#include-conductor-and-dielectric-dispersion)
has Z = 2500 Y for the series impedance and shunt admittance per metre.
Use a matched source and load, with a 2 V ramp from 100 to 500 ps.
After the source divider the launch is 1 V. The distributed solution has
a 200 ps delay, DC gain exp(−0.01) and transfer

```text
H(s) = exp(−0.01 − s·200 ps − 0.2 s/(s+w)),    w = 2π·500 MHz
     = exp(−0.21 − s·200 ps) Σ (0.2^k/k!) (w/(s+w))^k .
```

Each term after the delay corresponds to k cascaded first-order filters
on the launch. Integrate the Erlang step response over the 400 ps ramp.
Using k = 0…17 omits less than 10⁻²⁷ V since each normalized filter
response is bounded by 1 V. This calculation uses no circuit solver.

At 540 ps this gives **515.958 mV**. A 16-section mesh with BDF and a
4 ps step ceiling gives 515.897 mV. Removing the poles and keeping the
DC losses gives 593.953 mV. At 740 ps the 16-section approximation
misses by 1.52 mV. Doubling to 32 sections still misses by 1.58 mV
in the opposite direction, despite lower sampled S error. At 64 sections
the error there drops to 0.46 mV. Run at 1.5 GHz with `min_sections`
16, 32 and 64 to compare the spatial approximations.

```sh
python3 tests/coupled/check.py out/mirch --references
```

This optional [reference check](../../docs/references.md) runs the
same 16 sections in three solvers with a 0.1 ps ceiling. Against
Mirch BDF at reltol 10⁻⁷, the largest differences at 540, 900, 1140,
1700 and 2300 ps were 0.516 µV for ngspice 47 and 0.492 µV for
Xyce 7.10.0. The [line driver](../../bench/line/check.py) tightens
Xyce's AT matching window. A default-window trial moved the 540 ps
sample by 2.18 mV compared with the trace at the requested time.
These comparisons test the finite circuit and measurement semantics.
They cannot establish that any particular cable has these poles.

## The quiet end of a long line

`early_crosstalk` samples the first 66 ps after the drive starts. Both
modes take 419 ps to traverse the line. Their impedances differ, so the
two 50 Ω loads reflect them differently even at equal velocity.

An independent calculation splits the finite ladder into even and odd
modes with section parameters `(1.25 L, C)` and `(.75 L, 5 C/3)`.
For each mode drive through 50 Ω with half the source voltage, integrate
`L di/dt = v_left - v_right` and `C dv/dt = i_left - i_right` using
half capacitors at both ends, then subtract the two mode voltages.
Fourth-order Runge–Kutta at 12.5 and 6.25 fs gave a near-end crest
of 64.43928602 mV at 143.366 ps. Doubling the section count and length
leaves this early peak unchanged. The 128-section far end reaches
9.99656137 mV at 994.054 ps.

The block solve initially failed at a row with scale 2.64e−167. After
the usual three selective corrections, Mirch continues only if the
largest failing row scale drops by more than 16-fold per group of
three. Each correction still has to pass the original equations.
The 128-section run to 1.6 ns at `rtol=1e-6 atol=1e-9` took 1,670
accepted Radau steps. Earlier, a discarded Radau trial sent the same
deck through 156,085 SDIRK2 steps.
