# Power conversion and distribution

Try the [closed-loop buck](#which-buck-passes-both-line-corners) or the [bypass network](#which-damping-resistor-belongs-on-the-board).

## Which damping resistor belongs on the board?

A 100 mA sinusoidal disturbance enters a supply rail. We want to hold the
ripple amplitude below **50 mV from 10 to 300 MHz**, with a stricter
**30 mV at 300 MHz**. The board already has a 47 nF capacitor behind
1 nH of loop inductance. A local footprint takes a 4.7 nF capacitor in
series with a damping resistor. Choose from 100, 120, 150, 180, 220, 270
and 330 mΩ. Allow ±20% each on the package inductance and local capacitance,
and ±5% on the damping resistor. Other values are fixed.

The [two experiments](../../examples/power/bypass.mi) share a package,
a bulk capacitor and a current source. Compare the bare footprint with
a local capacitor alone, then add 100 mΩ of damping.

```sh
out/mirch run examples/power/bypass.mi --experiment bare tone=300MHz
out/mirch run examples/power/bypass.mi --experiment fitted damping=0mOhm tone=91MHz
out/mirch run examples/power/bypass.mi --experiment fitted damping=100mOhm tone=100MHz
out/mirch run examples/power/bypass.mi --experiment fitted damping=100mOhm tone=91MHz
```

This is a lumped small-signal design exercise. Each sinusoid is tested
separately. A broadband current spectrum, regulator dynamics, layout
coupling and vendor component models would need their own analysis.

### Why the quick sweep picks a bad part

The unpopulated board reaches 83.56 mV at 300 MHz. Fitting the capacitor
with no added resistor brings it down there, but the rail now rings at a
lower frequency. The bypass branch is capacitive while the feed and bulk
paths are inductive. Their reactive currents partly cancel. Near this
antiresonance the rail looks like a high impedance and the same disturbance
produces 276.59 mV at 91 MHz.

With 100 mΩ added, a nominal logarithmic sweep at ten points per decade
plus the endpoint reports at most 48.77 mV. The largest sample occurs at
100 MHz. Ask for just **91 MHz** and the answer jumps to **57.33 mV**.

**Fit 220 mΩ** for the stated model. It is the only listed part that passes
both requirements. Test a weak bypass corner and inspect the actual
resistance. With a 5% low resistor the 10 mΩ capacitor loss brings the
total to 219 mΩ.

```sh
out/mirch inspect examples/power/bypass.mi series --experiment fitted damping=220mOhm ratio=.95
out/mirch run examples/power/bypass.mi --experiment fitted \
    damping=220mOhm ratio=.95 package_L=960pH bypass_C=3.76nF tone=99MHz
python3 bench/power/check.py --show
```

| Series part | One allowed combination that rules it out | Ripple | Limit |
|---|---|---:|---:|
| 100 mΩ | 99 MHz, 960 pH, 3.76 nF, −5% | 82.54 mV | 50 mV |
| 120 mΩ | same | 72.35 mV | 50 mV |
| 150 mΩ | same | 61.84 mV | 50 mV |
| 180 mΩ | same | 54.75 mV | 50 mV |
| 270 mΩ | 300 MHz, 960 pH, 5.64 nF, +5% | 30.24 mV | 30 mV |
| 330 mΩ | same | 33.30 mV | 30 mV |

### Why trust the space between samples?

For the 220 mΩ part the [independent bound](bounds.py) covers the
entire band and tolerance box. It puts ripple at or below **48.5 mV**
throughout, and **28 mV** at the high endpoint. The proof uses exact
rational arithmetic. Angular frequency in Mrad/s lies inside [62, 1885],
and 300 MHz lies inside [1884, 1885]. These slightly expanded intervals
avoid rounding π.

Each parallel branch has impedance R + jX. Its reactance X increases with
frequency, inductance and capacitance, so the endpoints bound X. Over the
resulting rectangle, bound real and imaginary admittance separately.

- Real admittance R/(R²+X²) is largest at the smallest |X|.
  For fixed X, also check R = |X| if it lies inside the allowed range.
- Imaginary admittance −X/(R²+X²) varies monotonically with R for fixed X.
  At each endpoint of R also check X = ±R if in range.

Sum these intervals over the three branches. Distance from the origin
to the nearest and farthest points of the resulting rectangle bounds
the magnitude of total admittance. Compare squared distances to avoid
rounding a square root. If the upper impedance bound exceeds the budget,
bisect the box along its largest relative width. Both halves must pass.
A search limit leaves the result unresolved.

The [checker](check.py) uses Mirch's stream interface to replay each
accepted box center, the misleading coarse sweep and each failure case.
It checks magnitude, real and imaginary voltage against direct complex
division at every point. It also restores the 91 MHz case after all edits.
The enclosure establishes the ideal circuit result across the continuum.
The Mirch checks exercise the generated points only.

## Which buck passes both line corners?

Screen a 500 kHz asynchronous buck at 10.8 and 13.2 V. The reference
rises to 3.3 V over 36 µs. At 50 µs the load ramps from 0.3 to 1.8 A
in 100 ns. Start with the [switch](../../examples/power/buck_switch.cir)
to check the filter, then try the [MOS stage](../../examples/power/buck.cir)
with a smooth comparator and floating CMOS gate driver. They share the
[feedback, load and probes](../../examples/power/buck.inc).

```sh
out/mirch run examples/power/buck_switch.cir
out/mirch run examples/power/buck.cir vin=10.8
python3 bench/power/buck.py --jobs 3
python3 bench/power/buck.py --jobs 4 --full --json
python3 bench/power/buck_reference.py --ngspice out/references/bin/ngspice-47 --show
```

The [host](buck.py) compares three bills of materials by default or
48 with `--full`. Both lines must pass the following checks.

- At most 30 mV peak to peak during 44–50 µs and 154–164 µs.
- At least 3.135 V from 50 µs through 164 µs. Stay within 3.18–3.42 V
  within 18 µs of the end of the load edge and through the stop time.
- Peak inductor current through startup and the load edge at most 85%
  of its rating. At least 85% full-load efficiency.

For the 4.7 µH, 11 µF, 115 mΩ stage the low line dips to 3.1702 V
and reenters the band 1.342 µs after the edge. High line drops to
3.2024 V and stays inside the band for the entire settling window.
The zero elapsed time there still comes with a droop measurement.

| FET with that filter | Modeled cost including catch diode | Worse line efficiency |
|---|---:|---:|
| 115 mΩ | $0.415 | 90.51% |
| 45 mΩ | $0.485 | 91.21% |
| 18 mΩ | $0.605 | 90.91% |

These three passed the full screen. A 10 µH winding with the 11 µF
bank and 115 mΩ switch reaches only 3.062 V at low line. The 4.7 µH,
42 µF, 45 mΩ alternative draws 5.56 A at high line, above its 2.975 A
screening limit. The inductors are linear, so this rejects an excessive
current demand without predicting the saturated current. Costs, capacitance
after bias derating and transistor models are illustrative. Change the
load phase, controller, parasitics or component ratings before applying
these results to another design.

### Can five cycles show 105% efficiency?

Try `out/mirch run examples/power/buck.cir gain=14`. Alternating cycles
grow at high line. Between 154 and 164 µs, the inductor current changes
from 1.93 to 0.88 A and the bank loses about 54 mV. These stores release
energy equivalent to 15.9% of the supply contribution. The window's
output/input ratio reaches **104.9%** and ripple reaches **87.45 mV**.
The output still satisfies the settling band throughout.

The [reference](buck_reference.py) repeats both lines and this changed
gain in ngspice with Gear 2, 1 ns and 0.5 ns step caps. It maps Mirch's
constant MOS overlaps to explicit capacitors and suppresses the extra
level 1 body junctions, following the [earlier buck check](../../tests/transient/reference.py).
It compares both Mirch tolerances with the fine reference, including
gate energy, ripple, load recovery and gate duty (mean gate-source voltage
divided by 5 V). It checks the last rising 3.18 V crossing only after
checking the upper bound and final level.

Use the signed energies −Vin·∫i(Vline) and −5·∫i(Vdrv) for the two
supplies. A clamp feeding an ideal voltage-controlled source cannot measure
the driver's gate charge. The power MOS width sets the stated resistance
in the small-Vds limit at 5 V gate drive. The model excludes controller
consumption, bootstrap losses and nonlinear transistor capacitance.

`buck.py` withholds efficiency unless the LC energy change is at most
0.1% of supply energy and the inductor and bank agree to 10 mA and
1 mV at the end versus both one and five periods earlier. This finite
check can still miss a slowly growing mode. Every run also checks
∫(Vsw − Vout − DCR·iL) = L·ΔiL and ∫(iL − Iload − Vout/10 MΩ) = C·ΔVbank
over those five periods. A failed solve, a missing measurement and an
electrical rejection have separate reports. The 96-case replay withheld
39 efficiency estimates and found 15 uncertain settling times. Each of
these cases independently failed a measured limit.

### Find the minimum price with seven solves

```sh
python3 bench/power/buck.py --cheapest --jobs 6
```

At 50 µs the output must reach 3.135 V. The 30 mV ripple limit in the
preceding window means it must already reach **3.105 V at 44 µs**.
This earlier deadline rules out half the catalog before invoking Mirch.

Let I be the allowed peak current in A, C the bank size in µF and R its
ESR in Ω. The MOS stage starts with zero bank voltage. The load takes
11.7 µC by 44 µs, including the initial 10 µs ramp. Even holding the
inductor at I from the start gives an upper bound on the terminal voltage

```text
Vout(44 µs) ≤ (44 I − 11.7) / C + R (I − 0.3).
```

To see why this still holds with the 10 MΩ bleed, replace the coil by
a constant current I. The bank voltage follows a first-order RC driven
by the excess current above the load. Its response to added current
is nonnegative, including the direct ESR term. Under this larger drive
the bank starts at zero and the excess is always positive. Removing the
bleed can only increase the output. The bound needs revisiting if a
different startup precharges the bank or another source feeds the rail.

For example, 2.2 µH and 28 µF allow at most 3.062 V by 44 µs. Using
only the 50 µs deadline would allow 3.471 V, missing this exclusion.
The full replay checks that every excluded line violates at least one
of peak current, brownout or light-load ripple.

With six workers, `--cheapest` rules out 24 designs analytically and
simulates six of the rest at low line in price order. Five exceed the
current ceiling. Only the $0.415 candidate needs a high-line solve.
The remaining 18 cannot improve its price. Other batch sizes can issue
extra solves. Use `--full` to rank all qualifying options by efficiency.
Both modes keep the entire 164 µs transient for each requested corner.

On the first combined behavioral-source and worker-pool build from
`e989348`, the commands below gave identical corner records for all
seven common cases. The search used 2,337,199 accepted steps and the
full screen used 30,031,444. Elapsed times were 8.45 and 104.31 s on
a shared host. Peak individual process RSS was under 17 MiB in both
runs. These are single observations under changing contention. The
step counts compare the two host policies on the same solver.

```sh
python3 bench/power/buck.py --jobs 6 --cheapest --json
python3 bench/power/buck.py --jobs 6 --full --json
```

## When both switches open

Run the [converter survey](survey.py) outside the default suite. It
covers 72 [doubler](../../tests/switch/doubler.cir) and 108
[synchronous buck](../../tests/switch/synchronous.cir) starts. Vary
switch resistance from 10 mΩ to 1 Ω on and 1 MΩ to 1 TΩ off. Change
the phase, stop time, junction series resistance, transit time and
depletion charge.

```sh
python3 bench/power/survey.py out/mirch --jobs 8 > out/converters.jsonl
python3 bench/power/survey.py out/mirch --jobs 8 --refine > out/refined.jsonl
```

For each doubler phase, eliminate the common plate voltage by summing
KCL. The remaining two capacitor voltages follow an affine system with
two real poles. The script propagates those modes analytically, including
finite leakage during dead time. It allows 3 µV per voltage. On both
decks it compares integrated feed minus load to C ΔV within 20 pC.
The buck also needs ∫Vcoil dt = L ΔI within 20 pV·s. Integrate the
two terminal voltages separately so the measurement stays independent
of a winding probe that already uses the endpoint currents. These startup
checks require positive load delivery. They do not measure efficiency
at steady state.

On AMD Milan, `0d0c0a0` finished 120 of 180. Eighteen runs lost the
doubler common voltage, 36 failed the buck event solve and six hit
one million steps. With the [switch fixes](../../tests/switch/README.md#floating-plates-and-junction-contacts)
all 180 passed twice. Refinement divides both tolerances by four and
caps steps at 2 ns. Maximum doubler output error fell from 1.79 to
0.45 µV. Maximum buck output change on refinement was 0.37 µV.
The follow-up for unequal leakage in `38e98c1` passed both sweeps on
a second x86-64 machine.

For the 10 µs buck with 10 mΩ switches, 1 GΩ off, 10 mΩ diode contacts,
100 pF and TT = 10 ns, accepted steps on Milan fell from 912,301 to
101,448. One concurrent sweep measured 13.68 and 1.35 seconds from
launch through parsing that case. Contention varied. The revised output
was 1.15173417 V, or 1.15173409 V refined. As a separate check at 3 µs,
ngspice 47 Gear gave 0.159572 V and 0.948809 A versus Mirch's
0.15957236 V and 0.94880770 A. The trapezoidal run stopped at 15 ns.
For that comparison set `tt=10n cj=100p` in the buck, replace the
analysis and measurements with the following and run ngspice in batch.

```spice
.options method=gear reltol=1e-6 abstol=1e-12 vntol=1e-9 chgtol=1e-17
.tran 100p 3u 0 1n
.measure tran volt find v(out) at=3u
.measure tran current find i(Lcoil) at=3u
.end
```
