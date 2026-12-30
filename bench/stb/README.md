# Loop transmission and stability margins

Can a faster error amplifier make a regulator ring? In this [averaged
Type III example](regulator.cir), increasing the transconductance from
0.8 mS to 3 mS changes the phase margin from about +8° to −9°. A slope
with respect to the lead capacitor helps design a different compensation.

```sh
make -sj2
out/mirch stb bench/stb/regulator.cir --probe Vloop --band 1 1Meg 91 --wrt Cc.c --wrt Rz.r --text
out/mirch --record stb bench/stb/regulator.cir gm=3m --probe Vloop --band 1 1Meg 91
out/mirch --stream --reuse --record <<'CASES'
nominal bench/stb/regulator.cir --stb --probe Vloop --band 1 1Meg 91
faster - gm=3m --stb --probe Vloop --band 1 1Meg 91
CASES
```

The default output is JSON. In a [Python study](../../docs/stream.md),
use `answer = design.stb("Vloop", band=(1, 1e6, 91), wrt=["Cc.c", "Rz.r"]).ask()`.
Read `answer.loop_gain()` for ordered (Hz, complex T) pairs and
`answer.row["phase_margin_deg"]` for the scalar margin, when available.

Use `--record` with JSON output to capture the same `mirch.record.v1`
record as a [stream request](../../docs/stream.md). The ordered
`record.request.analysis` starts with `--stb` and retains probe, band,
mode and derivative options. Deck edits, experiment and seed are separate
request fields. The record identifies the build and bound input files.
For trusted OSDI modules it also includes paths and SHA-256 fingerprints,
including the installed CMG module when loaded on demand. A failed solve
retains its record after binding and model preparation.

Choose `--record-inputs` for just the input file fingerprints in
`mirch.inputs.v1`. Use one recording option per invocation and omit `--text`.

## Where to put the probe

Split a wire traversed by the feedback of interest. Connect the ends with an
independent, constant 0 V source, for example `Vloop out fb 0`. Its terminals
must be distinct non-ground nodes. If another element senses branch current,
keep its sensor in series and add a separate probe. Use an AC deck. The
original closed-loop bias stays in place. Independent AC signals are zeroed
in the analysis copy. STB reports the return ratio in place of ordinary AC
measurements. `--band LOW HIGH COUNT` requests a logarithmic grid including
both ends, with a **total** sample count. Use Hz quantities for checked input.
Omit `--band` to read the scalar frequency or grid directly from the deck.
A deck with its own grid rejects a second band.

* A single probe works in either orientation.
* For paired paths use `--diff-probe Vp,Vn`, with the two sources pointing
  the same way, for example both from outputs to sense inputs. Use four
  distinct terminals. Differential mode drives (+1,−1). Add
  `--common-mode` to drive (+1,+1). The other mode stays closed. For
  asymmetric loops each result is a projection with the other mode
  terminated, and cannot replace a multivariable stability analysis.
* Choose a cut that includes the return paths relevant to your decision.
  Hidden unstable modes can coexist with positive margins. Inspect
  [equilibrium stability](../noise/stability.md) separately in `stability`.
  A sampled Bode plot cannot certify that the system is stable.

## Conventions and missing measurements

Mirch uses the **return ratio** convention of
[Tian et al., equation 20](https://kenkundert.com/docs/cd2001-01.pdf).
Positive real T at DC means negative feedback. The critical point is −1.
For currents into the two terminals of the opened network,

```text
T = (Y12 + Y21) / (Y11 + Y22).
```

Both directions and the loading of both terminals matter. At each frequency
two right-hand sides share one closed-loop AC factorization. A unit series
voltage gives terminal voltages a, b and probe current i from a to b. A
unit shunt current injected at the first terminal gives common voltage u
and probe current j. For paired probes project each response onto the
drive vector and divide by two. Eliminating the terminal currents gives

```text
T = [a(1−j) − b j + 2 i u] / [a j − b(1−j) − 2 i u].
```

The [singular-loop check](../../tests/stb/check.py) opposes a 1 kΩ
resistor with a −1 mS feedback path. A wider solve can distinguish
the reciprocal of 1,000 from the stored binary approximation of 0.001.
If the reported ratio rounds to exactly −1, Mirch refuses to classify
the loop because the return difference `1 + T` has vanished. The
check also exercises finite ratios on both sides of that point.

The DC polarity check uses the bias Jacobian with storage omitted.
`dc_status` records an unavailable auxiliary test, including a singular DC
matrix or a distributed line or cascade. A failed operating point or failed
AC sample aborts the report. The full complex trace is in `points`. Phase is
the principal angle in degrees. Near total numerator cancellation, a
roundoff remnant can have arbitrary phase. The raw estimate remains
available. Phase and dB are null with point status `unresolved_phase`,
and the gain margin is withheld (`phase_status` is `unresolved`).

* `unity_crossings` lists roots of |T| = 1 and the signed principal angle
  arg(−T) in degrees. At −135° the phase margin is +45°.
* `phase_crossings` lists intersections with the negative real axis and
  gain margin −20 log10 |T| in dB. A crossing of the positive axis is
  excluded. Directions describe increasing or decreasing phase or gain.
* The summary fields `unity_hz`, `phase_margin_deg`, `phase_crossover_hz`
  and `gain_margin_db` require a unique crossing of the corresponding
  kind. Otherwise read `unity_status` or `phase_status`. For example,
  `none_in_band` leaves the margin null. An exact sampled touch, plateau
  or band endpoint is labelled separately. The search re-solves inside
  sampled brackets. Narrow resonances, tangencies and multiple crossings
  between samples can be missed. Widen the band and refine the grid.
* Repeat `--wrt` for individual physical fields such as `Cc.c`, `Rz.r`,
  `Lpass.l`, `K1.k`, `T1.z0`, `T1.td`, `M1.w` or `M1.l`. The
  `phase_margin_gradient` entries are degrees per SI unit, holding other
  fields fixed. For example, a lossless line gives derivatives in degrees
  per ohm for `z0` and degrees per second for `td`. A unique falling
  crossover is required. For L = log T, the derivative in radians is
  Im Lp − Im Lf · Re Lp / Re Lf. The second term follows the moving unity
  crossing. Four real AC adjoint right-hand sides plus bias adjoints cover
  all requested fields. Compact models use local numerical stamp partials.
  The AC sensitivity device restrictions apply. An unsupported derivative
  or unresolved slope is an error. A missing unique falling crossing leaves
  the gradient null.

## Coupling and delay

The [coupling and delay checks](../../tests/stb/check.py) cover two cases
where `--wrt` returned `E_OPTION` at `e0ede08`. Both full sweeps now yield
a null gradient. The transformer crosses unity twice, at 39.803 Hz and
1.768 MHz. The matched 50 Ω line has constant return magnitude 50.

* Starting the transformer sweep at 100 Hz isolates the falling crossing.
  With k = 0.8 the slope is −1.97029° per unit of k. Reversing the
  secondary and negating k preserves the margin and flips the slope.
* Adding 2 nF across the line load gives T = 50 exp(−s td)/(1 + s 25 Ω C).
  Unity occurs at 159.123 MHz, independent of delay. The predicted slope
  −360 times the unity frequency agrees with the measured −57.2843°/ns.
  Changing the line impedance to 75 Ω makes the crossing move with delay.

The checks also compare the slopes to centered relative edits of 1e−5
with fresh crossover solves.

## A zero common-mode return

In the [cross-coupled check](../../tests/stb/check.py) two equal and
opposite transconductances sense the differential feedback voltage.
Their inputs draw no current. With output impedances Zp and Zn the
differential return is gm (Zp + Zn). The common-mode return is exactly
zero even with mismatched loads. A zero has no phase or gain margin.

At `f659a73` the common drive failed balance at isolated frequencies
and the differential margin adjoint failed its backward-error check.
In each case only the sensing terminals need to move. A roundoff
remnant at an undriven output can have relative error one. After
factorization succeeds but balance fails, Mirch tries putting the
voltage drops entirely on one side of the sources. The candidate must
satisfy every original stamp row exactly, including the transpose for
an adjoint. A pair of 10⁻¹⁸ S common-mode paths tests that a small
nonzero return survives. Singular loops still fail.

With gm = 1 mS and identical 1 kΩ ∥ 1 µF loads, unity occurs at
275.66445 Hz and the phase margin is 120°. Varying one resistor gives
−0.01653987°/Ω. The first derivative with respect to one capacitor
vanishes by symmetry. The check also compares both derivatives to
central differences after changing the second load to 1.05 kΩ ∥ 0.95 µF.

## Reproduce the evidence

From base `47fcc29` with STB changes, the offline check compares all complex
samples with the cascade of buffered divider, error amplifier and LC plant
transfer functions. It also tests a bilateral network with reverse
transconductance and feedthrough capacitance, reversal of the probe, and
a coupled pair whose DC differential and common returns are 6 and 10.
[CLI tests](../../tests/stb/check.py) include two crossings, positive
feedback, a singular loop, malformed probes and session recovery.

```sh
python3 tools/test.py cli/stb
python3 bench/stb/check.py --json
# Optional pinned model cache, model-enabled build and ngspice 47
python3 bench/stb/check.py --json --sky130 out/process/cache/sky130 \
  --macromodels ../mirch-references/ngspice/examples/optran/models \
  --ngspice ../mirch-references/bin/ngspice-47
```

The optional check reuses the closed [SKY130 Miller OTA](../pdk/ota.py)
at TT and the pinned [TI models](../macromodel/README.md) as followers
with ±5 V supplies, 1 kΩ and 100 pF. It runs two independent mixed
voltage and current perturbations in ngspice, injecting current into the
opposite terminal, then forms Y = I V⁻¹ in Python. The table compares 61
complex samples per reference sweep from 1 kHz to 1 GHz. The regulator
uses the analytic reference from 1 Hz to 1 MHz.

| Loop | Unity Hz | PM ° | GM dB | Maximum relative complex error |
|---|---:|---:|---:|---:|
| Regulator, 0.8 mS | 20,950.58 | 7.975 | 3.247 | 6.3e−16 across four biases |
| SKY130 OTA | 27,371,911 | 54.177 | 25.214 | 9.2e−7 |
| TL072 | 2,698,509 | 54.773 | 15.872 | 3.92e−9 |
| OPA1611 | 32,009,456 | 48.305 | no crossing in band | 3.70e−7 |

For the OTA, centered relative edits of 1e−4 and fresh crossover solves
agreed with the four Cc, Rz, M1 width and length derivatives within 2.3e−8
relative error. The independently sampled references test the implementation
on the same model assumptions. They do not establish hardware margins.
