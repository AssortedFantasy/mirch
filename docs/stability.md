# Loop transmission and stability margins

Can a faster error amplifier make a regulator ring? In this [averaged
Type III example](../bench/stb/regulator.cir), increasing the transconductance from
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

For linear feedback blocks with algebraic constraints or coupled storage,
the stability check can use the sparse determinant through 64 unknowns
when a diagonal feedback bound does not apply. When coefficient products
span more exponents than the host can represent on a common scale, Mirch
rescales time and individual rows by powers of two and bounds each minor
with outward interval arithmetic. Work and rounding limits
can still leave the result `unknown`. The [buffered RC ring](../tests/stability/check.py)
checks a change from zero to two growing modes.

The default output is JSON. In a [Python study](stream.md),
use `answer = design.stb("Vloop", band=(1, 1e6, 91), wrt=["Cc.c", "Rz.r"]).ask()`.
Read `answer.loop_gain()` for ordered (Hz, complex T) pairs and
`answer.row["phase_margin_deg"]` for the scalar margin, when available.

Use `--record` with JSON output to capture the same `mirch.record.v1`
record as a [stream request](stream.md). The ordered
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
  [equilibrium stability](../bench/noise/stability.md) separately in `stability`.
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

The [singular-loop check](../tests/stb/check.py) opposes a 1 kΩ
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

See the [coupled and delayed loops](../bench/stb/README.md) for independent checks and limitations.
