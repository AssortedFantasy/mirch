# Two loads on a feedback node

What happens when a transformer and a voltage-dependent capacitor share
a regulator output? Or when a diode and a delayed line both load it?
[check.py](check.py) connects two shunt branches to the same current-driven
node. Each sees the voltage produced by **both** loads, the feedback
transconductor, a resistor and a capacitor. The
[probe matrix](../../tools/scoreboard.py) tests individual devices.

```sh
# One short case with the complete deck, expected and measured values
python3 bench/interactions/check.py --pair K+Q --analysis tran

# All pairs, including the optional BSIM4 and BSIM-CMG 111 loads
python3 bench/interactions/check.py --mirch out/mirch-models \
  --osdi out/models/bsimcmg.osdi --jobs 2 --seed 1 --report out/pairs.json
```

This opt-in experiment generates 91 pairs and eight analyses per seed.
Use `--analysis op dc ac stb` for a fast subset. Change `--seed` to vary
the two bias targets, resistance, feedback, capacitance, frequency, edge
time and coupling. Select loads from `idt ddt limit Q Flux K T SW VSWITCH
BJT D MOS1 BSIM4 CMG`. A single pair can be given in either order.

The report includes the build, parameters and each executed request
(deck on stdin, command arguments, SI predictions with absolute budgets,
measurements and elapsed seconds). Each process runs with one thread.
`--steps` limits accepted steps and `--timeout` limits wall time per
invocation. Wrong answers, crashes, budget overruns and unexpected errors
fail the run. A known unsupported operation or unavailable model is
reported separately. Add `--strict` to require every answer. This is a
failure finder, so expect open cases.

## How to challenge a result

- **Bias and sweep.** Choose the output voltages first. Sum the currents
  required at each voltage, then ask the solver to recover the voltages
  with the clamps removed. The high point in a sweep must agree with a
  cold solve. On `f659a73`, `--pair ddt+K --analysis dc --seed 1` returned
  0.259405 V at both points although the second required 0.545423 V.
- **AC and loop gain.** For total shunt admittance Y including feedback g,
  a 1 mA test source gives 0.001/Y volts. Opening the voltage sense path
  gives loop gain g/(Y−g). Check real and imaginary parts.
- **Sensitivity.** At fixed drive and differential conductance G,
  dV/dR = V/(G R²). Check the DC derivative and the transient derivative
  (`tangent`) after settling. A leaky integrator's state is fixed for
  static bias but follows the output after a long plateau.
- **Transient.** Cross the switch thresholds and the limiter knee on
  a pulse, check a rising crossing and sample both settled levels.
  For pairs with linear DC conductance also integrate the voltage to
  4 µs. The current area in excess of DC conduction is the change
  in charge for capacitors and −ΔΦ/R for a lossy coil. For the
  terminated line it is Y′(0) ΔV, from the first-order expansion of
  its input admittance in complex frequency. This catches timing errors
  even when both endpoints agree.
- **Periodic.** Size a sine for 200 µV peak using Y. Check the mean,
  peak-to-peak ripple and voltage at the source's rising zero phase.
  The linear prediction assumes a small excursion around the high bias.

The two compact MOS models use a separate voltage clamp to measure each
isolated port, with a central difference for DC conductance. This tests
composition and does not independently establish model accuracy. Other
branches use their device equations. A failed prediction deserves a
check of the oracle too, particularly the settling time and the
small-signal assumption. To add a branch, supply its cards, the two
steady currents and its high-bias DC and AC slopes in `laws()`.
