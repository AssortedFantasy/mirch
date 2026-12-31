# Stability experiments

Start with the [probe and return-ratio conventions](../../docs/stability.md).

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
