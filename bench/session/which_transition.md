# Which transition changed?

A six-device circuit can make a converged comparison confidently recommend
the wrong transistor size. The data input drives a 50 fF load through a
2 kΩ resistor. A high enable connects the load to a neighbor through an NMOS.
The neighbor pulses low near 1 ns. The data input falls near 3 ns.

[Open the circuit](which_transition.cir) and try the two widths.

```sh
out/mirch --reuse --batch <<'CASES'
narrow bench/session/which_transition.cir
wide - Mpass.w=1.5u
again -
CASES
```

All probes use the same 0.9 V threshold. Both simulations use SDIRK2.

| Width | First output fall | Minimum during quiet window | Fall after 3 ns | Delay from data fall |
| --- | ---: | ---: | ---: | ---: |
| 500 nm | 3.076175 ns | 1.273 V | 3.076175 ns | 71.175 ps |
| 1.5 µm | 1.043767 ns | 0.502 V | 3.080959 ns | 75.959 ps |

Minimizing the first falling time rewards a **new false pulse**. The wider
transistor pulls the output lower during the neighbor pulse. When the data
finally falls, that same transistor fights the driver. Widening it slows the
intended transition by 4.785 ps.

## Ask a second question from Python

Run `python3 bench/session/width.py`. The [script](width.py) notices a fall
before the data transition. It asks both designs for the pulse edges in the
quiet interval. The wider transistor lets a **62 ps pulse** through. The
narrower transistor has no crossings in that interval. Its later delay is
still available. The script then returns to the original design.

The small [Python client](study.py) uses the same line protocol available to
any language. This example works from the repository root without installing
a package.

```python
from bench.session.study import study

with study("bench/session/which_transition.cir") as nominal:
    wide = nominal.edit("Mpass.w", "1.5u")
    for design in (nominal, wide, nominal):
        answer = design.ask(low="v(out) min from=.5n to=2.5n")
        print(answer.value("low", "V"))
```

The first request freezes the native deck and its includes. A new study reads
current files. An edit returns a new design. Each request sends its complete
edits and extra measurements. The result of a previous request stays in its
own `Answer`. Calling `ask` again may solve the design again. Use
`answer.status(name)` for optional events and `answer.row` for the complete
JSON response. A failed solve raises an exception. The helper runs requests serially,
and its subtraction carries no error estimate.

For a checked design, use the same expressions and units as the chosen
experiment. Here the first measurement is shared by every request.

```python
from bench.session.study import study

with study("tests/mi_experiment/filter.mi", experiment="charge",
           early="at(step.v(out), 2us)") as base:
    slower = base.edit("dut.r", "2kOhm")
    a = base.ask()
    b = slower.ask(late="at(step.v(out), 4us)")
    print(a.value("early", "V"), b.value("late", "V"))
```

Doubling both the resistance and observation time leaves the voltage unchanged.
The checked stream reuses the parsed program and rebinds its physical design
and experiment for every request.

## Check the direction without running a second simulator

In this example the gate is at 1.8 V and the threshold is 0.45 V. Write
$U = 1.35$ V, $L = 0.9$ V and $\beta = K_P W/L_{channel}$.

* At 500 nm the pull-down current cannot exceed $\beta U^2/2 = 0.50625$ mA.
  Even holding that current throughout the 90 ps pulse, the output falls
  at most $RI(1-\exp(-90\text{ ps}/RC)) = 0.601$ V. It stays above threshold.
* At 1.5 µm the flat part of the pulse lasts 70 ps. With output voltage at
  least 0.9 V, the transistor sinks at least $\beta(UL - L^2/2) = 1.35$ mA.
  The resistor supplies at most 0.45 mA. The 50 fF capacitor must discharge
  through the threshold within 50 ps.

After the pulse both outputs recover for 19.1 RC time constants before the
data ramp begins. Even the resistor alone would restore the output to within
10 nV of the supply. During the data ramp both remain above $U$, so the
transistor is off. With the data now low, both pass through $U$ at essentially
the same time. Below $U$ the neighbor supplies $\beta(U-v)^2/2$. At the same
voltage the wider transistor always leaves less net discharge current.

The elapsed time from $U$ down to $L$ equals

$$
C\int_L^U \frac{dv}{v/R - \beta(U-v)^2/2}.
$$

This gives 42.364893 ps and 47.149443 ps, a difference of 4.784550 ps.
The simulated difference is 4.784556 ps.

## What the caller has to know

The first fall measurement answers exactly the question it asks. Comparing
those timestamps as propagation delays silently changes the event being
compared. For this stimulus the fixed window starting at 3 ns selects the
intended response. Check the earlier minimum separately. If a sweep moves
the stimulus, move the window with it. If several responses remain possible,
a comparison needs an explicit choice about which event counts.

## What if the false pulse comes after launch?

In [this two-resistor example](after_launch.mi), data rises through
500 mV at 5.098 ns. Both output windows begin **after** that launch,
at 5.1 ns. A neighboring wire pulses at 5.6 ns. The receiver needs
at least 500 mV continuously from 6.1 to 7 ns.

```sh
out/mirch compare bench/session/after_launch.mi --vary leak.value 1.2kOhm 5kOhm --minimize delay 10ps
out/mirch run bench/session/after_launch.mi leak.value=1.2kOhm \
  --ask 'collapse = crossings(run.v(out), falling=500mV).first'
out/mirch run bench/session/after_launch.mi leak.value=5kOhm
```

| Neighbor path | First rise | High through capture from | Minimum during capture |
|---|---:|---:|---:|
| 1.2 kΩ | 5.65186 ns | 6.15403 ns | 423.06 mV |
| 5 kΩ | 6.06193 ns | 6.06193 ns | 595.90 mV |

The first rise favors 1.2 kΩ by 410 ps. That pulse lasts only 15 ps.
The 5 kΩ path reaches a sustained high 92 ps sooner and is the only
one to meet the requirement. Refining the first crossing cannot
recover the intended answer.

To check independently, let R be the neighbor resistance,
a = R / (R + 1 kΩ), τ = a × 100 ps and
u = a × data + (1 − a) × neighbor. On each straight segment of
u with slope s, the voltage after time h is
`u(h) − τs + (v(0) − u(0) + τs) exp(−h/τ)`.
Starting at zero and applying this at the input knots gives the
minimum values in the table at 6.1 ns. Both voltages increase
thereafter. The same expression gives the last upward crossings
shown in the middle column.

For a fixed deadline ask for the window minimum directly.
For the earliest sustained high, request the [settling time](../../tests/settled/README.md).

```sh
out/mirch run bench/session/after_launch.mi leak.value=1.2kOhm \
  --ask 'ready = settled(run.v(out), lower=500mV, from=5.1ns)' \
  --ask 'latency = elapsed(launch, ready)'
```

To check it another way, move the start d of that window
while keeping its end fixed. The minimum over [d, 7 ns] can only
increase as d advances. This permits bisection, provided each
minimum resolves the threshold. Report a bracket when uncertain.
A sampled minimum alone cannot rule out all dips between samples.
