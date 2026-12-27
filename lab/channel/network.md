# Does matching a stub make the bus usable?

A 1 V driver feeds a 50 Ω trunk and three stubs. Each line has the
same impedance. The trunk takes 500 ps and drives a matched receiver.
The 250 ps stubs terminate in 450, 350 and 250 Ω. A low must stay at or
below 120 mV and a high at or above 310 mV. Match the third stub to
50 Ω. Did we help?

```sh
make -s -j2 out/mirch
lab=lab/channel
python3 "$lab/eye.py" "$lab/stubs.json" --network "$lab/stubs.cir" --mask .12 .31 --summary
python3 "$lab/eye.py" "$lab/stubs.json" --network "$lab/stubs.cir" --mask .12 .31 --summary --set Rc.r=50
python3 "$lab/eye.py" "$lab/stubs.json" --network "$lab/stubs.cir" --deck low | out/mirch run -
```

The [fixture](stubs.cir) has a 50 Ω source. The [schedule](stubs.json)
uses 1 ns bits and 100 ps ramps. Every launch may shift up to 50 ps
in either direction. Ask for the worst levels over **all finite bit
strings** at any sample between 630 ps and 1.40 ns after the target
bit's nominal launch. See the [receiver eye](eye.md) for the shared
clock rules, `--prior`, exact JSON output and voltage gaps.

| Termination of stub C | Largest low | Smallest high | Opening | Sample times meeting both levels |
|---|---:|---:|---:|---|
| 250 Ω | 247.504 mV | 159.999 mV | −87.505 mV | 1.112084 to 1.40 ns is safe |
| 50 Ω | 148.650 mV | 158.667 mV | +10.018 mV | None |

Each level shown is within 1 µV of the all-history extreme. Matching
opens the eye for a hypothetical receiver with a different threshold.
It also pulls the eventual high **below the required 310 mV**. At DC
all lines are wires. The high level is the four parallel loads divided
by their sum with 50 Ω, or 315/773 V originally and 63/205 V after
matching. Thus long high runs alone prevent a guarantee at any phase
on the edited bus. Keeping the original termination and sampling later
works in this ideal model.

## Supply another circuit

Use `--network` to read a Mirch `.op` fixture through `inspect --json`.
Choose the executable with `--mirch`. Repeated `--set NAME=VALUE` edits
go through normal Mirch binding. The script uses the resolved circuit
and makes a fresh binary data experiment. The operating point is a
wiring fixture, with no prebias, measurements or stored energy.

- Use positive resistors, four-terminal lossless T lines, E and G sources,
  and **zero DC voltage sources** as bit inputs. Give each V source exactly
  one lane with the name reported by `inspect`. All start at 0 V. A lane
  specifies a clock, ramp and optional skew. Several may share a clock.
- In the JSON give `probe` as a pair of node names, positive then
  negative, and `ui_s` as a bit period in seconds. Other times remain
  fractions of this period. The probe may be differential, including
  when a return conductor moves. Omit the modal path lists.
- The solver uses the exact rational values of Mirch's binary64 device
  parameters and the nearest binary64 `ui_s`. It keeps input timing
  fractions exact in UI. Changing a delay by even one binary64 unit can
  split coincident paths. The witness writer flattens and renames the
  circuit, replaces the placeholder voltages with PWL drives and rounds
  the resulting times to binary64. Run it through Mirch as a separate
  numerical check.

## How can we bound unexpanded reflections?

At one end of a line with impedance Z the incident voltage wave r gives
a Norton drive 2r/Z in parallel with Z. The departing wave is v − r.
[Eliminate](network.py) the static network with exact arithmetic, keeping
a column per incoming wave and voltage source. This gives one observation
row and an equation for each incoming wave. With u the source vector
and dᵢ the flight time,

```text
rᵢ(t) = Aᵢ r(t−dᵢ) + Bᵢ u(t−dᵢ)
```

Center every input on 1/2 V with radius 1/2 V. Solve the constant
equations for the incident wave centers c. A box of radii h is invariant
if it includes rest (`h ≥ |c|`) and
`h ≥ |A| h + |B| (1/2)` componentwise. Try the equality. The absolute
values can lose essential cancellations. For the original three stubs
the one-flight test fails. Substitute the wave equations into themselves,
combine terms referring to the same quantity at the **same delay**, then
take absolute values. Three flights suffice here. This gives a recurrence
over strictly earlier times, so a verified box containing zero applies
to every drive starting from rest.

Work backwards from the probe. Expand the earliest outstanding delay,
merging equal arrivals before continuing. A path ending at a source
gives a delayed contribution to its ramp response. For the remaining
terms sum their centers and absolute coefficients times radii. Stop
when this interval is narrow enough or the history budget runs out.
The JSON reports the number of retained arrivals per source, the box
depth and the omitted voltage interval. The [timing calculation](eye.md)
uses this interval and replays both concrete witnesses with all their
arrivals from rest.

The prototype limits the static solve to 96 unknowns and 32 lines.
Trying up to eight flights and 8,192 terms per bound row can still fail
on a stable network. A failure to prove closure says nothing about
physical instability. A fixed `--prior N` study needs no box but only
covers the stated length. The expansion stops with an error after
65,536 wave terms. Exact fractions, many distinct delays and correlated
clock groups can be expensive.

## A 1 ps edit

Use `--tolerance 1e-5` on the original network, then shorten one stub
by adding `--set Ta.td=249p`. At that 10 µV level gap the number of
retained arrivals grows from 34 to 902, and the sample phases from
6 to 154. The opening shifts from about −87.51 to −87.62 mV. A clock
with one lane can discard all but the highest and lowest interior ramp
response in each jitter interval. The input transition multiplies that
value by −1, 0 or +1. With multiple lanes sharing a clock, such pruning
could discard the worst *combination*.

```sh
python3 tools/test.py lab/channel cli/line
python3 lab/channel/check_network.py out/mirch --sweep
python3 bench/line/eye.py --stubs --show
python3 bench/line/eye.py --stubs --refs out/references/bin --step 5 --minbreak 25 --show
```

The [local checks](check_network.py) derive an open stub's first four
echoes, cancel a moving return in a differential circuit, compare actual
replays and reject an all-history claim on an unstable active loop.
The optional sweep adds 30 networks of two lines linked by resistors
at both ends, with fresh impedances, delays, clock grouping and probes.
It checks a finite history against the all-length bounds and replays
both witnesses. The largest voltage discrepancy in the initial 60
replays was below 2.4 fV on the public launch source.

The [external check](../../bench/line/eye.py) uses the six witnesses
from the original, matched and shortened networks at 10 µV level gaps.
With the [reference tools](../../docs/references.md) the last command
uses a 5 ps maximum step and 25 fs minimum breakpoint spacing for
ngspice. The worst absolute differences were 5 fV for Mirch, 53 µV
for ngspice 47 and 2.11 µV for Xyce 7.10.0, rounded up. All met the
respective 100 pV and 1 mV witness replay budgets.

Finer steps did not guarantee a result. With 0.5 ps maximum steps
and the same breakpoint spacing, one Xyce replay on the shortened
line exceeded the 30 s limit. An initial 0.5 ps trial with default
ngspice breakpoint spacing timed out on all six ngspice decks. That
trial used an explicit ground in the external probe, since simplified
to the single node spelling for ngspice. No timeout counts as a pass.
