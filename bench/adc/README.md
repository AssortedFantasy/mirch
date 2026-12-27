# May firmware reorder ADC scans?

A multiplexed converter alternates between a low-impedance channel and a
weak sensor. Firmware balances high and low preceding channels within
each frame. Can it also choose their order independently each frame?

**All 32,247,603,683,100 balanced orders of 48 slots pass when repeated
from startup. Switching between two of them fails on sensor sample 120.**
Take 24 lows then 24 highs twice. Reverse that order in the third frame.
The last high of the third frame leaves **248.058 µV** of error, over
half a 12-bit step on a 2 V span (244.141 µV). A 1 µF capacitor at the
sensor pin retains some charge between samples. The reversal puts 48
highs back to back.

## Replay

Run from the repository root with Python 3.10+ and the ordinary build.

```sh
make -s -j3 out/mirch
python3 bench/adc/order.py
```

On `477536e`, these are the worst absolute acquisition errors in µV.
The last column is the supremum over arbitrarily many balanced frames.

| Switch | Slots | First frame | Repeated order at steady state | Free reordering |
|---|---:|---:|---:|---:|
| 1 kΩ | 48 | 237.230 | 120.053 | 354.406 |
| 1 kΩ | 32 | 158.792 | 80.038 | 237.545 |
| 2 kΩ | 32 | 204.172 | 125.425 | 282.918 |

Balancing every 32 slots fixes the nominal case at the same sample rate.
Double the switch resistance and more of the previous channel survives
tracking. Now 22 low-first frames followed by one high-first frame reach
244.243 µV on sensor sample 720.

## Two electrical solves cover every order

[The circuit](track.cir) measures voltages relative to a constant sensor.
A 10 kΩ source feeds the 1 µF pin capacitor. Each 10 µs slot starts with
the 10 pF ADC sampling capacitor at the preceding channel's voltage
`u = ±1 V`. It tracks the sensor through the switch for 200 ns. During
the other 9.8 µs the pin recovers through the source alone. Its error
`x` is initially zero. One slot obeys

```text
next x  = a x + b u
reading = c x + d u
```

[The script](order.py) solves with initial voltages (1, 0) and (0, 1),
multiplying the final pin voltage by exp(−9.8 µs / 10 ms) for recovery.
It checks both Mirch's automatic and generic solvers against the two
decay rates from the capacitor current equations. For eight slots it
checks the bound against all 4,900 pairs of orders. It then solves
each acquisition of both failing histories separately, comparing the
last readings to the predicted peaks within 0.1 nV.

## Why sorting suffices

The weights of the current and earlier signs are `d, cb, cba, cba², …`.
The script checks they decrease and stay positive. Negating all signs
reverses the error, so maximize the positive reading. For a frame with
`m` signs of each kind, put the highs nearest the observation. Swapping
a nearer low with a farther high can only help.

- **Cold start.** Place all `m` highs first and read at slot `m`. Earlier
  slots have fewer highs. Later ones must include lows.
- **Repeated order.** At steady state, rotate the frame to end at the
  observation. Put the highs last. Each older copy has the same ordering
  and smaller weights. At any fixed slot, the reading after `n` whole
  frames interpolates between its cold and periodic values with weight
  `a^(2mn)` on the cold value. Bounding these two endpoints covers startup.
- **Changing order.** End every preceding frame with highs and start
  the current frame with highs. The starting pin error approaches
  `B = b(1−a^m) / ((1−a)(1+a^m))` by a geometric sum. It stays below
  the all-high equilibrium `b/(1−a)`, so the reading rises through slot
  `m`. After that the best prefix adds older lows and attenuates this
  starting error. The peak exceeds the cold maximum by `c a^(m−1) B`
  in the limit. The periodic maximum falls short by the same amount.

This synthetic model assumes each preceding channel fully presets the
sampling capacitor. A converter that discharges it before every acquisition
would remove this history. Switch charge injection, source drift, noise
and component tolerances are outside the calculation.

## Does the closest miss survive continuous switching?

The optional [ngspice deck](continuous.sp) keeps both capacitors in the
circuit through all 720 acquisitions of the 2 kΩ case. It precharges
through 1 kΩ and ramps switch conductance over 1 ps during acquisition.
A single reference run could have reversed the decision.

```sh
for tol in 1e-7 1e-9 1e-10
do
  sed "s/reltol=1e-7/reltol=$tol/" bench/adc/continuous.sp | ngspice -b
done
```

With ngspice 42 and Gear, `last` moved from **244.1097 µV** (pass) to
**244.2357** and **244.2405 µV** (both fail). The ideal-switch prediction
was 244.2430 µV. These settings test numerical resolution on this deck.
A change of just 0.1 µV can consume nearly the entire margin.
