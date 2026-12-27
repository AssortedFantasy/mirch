# Can one calculation cover every bit history?

[Bound and witness experiment](../../lab/channel/README.md) extends this case to off-grid reflections.
The [receiver eye](../../lab/channel/eye.md) adds several reflected modes,
launch jitter shared across lanes and a continuous sampling aperture.

Ask for the highest possible sampled voltage on a receiver for **any finite
input sequence, of any length**. Return an upper bound and a sequence that
comes within 1 mV. How much of the simulation can disappear when the requested
answer is a property of the circuit?

## An exact case

Start a lossless 50 Ω line at rest. Drive it through 50/3 Ω into 150 Ω.
Apply ideal 0 V or 1 V bits, each lasting one round trip. Sample at the
center of each received bit. Treat voltages below as numbers in volts.
The [source voltage divider and reflection coefficients](https://courses.ece.vt.edu/ece3105/chp2_lssn5.html)
give a launch factor of 3/4 and reflections of −1/2 at the source and
+1/2 at the load.

For input bit `b` and previous received sample `v`, the next sample is
`9b/8 − v/4`. Starting from zero, every sample stays in [−0.3, 1.2].
The largest possible next sample uses a one after the lowest possible
previous sample. Repeating `01` approaches 1.2 V because each pair maps
`v` to `9/8 + v/16`. The six bits `010101` reach 1.19970703125 V.

## Break the shortcut

Shunt the load with a clamp drawing `max(0, v − 0.9)/25` amperes. Let `r`
be the previous wave reflected at the load, initially zero. The new incident
wave is `a = 0.75b − r/2`. Current balance gives

`(2a − v)/50 = v/150 + max(0, v − 0.9)/25`.

The new reflected wave is `v − a`. If `r` lies in [−0.075, 0.3], then

- a zero keeps the clamp off and maps `r` to `−r/4`,
- a one reaches or exceeds the clamp threshold and maps `r` to `0.24 + r/5`.

Both maps preserve that interval. A long run of ones approaches 0.3 V
reflected. A zero then approaches −0.075 V. The next one approaches the
upper limit of **1.0125 V** at the receiver, from `v = 0.6a + 0.54`.
Already `1101` reaches 1.0116 V and beats `0101` at 1.008 V.

## Push past the example

Check all 16 four-bit patterns and replay the witnesses in a transient
simulator. Finite rise times or a different sampling phase can change
the problem. Add receiver capacitance or an off-grid reflection and try
to enclose the reachable states tightly enough to recover a useful bound.
Report unresolved gaps. Time the entire process including proof checks and
witness recovery. Compare methods answering the same question. A long
random trace can expose a bad bound but cannot certify a good one.
