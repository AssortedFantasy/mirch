# Circuits that break plausible answers

Run `python3 tests/check.py out/mirch` from the repository root. Add a group
name such as `alias`, `modes` or `walk` for one trial. Each group checks the
command-line result, status and units against independent formulas. The
limits in the [checker](../check.py) apply to those fixtures only.

## A threshold at the asymptote

```sh
out/mirch tests/cases/asymptote.cir
out/mirch --generic tests/cases/asymptote.cir
```

The RC step approaches 1 V from below and its source current approaches
zero from below. The analytic method returns two missing events with a
nonzero exit, even though the rounded final sample equals 1 V.

The numerical transient measures the accepted trace. With revision
`d524105`, the default tolerances in this deck and `--generic`, SDIRK2
overshot by about 153 pV on a long step. Both apparent crossings occurred
at 22.97 µs. A six-run comparison even preferred a 1 nF capacitor to a
2 nF one. The [sampled meter](../meter/README.md) now reports
`uncertain_crossing` for both. The [regression](../meter/check.py)
covers comparison, derivatives and a permanently cut-off MOS observer. A local error estimate cannot certify a
crossing near tangency or an asymptote. Compare with a tighter run and
check the voltage margin on both sides of the event.

## A pulse missed by all stages

```sh
out/mirch tests/cases/alias.cir
out/mirch tests/cases/alias-pmos.cir
out/mirch tests/cases/alias-small.cir Vbase.dc=0
out/mirch tests/cases/alias-small.cir
```

Set x = time / 1 ns. The NMOS gate rises as x and the drain falls as
1 − x. Current vanishes at x = 0, x = 1 and the internal stage x ≈ 0.293.
One large step can therefore pass a local error check while hiding the
entire pulse. The exact peak magnitude is 10 mA / 24 at x = 5/6. Total
charge magnitude is 10 mA × 1 ns / 96. The checker also requires two
threshold crossings and reverses the physical pins for the PMOS.

A 50 mV excursion cap fixed this case but missed the 20 mV swings in
[alias-small.cir](alias-small.cir). Comparing endpoint tangents to the
change in static current caught this smaller pulse. Scaling that test by
the absolute node voltages lost it again at 400 V common mode, with all
terminal differences unchanged. The test requires both bias settings to
give a 16.667 µA peak and the same crossing times as the original.

In [alias-body.cir](alias-body.cir), even the endpoint slopes vanish.
The transistor turns on around the clipping point of the Level 1 model's
forward-body extrapolation. The overdrive rises and falls linearly around
0.6 ns, giving a 5.564 µA peak. This probes the implemented model law.
The fixture makes no process claim about forward-biased junctions.

## A long horizon and a load edit

In [polynomial.cir](polynomial.cir), i(V1) in mA equals
(z − ¼)(z − ½)(z − ¾) with z = exp(−t / 3 µs). All three zeros occur in
the first 5 µs of a 3,000 s transient. The modes check also projects the
response of an 11-section uniform ladder onto its discrete sine modes.

The walk check uses a separate reference for a 65-section ladder. With
A the voltage dynamics in inverse microseconds and the constant 1 V input
included as an absorbing state, P = I + A/2 is a transition matrix. At
300 µs, exp(300A) equals the Poisson-weighted sum of P to each integer
power with mean 600. Raising only the final load from 1 to 8 nF lowers
the endpoint from 15.065 to 8.204 mV and changes the near end by under
60 nV. A near-end test alone could silently accept a stale circuit.
