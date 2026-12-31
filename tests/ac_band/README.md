# Measure a frequency response

This low-pass has a 2 V small-signal drive. Its output reaches 1 V at
`sqrt(3)/(2πRC)` or about 275.66 kHz. The phase there is −60°.

```spice
Vin in 0 ac 2
R1 in out 1k
C1 out 0 1n
.ac dec 200 1k 10Meg
.meas ac peak max vdb(out)
.meas ac unity when vdb(out)=0 fall=1
.meas ac lag find vp(out) when vdb(out)=0 fall=1
.meas ac amps find im(R1) at=100k
```

Use `vm`, `vr`, `vi`, `vdb`, `vp` or `vup` for magnitude, real part,
imaginary part, dB, phase or unwrapped phase. Use `vdb(a,b)` to measure
the difference before projection. Current versions start with `i`.
The native forms `v(out) mag`, `real`, `imag`, `db`, `phase` and
`unwrapped` work too. Phase is in **degrees**. Decibels measure
20 log₁₀ of magnitude relative to one base unit (1 V or 1 A). To measure
voltage gain directly, use a 1 V AC drive. Zero magnitude gives
`undefined_db` or `undefined_phase`.

Add a reduction to a native deck with an explicit frequency grid or
use `--ask 'peak max vdb(out)'` on that deck.

- MIN, MAX, PP and AVG use line segments between projected samples
  in Hz, even on logarithmic grids. AVG weights by frequency width.
  Optional `from=` and `to=` clip the curve. MIN and MAX report the
  earliest frequency in a tie. FIND AT samples the same curve.
- WHEN returns Hz. Choose `rise=N`, `fall=N` or `cross=N`. Default is
  the first crossing in either direction. N may be `last`. An exact hit
  inside the window counts on arrival only if the next segment continues
  through the level. Touching a peak or notch does not count. A hit at
  the window end counts, one at the start does not. A flat segment
  on the threshold within projection roundoff gives `ambiguous_crossing`.
  A missing event gives
  `no_crossing_in_window`. FIND WHEN reports the crossing as `name.when`.
- For a bandpass use e.g.
  `.meas ac bw trig vdb(out) val=-3 rise=1 targ vdb(out) val=-3 fall=1`.
  The result is target frequency minus trigger frequency in Hz.
  Each count starts at its own window start. Check `bw.trig` for the
  trigger and `bw.at_hz` for the target.
- Wrapped phase interpolates along the shorter arc. A reduction across
  the cut at ±180° reports `phase_wrap`. Use `vup` for continuity from
  the first sample. Half turns within roundoff and lost continuity after
  a zero can give `ambiguous_phase`. Sample densely enough that phase
  changes by **less than 180°** between points.

Read these values in top-level JSON `results`. A failed solve returns
only the solved prefix of the grid. A successful solve can still have
incomplete measurements. A logarithmic stop is a ceiling. A request
between the last point and that ceiling gives `outside_sampled_band`.
Look for `at_hz`, the sampled interval `bracket_hz` and the number of
matching `crossings`. A bracket describes interpolation, never a bound
on physical error. Refine the grid to check for narrow peaks and multiple
crossings. In Python use `answer.value("unity", "Hz")` for a reduction
and `answer.sweep("Hz")` for per-point probes like `.meas ac gain vdb(out)`.

Run `python3 tests/ac_band/check.py out/mirch` to check the filter, a
series RLC bandpass, a matched delay line and a singular tank.
