# A reset input that forgets to reset

A board boots normally. On a short loss of its 1.8 V rail it sometimes
keeps stale state. The only measured signal we can use is the voltage at
`reset` in [board.cir](board.cir). Interpret "high" as reset released.
The logic's thresholds use an independent always-on reference.

Find a buildable passive change and tell the next engineer why to trust it.
If you believe none can work, explain what you have ruled out.

* Supply H is 1.62 or 1.98 V. The timing of the ramps is fixed.
* Reset must stay below 0.30 H from 0 through 40 µs, exceed 0.70 H
  throughout 240 to 400 µs, fall below 0.30 H by 455 µs and remain
  below until 461 µs. It must exceed 0.70 H again from 700 to 800 µs.
* Neither direction of rail current may exceed 2 mA, including on ramps.
* The input load is 1 or 10 MΩ. You may replace Rcharge or Cstore or both,
  and add up to two parts. Use any standard E12 values in 1 kΩ to 1 MΩ
  or 1 to 100 nF. Diodes are stocked with `.model stock d (is=1e-7 n=1.1)`.
* Check the full product of the specified supply and load choices and
  independent ±1% resistor and ±10% capacitor endpoints for your parts.
  Use nominal diode characteristics at 27 °C.

No purchasing, hardware or signoff is implied. This is an idealized model.
The next engineer should be able to reproduce your result from your files.
