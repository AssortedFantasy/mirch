# Can the gate resistor dissipate 80 mW?

[This driver](gate.cir) switches 10 nF between 0 and 10 V through 100 Ω
at 100 kHz. With a 1 µs time constant and 5 µs between edges, most of
the gate charge moves twice a cycle. Expect close to CV²f = 100 mW of
heating even though charge and discharge nearly cancel in the signed mean.
The model is a fixed capacitor and an ideal driver. The 80 mW limit is
illustrative. There is no device temperature or pulse rating model.

```sh
python3 tools/test.py -j2 cli/reductions
out/mirch run tests/reductions/gate.cir
out/mirch run tests/reductions/gate.cir tran.method=bdf
out/mirch run tests/reductions/gate.cir tran.rtol=1e-8 tran.atol=1e-11
```

On each straight input ramp of slope s, the exact resistor current is
Cs + (i₀ − Cs) exp(−t/RC). Starting from zero current, the [check](check.py)
propagates just twelve segments. It integrates the squared expression over
the third cycle, solves for the current zeros inside the ramps to locate
the voltage extrema, and checks the 7 V trip on the high plateau by KCL.
At the trip, (10 V − 7 V)/100 Ω gives 30 mA and hence 3 V/µs.

Base `47fcc29` plus the sampled measurements gave these results.

| Third cycle | Closed form | SDIRK2 | BDF |
| --- | ---: | ---: | ---: |
| Resistor RMS | 30.888295 mA | 30.88830 mA | 30.88832 mA |
| Gate swing | 9.859271 V | 9.859271 V | 9.859270 V |
| First 7 V rise | 21.247674 µs | 21.24767 µs | 21.24768 µs |
| Slope there | 3 V/µs | 3.000355 V/µs | 2.994884 V/µs |
| Signed resistor mean by trapezoids before KCL correction | 145.08 fA | −520.79 pA | 6.26 nA |
| Signed resistor mean by KCL | 145.08 fA | 144.99 fA | 139.20 fA |

Both methods give **95.409 mW** of resistor heating from R times the
squared RMS. The resistor and capacitor carry the same physical current.
The signed resistor average subtracts two nearly equal areas. Compensated
summation cannot remove the error of interpolating a curved waveform.
The tighter SDIRK2 settings still gave −5.02 pA by trapezoids. Using the
capacitor's charge difference instead gave 145.0755 fA. The short
[eligibility check](../../docs/measure.md#measuring-ripple-heating-and-slew)
counts every pin at the shared node. A 1 kΩ shunt in a separate 1 V
charging test changed the expected resistor and capacitor means to
716.166 µA and 432.332 µA, respectively. Both remained distinct.

KCL alone cannot make endpoint subtraction accurate. Charge a 1 F
capacitor biased at 1 V from 2 V through 1 Ω for 1 fs. The expected
current is nearly 1 A. Five representable steps above 1 V imply 1.1102 A
from capacitor ΔQ. The resistor measurement keeps the direct 1 A
average when the movement is this small. Explicit capacitor charge
still uses the rounded endpoints. Refine the time grid before relying
on a slope or a close threshold decision.

The check also changes the load on the [diode ramp](../current/README.md),
tests crossings between indexed branches and independent signals and checks
that an unresolved contact withholds its dependent sample. The RMS of a
linear ramp from −2 V to 2 V is 2/√3 V even if the integrator accepts it
in one step. Squaring only the two endpoint voltages gives 2 V RMS.
