# A 10 µV bias step reverses the predicted effect

Clamp a BSIM4 NMOS at 1 V gate bias and 1 µV drain bias. Give the
drain supply a unit AC drive at 1 GHz. How does its complex AC current
change with the **DC** drain voltage? The [replay](bias_stencil.py)
uses ordinary forward solves. It needs a [BSIM4 build](../../models/bsim4/README.md).

```sh
python3 bench/gradients/bias_stencil.py out/mirch-models
python3 bench/gradients/bias_stencil.py out/mirch-models --ngspice ngspice
```

| Difference | Real slope (mA/V) | Imaginary slope (µA/V) |
|---|---:|---:|
| Centered ±10 µV | 1.9890 | −205104 |
| Centered ±100 nV | 3.4423 | 13.9308 |
| Forward, second order, 5 µV | 3.4423 | 13.9308 |

The 10 µV estimate understates the real slope by 42% and gets the
imaginary sign wrong. The forward check uses samples at 1, 6 and
11 µV. Halving the small centered step confirms both components.
An optional ngspice 47 replay uses a 2 µV forward step. It shares the
compact equations with Mirch.

## Where the extra current comes from

At [source/drain reversal](../../models/bsim4/README.md#at-a-sourcedrain-reversal)
a continuous charge can have two different slopes. With all terminals
clamped, the imaginary source current is −ω times the drain capacitance
for a 1 V excitation. Its measured jump from left to right at zero
is −4.102331 µA. That alone contributes −0.205117 A/V to a centered
difference with half-width 10 µV.

Write the two linear expansions as `I±(v) = b± + m± v + O(v²)`.
For a positive bias `a` and half-width `h > a`, the centered slope is

```
(b+ − b−)/(2h) + m+ (h+a)/(2h) + m− (h−a)/(2h) + O(h)
```

The real intercepts agree but the real slopes differ. At 10 µV the
wide difference gives 45% weight to the wrong branch. The script
estimates both expansions near zero and checks this prediction for
three wide steps. This is a local numerical check of the model. A
solver estimating bias derivatives should test that its perturbations
stay on the same branch and report an unresolved derivative if needed.
