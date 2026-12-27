# Can perfect terminal data tell which bit flips?

**Sometimes every possible voltage and current experiment at the accessible
pins leaves the answer undecided.** These two passive circuits also survive
one additional load test. Two different known loads recover the hidden DC
voltage even if the internal resistor graph is unknown.

Run from the repository root after `make`. The first command deliberately
exits 1 because the requested crossing never occurs.

For the external comparisons, follow the [reference setup](../../docs/references.md).

```sh
out/mirch lab/observability/low.cir
out/mirch lab/observability/high.cir
python3 lab/observability/check.py out/mirch
python3 lab/observability/check.py out/mirch --ngspice out/references/bin/ngspice-47
```

## A pair no input waveform can distinguish

In [low.cir](low.cir) and [high.cir](high.cir), the port p drives w
through 780 Ω. Node w has 1 nF to ground, initially uncharged. A divider
from w to ground feeds x, a high-impedance threshold detector.

| World | w–x | x–ground | w–ground resistor | Final x with p at 1 V |
|---|---:|---:|---:|---:|
| Low | 1,560 Ω | 520 Ω | 6,240 Ω | 1/6 V |
| High | 8,840 Ω | 26,520 Ω | 1,632 Ω | 1/2 V |

The resistive load at w in **both** circuits is exactly 1,560 Ω by
series-parallel reduction. The capacitor sees the same initial state and
input, so w and the current at p match for all time, for every drive.
Connecting a 390 Ω test shunt from x to ground still leaves the same
equivalent load at w in both circuits, now 4,160/3 Ω. This holds even
if the test switch opens and closes repeatedly since x stores no charge.

Even selecting a finite positive test resistance R **after** seeing the
whole unloaded terminal map cannot guarantee success. Fix the load
admittance y at w to 1/1560 S and choose the two desired divider ratios
a = 1/4 and 3/4. For each ratio, realize a network with resistors Z/a
from w to x and Z/(1−a) from x to ground, and a direct shunt conductance
y−a(1−a)/Z from w to ground. This leaves the same y. Loading x adds
a²/(R+Z) at w. Choose a common positive increment d and take
Z = a²/d − R in each world. Small enough d makes both Z and both direct
shunts positive. Both networks now fit the first test chosen from the
unloaded data, yet their initial unloaded decisions differ.

With a 1 V step, w approaches 2/3 V with a 520 ns time constant.
At 1 µs both decks report the same −552.271 µA entering the positive
supply terminal. The high detector passes 1/3 V at 520 ln(3) ns, about
571.278 ns. The low one never does. An arbitrarily accurate
[simulator](../../README.md) cannot identify the physical member of this
pair using the indistinguishable data.

## Design a measurement that resolves the DC decision

Assume a passive linear resistor network at DC, with all observed ports
held at the same positive V relative to ground. Capacitors are open.
Each hidden node has a resistive path to a port or ground. No other
excitations are present. Suppose a test point lets us connect a known
shunt between x and ground, with the unloaded voltage at x itself unknown.
The measured current is the **sum delivered** by the voltage sources.
Each test starts with the same network except for the stated shunt.

Let h be the ratio of unloaded x to V. Let Z be the resistance seen
from x with all ideal sources set to zero. For a test shunt R, its current
is Vh/(R+Z). Drawing one amp at x increases total delivered current by h
amperes by reciprocity. To see this, partition the symmetric conductance
matrix into ports B and hidden nodes H. For a unit port excitation the
hidden transfer vector is u = −G_HH⁻¹ G_HB 1. Its x component h equals
−1ᵀ G_BH G_HH⁻¹ e_x by transposition. Therefore

```text
ΔI(R) = V h² / (R + Z).
```

Two distinct test resistances determine the intercept and slope of
1/ΔI against R. For exact zero changes h is zero. Otherwise the slope
determines Vh² and the intercept gives Z. The passive maximum principle
fixes the sign, 0 ≤ h ≤ 1. A DC measurement alone does not identify a signed
differential probe, a nonreciprocal circuit or the transient.

For the pair above, the baseline supply current is 1/2340 A. The increase
with 390 Ω is 1/29250 A in both. With 1,560 Ω it is 1/71370 A in the low
circuit and 1/33930 A in the high one. Use exact fractions or decimal SI
values in [recover.py](recover.py). It reads the changes alone and needs
no model files.

```sh
python3 lab/observability/recover.py --threshold 1/3 --error 1e-8 \
    --read 390 1/29250 --read 1560 1/71370
python3 lab/observability/recover.py --threshold 1/3 --error 1e-8 \
    --read 390 1/29250 --read 1560 1/33930
```

An absolute error of 10 nA on each **difference** still separates
0.166549–0.166785 V from 0.498931–0.501076 V. Include error in the baseline
when setting that bound. The program intersects the linear strips
(ΔI ± error)(R + Z) bounding Vh² using rational arithmetic, with measurements
treated as independent intervals. The displayed square roots are rounded.
Decisions compare exact squares. Unresolved or inconsistent readings exit 1.
Consistency only checks the stated inequalities. Additional knowledge of
the topology or correlated measurement errors could narrow the range.

Try two close, weak loads. Even 1 fA error can leave the low case unresolved.

```sh
python3 lab/observability/recover.py --threshold 1/3 --error 1e-15 \
    --read 1e9 1/36000015210 --read 1000000100 1/36000018810
```

## Can the two interventions also recover a waveform?

Yes in principle, given **complete, exact** terminal responses. For every
positive real Laplace frequency s, a reciprocal RC network with zero
initial charge has nodal matrix G + sC. Ordinary capacitors now act like
positive conductances sC, including capacitors between pairs of nodes.
For a common unit step on the ports, multiply the Laplace transform of
the measured current change by s to normalize the drive. Apply the same
two-load inverse at that s. The positive root gives the hidden transfer
h(s) because the maximum principle still holds on the positive real axis.

Two rational transfer functions agreeing there agree identically. Thus
the tests determine the hidden transient for *every* common drive with
zero initial charge. For separate drives, excite one port at a time
while grounding the others, measuring current at the excited port to
obtain its transfer to x. This argument neither specifies a stable
inverse Laplace algorithm from noisy samples nor obtains an entire
waveform from finitely many sampled frequencies. A finite check of
this extension appears in [check.py](check.py).

## Audit an entire family in two linear solves

[Mesh example](mesh.cir) and [audit program](bounds.py) use Mirch's
`--inspect` output. Use 1 V grounded sources at all observed terminals,
positive resistors and grounded capacitors with zero initial charge.
The audit uses the resolved circuit, ignoring its analysis and probe
requests. It requires a resistive path from each hidden node to an observed
terminal. The dense rational reference implementation caps hidden nodes at
64. The bounding argument also applies with a sparse solver.

```sh
python3 lab/observability/bounds.py lab/observability/mesh.cir z \
    --threshold .5 --emit out/witnesses
out/mirch out/witnesses/min.cir
out/mirch out/witnesses/max.cir
```

Use a new output directory. The exact calculation takes the binary64
component values as given. Exported witness decks round the resulting
rational values for the simulator. Parallel devices are combined.

Let T be a positive diagonal matrix, identity on B, with diagonal t.
Replace the nodal matrices by TGT and TCT. For any solution v of the
original equations, the new solution T⁻¹v has the same terminal voltages
and currents for every drive. Grounded capacitors stay positive and scale
by tᵢ². The new conductance of an edge ij is tᵢtⱼ times its original
value. The remaining conductance to ground at node i is tᵢ(Gt)ᵢ. Thus
**Gt ≥ 0** is necessary and sufficient for passive realization within
this family. Ground shunts are allowed to appear or disappear. A known
ground-shunt pattern or known internal capacitances can invalidate a
witness. The audit makes no outer bound claim for unrelated topologies.

To find the sharp range for node k, solve G_HH against two right-hand
sides, −G_HB 1 and e_k. Call the solutions u and z, padding the port
entries with ones and zeros respectively. Then Z = z_k.

1. Every feasible t has t_H ≥ u_H by the nonnegative inverse of the
   grounded resistor matrix. The choice t = u is feasible. All hidden
   shunts vanish, and each port has nonnegative residual conductance.
2. Hold t_k fixed. Away from k and the ports, the least feasible
   coordinates are harmonic, namely t = u + βz with β = (t_k−u_k)/z_k.
   Replacing any feasible vector by this one leaves its k value fixed
   and can only increase the remaining shunt at every port. This follows
   by the same nonnegative-inverse argument on H excluding k.
3. Increase β until some port row of Gt first reaches zero. That endpoint
   maximizes t_k, since every larger value would have a negative port shunt
   even with the smallest possible hidden coordinates.

In [the mesh](mesh.cir), nominal z is 50/151 V. Its full range inside this
family is **550/5889 to 1 V**. A threshold strictly between the endpoints
has two opposite witnesses. At either endpoint the program reports
`no_straddling_pair` because it requires strict separation. A nominal
graph with all shunts positive also has strictly positive shunt witnesses
for interior thresholds by moving both endpoints slightly toward t = 1.

To maximize separation between endpoint worlds with t_k = L and U, use
R = Z/(LU). Indeed the two current changes at unit bias are
u_k²/(R t_k² + Z). Their difference peaks at that R by differentiation.
The mesh yields **428.718 Ω** and a **180.630 µA** difference. This choice
targets these two candidates. Two loads still identify the DC decision
when the family assumption is unavailable.

## Checks and limits

[check.py](check.py) verifies both sets of divider conductances exactly,
replays all six load cases through Mirch, and optionally checks the DC and
transient readings against ngspice 47 with KLU. It uses independent exact
star-mesh elimination at four real Laplace frequencies to check both mesh
witnesses. It also replays the optimal test and half and double its
resistance. The analytical identities above establish the all-frequency
claim. Sampled checks alone could miss a different response.

A test shunt requires physical access or an installed test switch. When no
such intervention is possible, the witness pair is a reason to withhold
the hidden decision. Nonlinear operating-point shifts, unknown probe
impedance, resistor uncertainty and dynamic load effects require different
measurement models.
