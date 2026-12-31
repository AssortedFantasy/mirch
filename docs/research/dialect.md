# Which RC deck is harder to misread?

> Design study. For current syntax and diagnostics, see the [reference index](../README.md).

A and B are the original proposals for the [native interface](../interface.md).
The [native reader](../native.md) implements the positional form. C is an
[executable design trial](../language.md). Each circuit has two copies of
the [RC branch](../experiments.md). Both start with zero charge and apply
1 V at time zero without a prior DC solve. An external script doubles
only branch B's resistance. The JSON case records below illustrate the
original proposals. The current CLI uses whitespace-delimited edits
and a results object.

## A · Positional devices and inferred units

Device letters imply terminal order and units. Accept `m` and `Meg` but reject
bare `M`. The [ngspice convention](https://ngspice.sourceforge.io/docs/ngspice-46-manual.pdf#page=48)
makes `1M` a milliohm in a resistance field.

```text
V1 in 0 1
RA in a 1k
CA a 0 1n ic=0
RB in b 1k
CB b 0 1n ic=0
.tran to=5u init=given
.measure ta v(a) rise=1 level=0.5 from=0 to=1u
.measure tb v(b) rise=1 level=0.5 from=0 to=1u
```

Script input `{"case":"slow","set":{"RB.r":"2k"}}`.
For `10kk`, return `E_SCALE slow set.RB.r character 4 — second prefix k. Did you mean 10k?`

## B · Named terminals and checked dimensions

Require a unit on every physical literal. Distinguish `mOhm` from `MOhm`.

```text
voltage V1(pos=in, neg=0, dc=1V)
resistor RA(p=in, n=a, resistance=1kOhm)
capacitor CA(p=a, n=0, capacitance=1nF, initial=0V)
resistor RB(p=in, n=b, resistance=1kOhm)
capacitor CB(p=b, n=0, capacitance=1nF, initial=0V)
transient(stop=5us, start=given)
ta = first_rise(voltage(a), level=0.5V, from=0s, to=1us)
tb = first_rise(voltage(b), level=0.5V, from=0s, to=1us)
```

Script input `{"case":"slow","set":{"RB.resistance":"2kOhm"}}`.
For `2kV`, return `E_UNIT slow set.RB.resistance — expected resistance, got voltage. Check the target or supply ohms.`
Either invalid override prevents a solve and returns a nonzero exit.

## C · Keep the short terminal order and give each literal a fixed meaning

The [running example](../../examples/mi/two_branches.mi) lets us compare
physical edits with observation edits. The shared definition is short.

```text
component Branch(input, output, ref; r=1kOhm, c=1nF) {
    feed = R(input, output, r)
    store = C(output, ref, c)
}
```

Both instances wire their ports by name. The program uses one run and
two observations of it. First change a part. Then change only the cutoff
time for reporting crossings. The source current sample stays at 1 µs.

```sh
out/mirch run examples/mi/two_branches.mi right.r=2kOhm
out/mirch run examples/mi/two_branches.mi right.r=2kOhm deadline=5us
```

The first command deliberately exits nonzero. Try `right.r=2kV` to see
the instance path, expected dimension and supplied dimension before a solve.

### Where should inference stop?

Consider three policies for a library parameter used far from its declaration.

| Policy | Declaration | What a reviewer can know on this line |
|---|---|---|
| Field supplies the dimension | `param load = 1m` | The scale, provided the reader knows the dialect |
| Declaration supplies the dimension | `param load: Ohm = 1m` | A resistance, provided `m` always means milli here |
| Literal supplies the dimension | `param load = 1mOhm` | A resistance of one milliohm |

The first policy suits a dense column of extracted capacitances. A
million repetitions of `fF` would add no information once a column says
`capacitance [fF]`. Applied to a general expression it leaves the reader
with a puzzle. If `stop = r * c` must be a time, how should the checker
assign dimensions to two independent untyped inputs? Even a unique
solution elsewhere in a design could change after a new measurement
or an edit to a caller. I would keep this policy in importers with a
declared schema.

The second policy is attractive for required parameters with no natural
default. I would try `component Pad(a, b; r: Ohm)` before inventing a
dummy nominal value just to establish the parameter's type. It also gives
a useful error at the public interface when a mistyped default would
otherwise shift the error deep inside the cell. A difficult case remains.
For `r: Ohm = 1m` and `width: m = 1m`, should a familiar `m` mean milli
in one expression and metre in the other? Copying either literal into
a script would require its original context.

The prototype uses the third policy. The same quantity reader handles a
model property, an expression operand, a command-line edit and a decision
margin. On the other side of the equals sign, the dimension of `r * c`
follows by arithmetic. There is a cost. Even a zero-valued voltage
source needs `0V`. We allow the literal `0` as a terminal because ground
names a node. A zero-volt source has two terminals and can carry current.

Dimensions alone cannot make a design readable. `p` and `n` on an ideal
capacitor still determine the orientation of its prepared voltage.
Two equally valid current integrals both have units of charge, but
only one belongs to a given supply. A reusable review should ask for
the branch and the sign as well as the number.

## Shared result for the valid inputs

The solve succeeds. Both measurements are required, so the process exits
nonzero and preserves the first result. The expected values below are rounded.

```json
{"case":"slow","solve":"ok","status":"incomplete",
 "ta":{"probe":"a","status":"ok","unit":"s","value":6.93147e-7},
 "tb":{"probe":"b","status":"no_crossing_in_window","unit":"s"}}
```

Widen both closed windows to 5 µs. The second crossing should now appear
at 1.386294 µs and the exit should succeed. At 1 µs the current entering
the positive terminal of V1 is −0.671145 mA. Delivered current is its opposite,
`[exp(−1) + 0.5 exp(−0.5)] mA`.

See [one NAND and three ways of describing the same wiring](experiment-language.md)
for a working typed experiment and two further proposals.

## Blind trial

Give newcomers and SPICE users anonymized decks in randomized order. Hide the
answers. Ask them to predict the sign, crossings and effective resistance,
then generate a third branch. Reverse declaration order, replay the override
and remove it. Require the same branch identities and full baseline recovery.
Try a titled legacy deck with `1M` under explicit import and native parsing.
Remove the title and repeat native parsing to isolate the suffix error.

Reject any design for a silent scale change,
misdirected override, invented event or lost result. Among survivors, compare
first-attempt mistakes, time to correct them and generator complexity by group.
Include all three forms and rotate which one each person sees first.
Record any mistaken predictions before showing the diagnostic. The
[executable checks](../../tests/mi/check.py) establish the implemented
semantics. The human trial remains open.
