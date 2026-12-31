# What survives a change of experiment?

> Design study. For current syntax and diagnostics, see the [reference index](../README.md).

A NAND with one input tied low should keep its output high. The
[example](../../examples/mi/charge_sharing.mi) has just four transistors.
With both inputs low, its internal node floats. Start that node at
0 V or 800 mV, wait a nanosecond, then raise the other input.

```sh
out/mirch run examples/mi/charge_sharing.mi
out/mirch run examples/mi/charge_sharing.mi trapped=800mV
out/mirch run examples/mi/charge_sharing.mi gate.load=75fF
```

| What changed? | Idle | Read at 1.1 ns | Lowest sampled output | At 10 ns |
|---|---:|---:|---:|---:|
| Nothing | 1 V | 0.198 V | 0.189 V | 0.999 V |
| Prepared internal voltage | 1 V | 1 V | 1 V | 1 V |
| Physical output capacitance | 1 V | 0.701 V | 0.634 V | 0.990 V |

The first two experiments agree on every accessible pin throughout
the idle interval. They disagree on the bit. The last experiment
asks whether a change to the hardware can make the hidden history
irrelevant. Those are different edits and I want them to **look**
different.

## Give the state to the experiment

Here is the passage I want to see when debugging a bad read.

```text
step = tran(stop=10ns, maxstep=2ps, start=state(
    gate.output.v=supply,
    gate.stack.v=trapped
))

idle = at(step.v(out), 1ns)
read = at(step.v(out), 1.1ns)
low = min(step.v(out), from=1ns)
final = at(step.v(out), 10ns)
```

I first put `ic` on each capacitor. It was convenient while the
capacitor sat next to the experiment, then it disappeared inside a
cell definition. A reader comparing two experiments had to search
the cell library to discover how they differed.

The next draft used `start=given` and a separate
`initial(step, gate.stack.v=...)` statement. That made a reader chase
two references just to find the state of one trajectory. A state
expression reads as a value. Moving the run moves its preparation
with it. A saved state from an earlier run could eventually occupy
the same position. Matching such a state after a topology edit is
an open question. A solver's internal vector indices would be a
particularly bad basis for that decision.

If someone adds a capacitor, the explicit state above becomes
incomplete. Naming the missing part is a useful error. For a large
array, `state(rest=discharged, bank[2].store.v=100mV)` explicitly
answers the question for all other cells, including new ones.

## Choose what the eye follows

Here are three descriptions of the same wiring. Only the first is
accepted by this prototype.

```text
net src, out
feed = R(src, out, 1kOhm)
hold = C(out, 0, 1nF)
```

```text
net src, out
feed: R(1kOhm) on src, out
hold: C(1nF)   on out, 0
```

```text
feed = R(1kOhm)
hold = C(1nF)
src = join(feed.p)
out = join(feed.n, hold.p)
ground(hold.n)
```

The first keeps the familiar sequence of terminals followed by value.
It is the easiest to sketch with two parts. For a library of sized
devices I prefer the second. It separates choosing a device from
wiring an occurrence. One could name `R(1kOhm)` once and connect
two independent copies. It also makes a change of wiring stand out
on the right in a long column of nearly identical cells.

The third makes a junction conspicuous. It is attractive when
generating a circuit from a layout or asking which terminals share
charge. Following a path through a stack requires jumping between
lines. I would keep this operation in a wiring API. In text I want
the convenience of referring to `gate.stack.p` without having to
write a separate sentence for every net.

A question to revisit when adding a model library is whether a
designer can change one occurrence from a generic device to a
foundry part, keep its terminal assignments in sight and tell
which other occurrences share the new parameters. If that change
becomes awkward, I would revisit the second spelling.

## Give an observation a subject

`step.v(out)` names both the run and the place being measured.
`gate.stack.v` in a state expression names the oriented initial
voltage across a physical capacitor. A unit checker alone cannot
tell these jobs apart. Each uses volts. Likewise a time on one
run is a poor trigger for a delay on an unrelated run, even when
both carry the same unit.

The prototype binds one trajectory per experiment. I would like
to use the same observation on simulated data and a scope capture.
A capture would need a declared reference, time origin and
interpolation rule. A missing crossing between two scope samples
and a proof that no crossing is possible should remain distinguishable.

## When a bound answers more than a waveform

Why 75 fF? In this idealized example the lower NMOS stays off. The
supply can add charge, and the two capacitors can exchange it.
When the output voltage y decreases, the internal voltage z cannot
exceed y. For initial y = 1 V and z between 0 V and 1 V,

```text
(Cout + Cstack) y >= Cout y + Cstack z >= Cout × 1 V
```

during any decrease. With independent ±10% capacitance changes,
the output therefore stays above 67.5 / (67.5 + 55) V, about
0.551 V. This argument covers every initial voltage in that range.
It depends on the synthetic level-1 model, grounded capacitances,
fixed rails and absence of leakage and gate coupling. The waveform
measurements alone provide no such guarantee.

A future experiment could ask whether the read can fail given
that range of preparations. I would want either a failing state
to replay, a bound with its assumptions or an explicit gap. One
successful preparation would answer a much smaller question.
