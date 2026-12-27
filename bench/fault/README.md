# Which single fault matters most?

Use a native `.op` deck or a [checked experiment](divider.mi)
with **one selected voltage measurement**. The command
considers positive resistors, ideal voltage and current sources at their
time-zero values, open capacitors and shorted inductors. It contracts ideal
voltage constraints, retaining the offsets of floating source trees. A loop
of ideal sources or an ungrounded nominal component is an error.

```sh
make
out/mirch --fault open bench/fault/divider.cir
out/mirch --fault factor=2 bench/fault/divider.cir
out/mirch --fault ohms=1Meg --fault-prefix R2 bench/fault/divider.cir
out/mirch --fault bridge=0.9m bench/fault/divider.cir
out/mirch fault bridge=900uV --wire dut.Feed,dut.feed --to-node dut.ref \
    bench/fault/divider.mi --experiment operating --observe output
```

- **Select the circuit and probe.** Use the [same inputs as run](../../tests/frontend/README.md),
  including `--ask` and parameter overrides. With several measurements,
  select one using `--observe NAME`. Checked names and prefixes preserve
  case. The two wire segments `dut.Feed` and `dut.feed` above are distinct.
  Checked bridge thresholds require volts, replacement resistances require
  ohms and factors take bare numbers.
- **Open, multiply or replace** each eligible resistance individually.
  Find the largest absolute probe voltage change. An optional name prefix
  selects the eligible devices. The measurement gives the edited
  voltage. `fault` includes the witness, nominal voltage, signed change,
  intervals and any other possible winners. An opening that floats **any**
  component is listed under `disconnected` even at zero nominal current.
  It makes the case incomplete, preserving the best connected result.
- **Add one resistive bridge.** Given a minimum acceptable probe voltage,
  find the largest bridge resistance at the failure boundary over all
  unordered pairs of distinct nodes, including ground and pairs already
  joined by resistors. Use `--to-ground` for leaks to ground only.
  The answer `critical_ohm` encloses the threshold. A lower resistance on
  the witness pair fails. Any resistance above the upper endpoint passes
  anywhere. The measurement gives the voltage at the verified `fail_ohm`.
  On the example, the critical midpoint leak is **2.25 MΩ**. A leak at
  the output needs to reach 8,991 Ω to do the same damage.
- **Search continuous contacts.** [Declare one or two resistive paths](wires.md)
  to place bridges anywhere along a wire, including between netlist nodes.
- **Scope.** Use expanded devices and nodes for independent physical faults.
  In a `.parallel` group the solver edits the **scaled aggregate**, including
  for fixed resistance replacements. It reports `scope=synchronized_aggregates`.
  No probability, layout adjacency or process uncertainty is assumed.

Tied or unresolved winners, no connected edit, absence of a destructive
bridge, and a nonpositive or unresolved nominal margin produce distinct
incomplete measurement statuses and nonzero exit. An ordinary edit also
reports `uncertain_voltage` when a nominal, edited or change interval
has half-width over 10 nV or 10 parts per billion of its magnitude,
whichever allowance is larger. A numerical failure is a failed solve.

## Why most edits need no solve

For reduced conductance matrix G, solve for nominal voltages x and adjoint
z, with one ampere injected across the probe in the source-suppressed
network. Across edge u, let v be the full physical drop including fixed
offsets, w the adjoint drop, and r the effective resistance
`uᵀ G⁻¹ u`. A conductance change d moves the output by

```text
−d v w / (1 + d r).
```

For an open of resistance R the signed change is `v w / (R − r)`.
A bypass of resistance P gives `R − r ≥ R² / (R + P)`. Fundamental cycles
identify all bypassable edges, then short edge-disjoint detours tighten
the bound by conducting in parallel. A limited detour search only weakens
the bound. Check larger upper bounds first, stopping below the largest
proved lower bound. The finite-resistance formula avoids subtracting
nearly equal conductances. Rebuild the winner independently, and also
rebuild candidates whose denominator is too uncertain. `--scan` disables
pruning. `--exhaustive` refactors every connected edit.

For a new bridge B the output drop is `v w / (B + r)`. With positive
nominal margin m the critical B is `v w / m − r`. Partition nodes by
nominal and adjoint voltages. Bound whole pairs of boxes by ranges of
v and w, using `|w| ≤ r` from reciprocity and the maximum principle.
Recursively split promising blocks, counting every unordered pair once.
Two trial resistors straddle the selected threshold. For each trial,
predict every node from the selected port response and check physical
KCL on the edited network. A positive conductance can only reduce the
probe resistance, so the original error bound remains conservative.
Inconclusive checks trigger fresh factorizations. `--fresh` forces them.
`--scan` enumerates every pair and is only practical on small graphs.

**Numerical contract.** For a port carrying one ampere, the voltage extrema
occur at its terminals and their range includes ground. Thus an approximate
solution with physical KCL residual ρ has port error at most
`r ||ρ||₁` by reciprocity. For an approximate unit-current solution
itself, divide the computed port drop by `1 ± ||ρ||₁` to enclose r.
The solver uses path-resistance upper bounds during screening and outward
rounding in extended IEEE arithmetic on the parsed binary64 values.
The proof concerns the stated passive network. Backward error of the
rounded sparse matrix alone would be insufficient. Loose bounds, near
bridges and indistinguishable competitors can force many solves. In the
worst case the bridge search still visits quadratically many pairs.

## Complete decision scripts

```sh
python3 tests/fault/check.py out/mirch 120
python3 tests/fault/bridge.py out/mirch 140
python3 bench/fault/race.py --sizes 8 16 32 --repeats 5 \
    --ngspice "$REFS/ngspice-47" --xyce "$REFS/Xyce-7.10.0"
python3 bench/fault/pairs.py --width 128 --limit 3.9
python3 bench/fault/pairs.py --width 256 --limit 4.3
python3 bench/fault/pairs.py --width 512 --limit 4.8
```

Set `REFS` to the reference binary directory. Each runner writes JSONL
under `out/`. Use `--output PATH` for separate files. The small random
checks solve the original MNA equations over rational numbers for every
edit. They recover bridge thresholds by fitting the reciprocal drop at
1 Ω and 2 Ω, then solve both reported witness resistances exactly.

The square grid has unit resistors, a 1 A injection at the first corner
and a 1 Ω return from the opposite corner to ground. Probe the last row
at column `floor(width/3)`, zero based. Only `Rmesh` wires are eligible
for opens. Including `Ranchor` correctly yields a disconnected candidate.

Measured on shared x86-64 Linux with GCC 13.3, Makefile defaults, Python
3.12 and warm filesystem caches. Every time includes a new Python worker,
deck generation, simulator startup, all decision work, JSON consumption
and shutdown. Peak RSS refers to the simulator child, including inherited
pages. See [observations](observations.json) for full-precision repetitions,
build identifiers, values, error intervals and resource measurements.

### Open any one wire

Five interleaved rounds gave these median milliseconds with Mirch build
`41c89af`, ngspice 47 KLU and serial Xyce 7.10.0. All 75 scripts named the
correct wire and both voltages within 10 nV of the independent grid cosine
expansion. Maximum observed error was below 0.7 pV.

| Width | Edits | Bounded | Full port scan | Fresh factors | ngspice | Xyce |
|---|---:|---:|---:|---:|---:|---:|
| 8 | 112 | 24.2 | 28.2 | 35.5 | 58.4 | 78.0 |
| 16 | 480 | 29.7 | 72.1 | 193.9 | 410.4 | 170.2 |
| 32 | 1,984 | 35.7 | 758.8 | 4,162 | 7,097 | 3,021 |

At width 32, timings ranged over 35.3–40.3, 749–837, 4,150–5,584,
6,938–8,591 and 2,555–4,847 ms respectively. Peak child RSS was 14,336,
14,592, 14,336, 18,192 and 80,420 KiB. Both reference scripts use one
process, with a self-sensing controlled current source per wire and
gain switched between 1 S and exactly zero. ngspice runs `alter` and
`op`. Xyce sweeps a single fault index by `.dc`. The reference scripts
consume every probe value to select the winner. Timings include that
scripting cost. This compares these particular workflows at fixed controls.

### Add a bridge anywhere

Three complete scripts per size and method. `pairs.py` independently
synthesizes nominal and adjoint grid voltages by a cosine expansion, checks
the source-to-ground crossing, and bounds all other products using 128
voltage bins. This numerical cross-check is separate from the interval
proof. Every case selected the input-to-ground pair with one port solve.

| Width | Minimum V | Pairs | Blocks visited | Critical Ω | One factor, ms | Fresh witnesses, ms |
|---|---:|---:|---:|---:|---:|---:|
| 128 | 3.9 | 134,225,920 | 56 | 266.02526 | 196 | 372 |
| 256 | 4.3 | 2,147,516,416 | 64 | 239.38308 | 1,344 | 2,435 |
| 512 | 4.8 | 34,359,869,440 | 72 | 491.08104 | 15,191 | 28,711 |

The one-factor runs (`e9ef2c0`) at width 512 ranged from 11.41 to 15.33 s
and peaked at 848,432 KiB. The earlier fresh-witness build (`721cb62`)
took 26.98–32.72 s and 1,287,744 KiB. Use `--fresh` to replay its method.
All other pairs were bounded by 467.493 Ω, below the winning interval
[491.08089, 491.08119] Ω. The regular grid favors separation. The three
LU solves and two full KCL checks still visit the physical network.
