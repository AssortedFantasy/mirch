# Size an FPGA routing switch on SKY130

Which switch and transistor sizes minimize area × worst delay while meeting
slew, energy and rail limits? This is a transistor-level experiment in the
spirit of COFFE. It uses an original two-level switch box circuit and a
discrete sizing search. It covers one configured routing path. Architecture
generation, LUT sizing, configuration storage and physical layout remain
outside this experiment.

The default 8-to-1 mux favors a transmission gate with one unit NMOS and
two unit PMOS devices in the final inverter. **Sizing at TT alone picks a
pass transistor design that misses the falling edge at SS.** Both Mirch and
ngspice reproduce that failure.

## Run from the repository root

Use Python 3.10+ on Linux, a [BSIM4 build](../../models/bsim4/README.md)
and optionally ngspice 47 with KLU. The combined `out/mirch-models` also
works. Only the first command after creating the cache needs the network.
Keep model data, decks and reports outside Git.

```sh
cache=$(mktemp -d)
python3 bench/pdk/sky130.py fetch "$cache"
python3 bench/fpga/size.py "$cache" --mirch out/mirch-bsim4 --jobs 4 --show \
    --ngspice "$NGSPICE" --report "$cache/route.json" --emit "$cache/decks"
out/mirch-bsim4 "$cache/decks/49-ss-20.0f.cir" Cload.c=10f
```

Omit `--ngspice` for a Mirch-only decision. The report and optional deck
directory must be new. The plain deck has first-edge measurements for
interactive edits. The corresponding `-guarded.cir` matches the scored deck
and asks about extra edges. On a clean pulse those extra probes correctly
report `no_crossing_in_window`, producing `incomplete` and exit code 1.
The `-ng.cir` deck expands each parallel device and writes accepted samples
to `wave0` in the working directory. Run it in a fresh directory.

Try a different mux and a tighter energy limit. Each sizing flag accepts a
list of independent parallel counts. For a given topology, the search tests
the Cartesian product.

```sh
python3 bench/fpga/size.py "$cache" --mirch out/mirch-bsim4 --jobs 4 --show \
    --groups 4 --inputs 4 --loads 20 5 --energy-fj 210 \
    --switch tg --first 1 --second 1 --restore 1 2 --drive-n 1 2 --drive-p 2 4 \
    --report "$cache/wider.json"
```

## Circuit and objective

[The generator](routing.py) uses [verified SKY130 cards](../pdk/README.md)
at 150 nm channel length. One NMOS is 650 nm wide and one high-threshold
PMOS is 1 µm wide. Each has two isolated rectangular diffusions of 0.25 µm
depth. All devices have one finger. Mirch uses integer `m` to size each group
of identical transistors in parallel. Geometry never leaves the selected
bins. A different technology needs its own verified units, device rendering,
corner points and library in place of `Sky130`.

* Two fixed launch inverters drive 30 Ω and 1.5 fF into row zero, column
  zero. The first column is enabled in every row. Other inputs alternate
  between supply and ground. Each row drives a 1 fF and 20 Ω local wire.
  Only row zero passes through the second switch stage.
* `--switch pass` uses NMOS switches and one PMOS level restorer driven
  by the receiving inverter. `--switch tg` puts complementary transistors
  on both stages. All unused switches remain in the circuit. The controls
  are ideal static voltages. Real SRAM drive and simultaneous transitions
  on neighboring routes could change the answer.
* A receiving inverter drives a final inverter and a four-section RC wire.
  Set `--wire-ohm`, `--wire-ff` and `--sections` to change the total 120 Ω,
  5 fF and section count. The default loads are 20 and 5 fF at the far end.
* `--first`, `--second`, `--restore` and `--drive-n` each default to 1 and 2.
  Restore sizes the receiver NMOS. Its PMOS stays at one unit. `--drive-p`
  defaults to 1, 2 and 4. Both switch types together give 96 designs.
  SS runs at 1.70 V and 85 °C, TT at 1.80 V and 25 °C, FF at 1.80 V and 0 °C.
* Rank by the sum of drawn gate areas of all routing transistors, including
  off switches, keeper and both output inverters, times the maximum delay.
  The fixed launcher is excluded from area. `--fixed-area-um2` adds a common
  area to each candidate before multiplication. The default is zero. This
  proxy omits layout rules, shared diffusion, wires and SRAM cell area.

Drive 80 ps ramps starting at 300 and 2,800 ps. Measure launch-to-receiver
delay at 50% from `a` to `out`, output slew at 20–80%, and signed energy
drawn from Vdd over the entire 5.3 ns run including launch and static
current. Check `a`, `mux`, `inv` and `out` against their expected rails at
0, 2.8 and 5.3 ns. These are sample checks. Require one midpoint crossing
in each direction in the correct window on every observed node and one
crossing of each output slew threshold per direction. The default upper
limits are 900 ps delay, 225 ps slew, 240 fJ and 20 mV rail error. Override
with `--delay-ps`, `--slew-ps`, `--energy-fj` and `--rail-mv`.

## How the search avoids solves

[The search](size.py) starts with the first supplied corner and load.
Each maximum can only increase as points are added. Reject a measured
waveform failure or a hard limit failed even with the numerical allowance.
Visit remaining designs by increasing lower score. Once two complete,
eligible designs beat every remaining lower score even at their upper
scores, skip the rest. No ordering of corners or loads is assumed. The
`ranked` output only covers completed, eligible designs. Use `--full` for the
whole grid. A failed solve or unresolved winner returns a nonzero status
and `winner: null` in the report.

Screen at a 20 ps cap with rtol 0.005 and atol 0.0001. Use a 1 ps timing
allowance, 0.01 fJ plus 1% for energy and 0.2 mV for rail error. Retest
contenders for the first two places with (5 ps, 0.0002, 0.000002) and
(3 ps, 0.00005, 0.0000005). Tighten the timing allowance to 0.1 ps.
Require the final change to stay within half the tighter allowances
and the coarse-to-fine change within the screening allowances. Reject
invalidated pruning bounds and overlapping winning scores.

The optional ngspice check uses [refined traces](../pdk/connected.py)
on both finalists at every point, with explicit parallel copies. Charge
comes from integrating accepted supply current. The discrepancy plus
last refinement shift must fit the final allowance for each quantity.
The allowances are empirical. Both engines use BSIM4v5 equations. The
comparison tests the circuit solver, measurements and multiplier handling.
Only selected designs receive the tighter checks, so the full grid is
a control on screening at the original settings.

## Results and reversal cases

Run the complete [study](check.py) or omit `--study` to check just the lost
edge. The full run compares every shared screening result, deck hashes,
finalists and scores. It also tests an artificial score tie.

```sh
python3 bench/fpga/check.py "$cache" --mirch out/mirch-bsim4 --ngspice "$NGSPICE" \
    --jobs 4 --study "$cache/study"
```

Default finalist measurements are maxima over six operating points.
Both use one unit switch at each level and drive counts N=1, P=2.
Design numbers are zero-based within the specified search grid.

| Design | Receiver N | Gate µm² | Rise ps | Fall ps | Slew ps | Energy fJ | Area × delay µm² ps | ngspice µm² ps |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 49 | 1 | 3.1200 | 641.296 | 580.644 | 186.364 | 187.489 | 2000.842 | 2000.839 |
| 55 | 2 | 3.2175 | 622.841 | 608.528 | 185.622 | 192.523 | 2003.991 | 2003.986 |

The initial ±1 ps intervals overlapped. At ±0.1 ps the winning upper
score was 2001.154 against the rival's lower score of 2003.669. Maximum
disagreement with refined ngspice was 0.00248 ps in delay, 0.00555 ps
in slew and 0.00758 fJ in energy. The result is sensitive to the cost
model. The two nominal scores cross when the same 0.171 µm² is added to
each design. One extra square micrometre makes the larger receiver win.

| Grid edit | Winner | Runner-up | Winner delay ps | Mirch solves including refinement | Script s |
|---|---:|---:|---:|---:|---:|
| Default | 49 | 55 | 641.296 | 130 | 6.27 |
| `--full` | 49 | 55 | 641.296 | 600 | 12.17 |
| `--loads 10 5` | 55 | 49 | 572.974 | 130 | 6.19 |
| `--groups 4` | 55 | 49 | 671.029 | 130 | 8.57 |
| `--fixed-area-um2 1` | 55 | 49 | 622.841 | 130 | 6.04 |
| `--corners tt` | 7 | 19 | 495.742 | 108 | 2.52 |

TT alone chooses the NMOS pass tree with counts (1, 1, 2, 1, 2) in grid
order. At SS with 20 fF it rises only at 2.345 ns. After the input goes
low, the final mux node is still at 0.88918 V. The output is at 1.700009 V
at 5.3 ns. Both simulators completed and recorded exactly one output
midpoint crossing. The test makes no assertion about later times.

The full grid had 29 eligible designs, two with marginal constraints, 44
over limits and 21 failing waveform checks. The default search ran 106
screening points instead of 576. Both searches added 24 refinement solves.
There were no solver failures. One fresh Python script per row ran with
four workers on shared Linux x86-64 using the combined build (SHA-256
prefix `8c8fa4fdf5`) and ngspice 47 (`485112f154`). These single trials
include process startup, cached model verification, deck generation,
simulation, ngspice cross-checks and report consumption. Peak Python and
child high-water RSS were each under 31 MiB, possibly including inherited
pages. Timing varies with host load. The comparison measures search work
and makes no simulator speed claim.
