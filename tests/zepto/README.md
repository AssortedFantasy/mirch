# Zepto circuit checks

The four Zepto reports cover 83 observations on `d643c49`. The supplied
checker counts reproducing errors as success. We replayed 183 direct
commands on that revision and on the combined changes. The checks below
also exercise generated inputs and controls. Use the linked tests to
recheck a result without the original archive.

Run `tools/ci.sh` for the core. With the [model build](../../docs/models.md)
also run the [compact and RF checks](../yocto/v8.md) and

```sh
python3 tests/magnetics/check.py out/mirch-models
python3 tests/pss/driven.py out/mirch-models --bsim4
python3 tests/yotta/replay.py out/mirch-models --case 22
```

## Charge, flux and timing

| Reports | Check | Where it stops |
|---|---|---|
| Z1-01, 02, 04, 17 | [BDF](../bdf/README.md) preserves small corrections across successive winding steps. The k = 0.70 bridge takes 1,915 steps under the original 2,000 limit. [Opening a switch](../magnetics/README.md) checks a 1∶500 winding against two exponential modes. | Recheck sign, flux and terminal current when reversing a winding. |
| Z1-03, 05, 09 | [Switch returns](../switch/README.md) and [floating secondaries](../magnetics/README.md) include series resistance. The PFC peak is 259.954 V. | The floating relay gives 228.484 GV with SDIRK2, consistent with the ideal off resistance. BDF and trap still fail there. |
| Z1-10, 14 | [Push-pull](../magnetics/README.md) reaches 43.94115 V in 50,706 steps on auto. [Saturating inrush](../bdf/README.md) reaches 221.5291 A in 1,865,846 steps. The secondary rings at 4 MHz as predicted by leakage and junction capacitance. | Both exceed 20,000 steps. The 60 ms inrush needs `tran.maxsteps=2000000`. Explicit trap fails late on the long push-pull run. SDIRK2 stalls near turn-on. |
| Z2-04, 05, Z1-18, Z3-20 | [Commutation](../magnetics/README.md) checks the bare catch diode at 6.14684 V. [Rectifier shooting](../diode/README.md) checks mean voltage and winding balance. [Flyback](../bdf/README.md) gives 6.122 V. | The catch diode with 1 pF gate overlap still fails. Extra secondary probes can exhaust the flyback step budget. |
| Z1-07, 08, 13, 19, Z4-04, 08 | [Driven capacitors](../transient/README.md) retain charging current on ideal and buffered nodes. The AM test gives 113.988 mV on SDIRK2 and 113.989 mV on BDF. | A capacitance jump with continuous charge on a prescribed ramp is supported. A finite gap in BSIM4 terminal charge is still rejected. |
| Z1-15, 16, Z2-03 | [Behavioral feedback](../behavior/README.md) tests finite derivative jumps and independently integrates phase. The original detector finishes 3 µs with a late mean of −18.192 mV. | There is no 25th rise. The period is incomplete. |
| Z1-20, Z3-08, 13 | [Power](../power/README.md) checks work at a fixed supply against transferred charge (−19.276 fJ). [Contact currents](../transient/README.md) include transistor and switch branches. | The fixed-voltage identity alone cannot check work on a moving terminal. |
| Z1-11, 21, Z3-17, 18 | [Line timing](../line/README.md) preserves repeated arrivals and current observations. The eight-cell response is 0.91765965 V at 1.5 ns against 0.91765981 V from propagation matrices. | The two-cell case takes 17,811 steps and exceeds its 5,000 limit. |
| Z1-12, Z4-05, 06 | [Channel fitting](../channel_fit/README.md) retains the measured DC response and the flight time of the dispersive line. | Refit to update an existing generated include. |
| Z1-22 | [Shooting](../../docs/shooting.md) keeps the orbit independent of the noise offset. | Orbit closure alone gives no noise accuracy guarantee. |

## Small signals, stability and observations

| Reports | Check |
|---|---|
| Z1-06, 23, Z2-08, 09 | [Dense solves](../linear/README.md) retry with row scaling. [AC bridge checks](../ac/README.md) recover a 2.5 × 10⁻²² V imbalance and test ideal probe connections. |
| Z2-02 | [Coupled thermal noise](../noise/check.py) integrates to 2.035686 µV RMS, consistent with kT/C variance. Input referral stays unavailable at a gain null. |
| Z1-24–28 | [Harmonic balance](../rf/README.md) compares requested complex coefficients after increasing each order by two. Unstable results give `E_HB_ORDER`. A higher-order Gilbert mixer gives 325.117 mV at the IF. This costs another solve. Check `stats.hb_order_probe` for skipped comparisons. Two nearby orders can still share an error. |
| Z3-05–07, 19, Z4-01 | [Storage modes](../modal/README.md) respect decimal source loops. [DC sweeps](../dc/README.md) preserve weak returns at zero. The regenerative cases now report `E_GROWTH`. This guards against accepting an unresolved startup and does not predict which state wins. |
| Z3-09–11 | [Bipolar transit charge](../bipolar/README.md) keeps the model's cutoff kink and scales products before exponentiation. The extreme VTF case exceeds the representable charge range and gives `E_DEVICE`. |
| Z3-12, 14, 15, 16 | [Supply pulse checks](../feed/README.md) integrate clipped windows and search for interior extrema. [AC bands](../ac_band/README.md) distinguish a touch from a through crossing. |
| Z4-02, 03, 07, 09 | [RC cancellation](../regions/README.md) recovers −4.8828125 pV·s. [Settling](../settled/README.md) gives 16.11809565 ns for a 1 ns pole at 10⁻⁷. [Skew bounds](../skew/README.md) enclose an RLC peak. [Sensitivities](../gradients/check.py) include the slope at a moving sample. |

## Decks and scripts

| Reports | What to check when updating |
|---|---|
| Z1-30, Z2-01, 12 | [Wrapper geometry](../../docs/language.md) inherits the declared scale, including squared area units. Specify explicit units for old assumptions. Parenthesize chained powers across dialects. |
| Z1-29, 31, Z2-10, 13–17 | Read [structured errors](../../docs/interface.md) even on nonzero exit. In particular, `compare` now returns an error object. Repeated worker options are rejected. [JSON checks](../json_cli/check.py) include invalid input bytes. |
| Z2-06, 07, Z4-10 | [Disturb retries](../disturb/README.md) start fresh. [Comparisons](../decision/check.py) keep analytic observations during refinement. [Feedback clocks](../../docs/feedback.md) retime trailing knots when regenerated. |
| Z2-11, Z4-11–13 | [Plots](../../docs/plot.md) check scales, resolve step axes without regard to case and find signals across all inputs. |
| Z2-18, Z3-01–04, Z4-14 | [Import checks](../import_spice/check.py) cover include traces, quoted paths, sweep expressions, AC suffixes and temperature limits. Unsupported waveform names get a [source diagnostic](../parser/check.py). |
