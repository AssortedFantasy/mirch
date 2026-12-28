# Is that slope inside one model bin?

A width or length edit can change the coefficients as well as the
dimension. On `e989348`, `--compact-geometry` refused every numbered
BSIM4 card. The local adjoint now keeps the resolved card only after
checking the full stencil against the same selector as a fresh bind.

## Check a SKY130 amplifier

Use a [BSIM4 build](../../docs/models.md) and the filled
[SKY130 cache](../pdk/SKYFAMILY.md). Generate the eight-transistor
Miller OTA in a new directory. [The replay](bins.py) checks each W/L
derivative against two fresh operating points. It separately inspects
the perturbed card names to catch edits that leave the active bin.
Each row gives a slope per **fractional** change in one field, in the
measurement's units. The CLI itself returns SI derivatives per metre.

```sh
m=out/mirch
python3 bench/pdk/ota.py --cache "$cache" --emit out/ota
"$m" sensitivity out/ota/tt-dc.cir --compact-geometry --json
python3 bench/gradients/bins.py "$m" out/ota/*-dc.cir > out/base.jsonl
python3 bench/gradients/bins.py "$m" out/ota/*-dc.cir \
    --set w_in=3.6547875u --set w_load=1.9756737u --set w_2nd=13.6u \
    --set w_tail=2.6342316u --set w_tail2=5.2684632u \
    --set i_bias=15.2u --set c_c=.43559516p --set r_z=11k > out/trim.jsonl
```

The base TT NMOS and PMOS cards are both numbered 6. A 500 nm length
sits on a printed cut, yet both ±0.025% edits stay on that card under
`ngspice47`. Extending M1 alone increases the follower output by
23.871658 mV per fractional increase at this point. Fresh solves predict
23.871654 mV. Across TT, SS and FF, the base and trimmed designs gave
288 comparisons (16 fields × 3 observations × 6 circuits). The worst
relative discrepancy was 0.33 ppm. These checks share device equations
and DC solver. They establish local consistency for this bias study.

Try `M1.l=500.985n` on the TT sensitivity command. The actual cut
is near 501 nm. The centered stencil reaches card 5 and Mirch reports
`E_SENSITIVITY`. Even at 500 nm the suggested first-order change for
+1% extends past that cut. Rebind candidate designs before ranking them.

### Which slopes survive the cut?

```sh
"$m" sensitivity out/ota/tt-dc.cir M1.l=500.985n --json
"$m" sensitivity out/ota/tt-dc.cir M1.l=500.985n --wrt M1.w --json
"$m" sensitivity out/ota/tt-rise.cir --wrt M1.w --json
"$m" --generic out/ota/tt-rise.cir M1.w=7.992u tran.maxstep=10p
"$m" --generic out/ota/tt-rise.cir M1.w=8.008u tran.maxstep=10p
```

With the default policy, 15 of the 16 geometry fields survive the cut.
JSON reports the M1 length failure in `refused_geometry`. Selecting
`M1.w` directly requires only its own stencil. The TT operating point
at nominal length agreed with all 48 fresh slopes within 0.142 ppm
in a model build based on `47fcc29`.

The original TT rise and fall decks ask for both a peak or trough and
a final in-band entry. For the rise, the peak at 33.926 ns was 1.111110 V
and the final entry was at 40.360 ns. Increasing M1 width locally gave
−8.428 mV/µm and −6.332 ns/µm respectively. Fresh ±0.1% solves capped
at 10 ps gave −8.428 mV/µm and −6.335 ns/µm. Repeating with
`Cc.c` at 0.8 pF and with both fields on the falling edge gave a worst
relative discrepancy below 0.265% over eight slopes. Recheck event
identity after every finite edit, especially near a settling-band touch.

## A GF180 current derivative misses by 42 ppm

Use a typical [GF180 library](../../docs/pdk.md) in a new directory.
The optional ngspice 47 run uses the same unpinned cards and its own
selection and DC solver. Only the GF180 test uses ngspice.

```sh
"$m" pdk init gf180 out/my-io --corner typical --fetch
python3 bench/gradients/bins.py "$m" --gf180 out/my-io --ngspice "$NGSPICE"
python3 bench/gradients/bins.py "$m" --gf180 out/my-io --ngspice "$NGSPICE" --step .0000625
```

The loaded inverter uses two fingers on each device. Total widths of
500 and 1200 nm at L = 500 nm select `nmos_3p3.5` and `pmos_3p3.9`.
At 499.02 nm the NMOS width stencil reaches `nmos_3p3.1` and fails.
At 500 nm, six of eight slopes agree within 1 ppm. Both NMOS
rail-current slopes miss the 10 ppm check and report
`direct_10ppm: false`. For width the result is −130.60245 nA per
fraction versus −130.60791 nA from both solvers. Reducing the perturbation
by 4× leaves the discrepancy.

The NMOS has no path to the rail except through the output. Its
rail-current derivative therefore scales with the ratio of the rail
response to the total restoring conductance. Clamp the output at the
nominal 0.273541797 V and measure both currents. The real 1 Hz
small-signal stamp gives 0.71649030 and −109.092115 µS. Fresh ±10 µV
DC slopes give 0.71652064 and −109.092179 µS. The ratio change predicts
−130.60790 nA per fraction, also within 1 ppm using ±100 µV clamps.

The replay records that prediction separately and checks it against
the fresh slopes. It leaves the original derivatives and failed direct
checks visible. The geometry stencil checks device changes at fixed
bias. It cannot establish that the model's supplied voltage Jacobian
equals a fresh DC difference.
