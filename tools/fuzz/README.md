# Public circuit comparisons

From the repository root, build Mirch and run

```sh
python3 -m tools.fuzz --mirch out/mirch
```

Success is silent. The runner checks every requested measurement, including
units, finite values and status. A missing result, solver failure, timeout or
numerical mismatch makes the exit status nonzero. The five small decks, including the [high-voltage island](repro/bug1_dc_disconnected_highv_island.cir),
come from the independent circuit search at `dcd3576`. Each DC and harmonic
balance deck has a simpler control. All predictions are independent of Mirch.

| Change | Quantity | Predicted | Mirch at `ddd5f11` |
| --- | --- | ---: | --- |
| Add a separate 500 V divider | v(a) | −0.6748887634 V | E_CONVERGENCE |
| Split a 1 kΩ feed into 569.51 and 430.49 Ω | v(a) | 0.8337651214 V | E_CONVERGENCE |
| Raise the local reference by 100 V | v(a,g) | −0.7475271484 V | E_DEVICE |
| Switch an NPN at 150 °C | Collector voltage at 112 ns | 2.025513 V | 2.02551313 V |
| Multiply MOS kp by 100 | DC source current | −0.3889783330 A | E_HB_NEWTON |

The four controls passed at that revision. The three DC checks bisect the
monotone diode load line to within floating-point resolution using the
300.15 K model with exact SI constants. The voltage budget is 10 nV. For
the MOS test, a stiff drain and gate fix the entire waveform. Integrating
the square-law current over the conducting arc gives the signed DC current
and peak first harmonic magnitude. Their error budgets scale with kp.
The integral tests both the solve and the sampling of a clipped waveform.

The BJT failure on the earlier snapshot stalled around 111.408 ns. This
deck adds a 50,000-step cap, two in-pulse observations and supply charge
to the original end-voltage check. At `ddd5f11` the run accepted 6,986
steps. The reference uses ngspice-47 with a 5 ps cap, repeated at 2 ps.
They agree to the printed precision shown in [oracles.py](oracles.py).
The 20 µV switching, 2 µV endpoint and 20 fC charge budgets allow for
adaptive stepping and rounded reference values. These samples do not
bound waveform error between observations.

To regenerate the BJT reference, run the following with ngspice-47
on the search path and repeat with `step=2p`.

```sh
step=5p
{
    echo 'NPN collector voltage'
    sed '/^\.tran/,$d' tools/fuzz/repro/bug4_bipolar_150c_1ulp_hang.cir
    echo '.option reltol=1e-7 abstol=1e-14 vntol=1e-9'
    echo ".tran $step 300n 0 $step"
    cat <<'SPICE'
.control
run
set numdgt=16
meas tran vend find v(out) at=300n
meas tran von find v(out) at=100n
meas tran vfall find v(out) at=112n
meas tran qcc integ i(Vcc) from=0 to=300n
print vend von vfall qcc
quit
.endc
.end
SPICE
} | ngspice-47 -n -b
```

## Generate and shrink new DC cases

```sh
python3 -m unittest tools.fuzz.test_campaign
python3 -m tools.fuzz.campaign --mirch out/mirch --seed 0 --count 2000
python3 -m tools.fuzz.campaign --seed 3 --reduce >out/reduced.cir
```

Every seed creates a connected resistor mesh, optionally terminated in
a diode or an antiparallel pair. Internal nodes, bridges, parallel arms,
bias polarity, diode parameters and resistances vary. Some variants lift
the circuit reference, add an independent divider, split resistors or
shuffle cards. Scaling every mesh resistance by K and dividing diode IS
by K preserves the voltage and divides supply current by K.

The control removes internal resistor nodes one at a time. Eliminating
a node with incident conductances `g_i` adds `g_i g_j / sum(g)` between
each pair of neighbors. The final three-node mesh includes a supply bypass
that must count toward source current. Bisection gives the diode voltage.
Both decks must match this prediction within 10 nV and the source current
within 10 pA plus the current corresponding to a 10 nV drop across the
reduced supply conductances.

Each run prints one example per failure category and counts to stderr.
Use the reported seed with `--reduce` to emit one failing deck on stdout.
It removes groups of rewrites and eliminates internal nodes while retaining
the same failure code or measurement mismatch. It stops when no single
remaining edit can be removed. A failure in the control is reported first.
A passing seed emits nothing. The reducer preserves the electrical question,
although the same diagnostic can have several underlying causes.

On `ddd5f11` the first 2,000 seeds produced 83 control failures and
894 variant failures (620 E_CONVERGENCE, 274 E_DEVICE). Every successful solve
matched both targets. Seed 3 reduces to a −1 kV reference shift alone.
This deliberately stresses solvability at extreme bias. The ideal diode
has no breakdown law, so these are model checks outside typical device use.
