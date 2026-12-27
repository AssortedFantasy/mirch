# A whole SRAM column over continuous corners

Can a precharged SRAM read disturb the stored bit? The [six-transistor
deck](../../tests/charge/read.cir) uses the synthetic level 1 devices of
the [SRAM study](../../docs/research/sram.md). Bitlines float after
initialization. The cell starts low on q and high on qb. Use the
[charge and invariant checker](../../lab/charge/README.md) to cover a
continuum of initial states and input histories.

```sh
python3 lab/charge/prove.py tests/charge/read.cir q --at-most .182 --box \
  --cap-tol .3 --kp-tol .15 --vto-tol .02 --initial q=0:.05 \
  --initial qb=.95:1 --initial bl=0:1 --initial blb=.95:1 --details
```

The proof gives **q ≤ 0.181757412 V and qb ≥ 0.95 V** for arbitrarily
long operation. The wordline may follow any waveform in [0,1] V.
Each of six devices can vary independently by ±15% in KP and ±20 mV
in threshold. Each of four capacitors varies independently by ±30%.
With the four initial intervals, the box covers 20 independent
dimensions, including all 1,048,576 endpoint combinations and the interior.

At the upper face q = x, the weakest pull-down supplies at least
340 µA/V² × x × (0.95 V − 0.32 V − x/2). The strongest access
device supplies at most 115 µA/V² × (1 V − 0.28 V − x)².
At the certified face the pull-down wins. The local pull-up and the
complementary pull-down stay off. Each other face must pass too.
A generic nominal transient peaks near 0.12845 V.

Add `--set Mpd.w=.5u` to weaken the 4 µm pull-down. The independent
transfer witness forces q above 0.182 V by 1.042 ns in the nominal case.
Run `out/mirch --generic tests/charge/read.cir Mpd.w=.5u` to see the
complete trajectory's consequences. The stored bit flips by the end
of the 10 ns simulation. The proof only establishes the guard violation.

## From one template to arbitrary row counts

```sh
python3 bench/charge/array.py --rows 1024
python3 bench/charge/array.py --rows 2 --repeat
```

The [generator](array.py) gives row zero a free wordline and holds every
other wordline at zero. Both internal nodes of every disabled cell can
start anywhere in [0,1] V, even at noncomplementary values. Each explicit
row adds six devices, two storage nodes, two initial conditions and
fourteen independent device and capacitor parameters. With 1,024 rows,
**16,388 continuous dimensions** are covered in the same voltage proof.
No state samples are enumerated.

The second command uses `--repeat-at bl,blb` on the two-row template.
Consider **any positive finite number of copies**. Identify the named
dynamic nodes across all copies. Each shared node has one common initial
voltage. Keep all other state private. Each copy may independently choose
its internal initial conditions, process values and ideal source
histories from the stated ranges. At every face of a private coordinate
the local proof is unchanged. At a shared face every copy contributes
inward or tangent net current. Summing preserves that sign for any
positive total port capacitance. This establishes the box for every
copy, including simultaneous reads of the same stored bit. It also
explains why a good single-copy charge bound alone cannot justify
replication. Connecting more cold stores can increase charge sharing.

This statement assumes the template's rail clamps, compatible initial
bitline ranges and zero gate coupling. A second active cell storing
the opposite bit, a write driver, supply impedance or added mutual
capacitance changes the premises. Supply the changed circuit for a new
check. Results here concern the stated model and exclude process signoff.

## Scale probe

With proof revision `71f94de` and the integration binary below on Linux
x86-64, one 1,024-row run took 0.550 s and 54,272 KiB peak child RSS.
One two-row repeated-template run took 0.0385 s and 19,712 KiB. These
are different engineering questions. Each clock includes flat deck
generation, Python prover startup, Mirch inspection, verification and
JSON decoding. The outer script startup, checks and hashing are outside
the clock. No cache controls or competitor timings apply to these
single-run observations. The script emits all hashes for replay.

- Mirch binary SHA-256 `e27899cda1ea992d682cf441f43dc50a48c3ccd8e9195c9a404a44265d5c1f49`
- Explicit deck SHA-256 `5f4422351a3868cb12ebaa52294601a99741ebfc0a15a305e66030002da1dad1`
- Two-row deck SHA-256 `1419851258f1307eb1e9cba6cfcbf47b467b836f1b2334f4d510bc7d9afef6ec`
