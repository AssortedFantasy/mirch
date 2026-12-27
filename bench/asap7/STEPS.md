# How many steps does the ASAP7 inverter need?

To screen transistor sizes, start with these two runs after the
[local setup](README.md#run-an-inverter-and-resize-it). Repeat with
`pull_up.nfin=5` on both commands. If the difference between sizes is
comparable to the change under refinement, keep refining or leave the
decision open.

```sh
out/mirch-osdi --osdi out/bsimcmg_107.osdi run out/asap7-tt/inverter.mi \
    --stage-charge step.maxstep=100ps step.rtol=5e-4 step.atol=500nV --explain
out/mirch-osdi --osdi out/bsimcmg_107.osdi run out/asap7-tt/inverter.mi \
    --stage-charge step.maxstep=10ps step.rtol=1e-4 step.atol=100nV --explain
```

Both commands keep the same 5 ns experiment, source edges and device
models. The wider step cap mainly helps on quiet stretches. The relaxed
voltage tolerances do more of the work around transitions. The opt-in
[charge method](../../tests/stage_charge/README.md) uses both accepted
SDIRK stages for a full-window supply integral. Asking for a current
sample also enables that branch's ordinary interpolation check.

## What set the step size?

On `dad842c` a diagnostic build recorded the largest scaled error in
each accepted step of the three-fin starter. Steps at the explicit cap
went into their own group. Of 6,239 steps, 2,730 were limited by input
source current, 1,522 by supply current and 1,075 by internal drain
voltages. Another 912 hit the 5 ps cap. The [mixed BSIM4 and CMG
buffer](../../tests/mi_device/buffer.mi) showed the same issue with a
different supply. Its fin rail current set 7,854 of 14,597 steps.

The starter never asks for a sample of either current. Voltage-source
currents include a charge derivative and can jump when a ramp starts.
Their instantaneous interpolation can be much harder than integrating
the supplied charge. Simply dropping the current tests left a 340 ppm
charge discrepancy on the starter with a 100 ps cap and default tolerances,
compared with a tighter stage integral. The stage weights account for
displacement over each accepted interval. The solver still checks the
conduction current and every endpoint balance. A large constant capacitor
charge can otherwise hide a small load, as the
[sinusoidal regression](../../tests/stage_charge/check.py) shows.

## Step count and observed error

These are medians of three fresh processes per setting on `2604eb4`,
using the combined model build with GCC 13, C++20 and `-O3`, on a shared
Linux x86-64 host. Time includes generating and writing the checked deck,
loading the local model and library, solving and consuming JSON. The PDK
and module are already installed. External reference solves and extra
waveform probes run outside the timer. Times are indicative and include
process launch. No competing simulator was timed.

| 5 ns starter | Step cap | rtol | atol | Accepted | Rejected | Median ms |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Generic default | 5 ps | 1e-5 | 10 nV | 6,239 | 35 | 141.42 |
| Stage charge, default controls | 5 ps | 1e-5 | 10 nV | 4,437 | 17 | 97.76 |
| Generic, wider cap | 100 ps | 1e-5 | 10 nV | 5,382 | 37 | 135.64 |
| Stage charge, wider cap | 100 ps | 1e-5 | 10 nV | 3,582 | 19 | 87.16 |
| Generic screen | 100 ps | 5e-4 | 500 nV | 771 | 24 | 21.28 |
| Stage charge screen | 100 ps | 5e-4 | 500 nV | 555 | 24 | 15.52 |
| Stage charge refinement | 10 ps | 1e-4 | 100 nV | 1,577 | 22 | 35.21 |

The [replay](steps.py) checks the three-fin TT RVT starter and five-fin
PMOS edit, plus TT LVT and SS SRAM-flavor inverters with 10 ps ramps and
1 fF loads. These last two run for 120 ps with caps of 0.2 ps by default,
2 ps for screening and 0.5 ps for refinement. The stage charge screen took
595, 594 and 502 steps for the resized, LVT and SRAM-flavor cases.

Worst absolute differences across the four cases and both fine external
references, rounded up, were as follows. The fixed samples check the
two edges every 2 ps for 200 ps each in the starter and edit, and
every 1 ps through the interior of the 120 ps cases.

| Setting | Crossing | Supply charge | Output at fixed samples |
| --- | ---: | ---: | ---: |
| Generic default | 0.046 fs | 0.063 aC | 5.1 µV |
| Stage charge, default controls | 0.049 fs | 0.011 aC | 6.8 µV |
| Generic screen | 0.264 fs | 0.460 aC | 65.2 µV |
| Stage charge screen | 0.786 fs | 0.017 aC | 251 µV |
| Stage charge refinement | 0.172 fs | 0.013 aC | 38.6 µV |

The charge screen improves the supply integral but sacrifices some
waveform accuracy. These sampled differences cannot bound errors between
probes. The screen serves as a first look. The script applies the
[reference budgets](check.py) of 100 fs, 5 aC and 0.5 mV to each
crossing, signed charge, peak and trough. It also checks 0.5 mV at
each fixed sample. Each reference must agree across its two step caps
within one fifth of the budgets. The same refinement check applies to
the two tighter Mirch settings. The finest uses rtol 2e-6, atol 2 nV,
and a 0.5 ps cap on the long cases or 0.1 ps on the short ones.

```sh
python3 bench/asap7/steps.py out/asap7 out/mirch-models out/bsimcmg_107.osdi \
    "$NGSPICE" "$XYCE" --repeat 3 --report > out/asap7-steps.jsonl
```

The report includes solver, module and input hashes, full results, costs,
fixed samples and deviations. Linux `wait4` high-water marks can include
the Python launcher's inherited memory. They reached 55,892 KiB here.
Separate GNU time checks from a shell gave 7,936 KiB for the generic
starter and 7,680 KiB for its stage charge screen.

**A failed setting is reproducible.** Add `--case sram --loose` to the
command. At rtol 1e-3 and atol 1 µV the stage charge solve finished in
363 steps, with less than 1 fs crossing discrepancy. Its output missed
one sampled voltage by 523 µV. The checker fails that run against the
same 500 µV limit. This prompted the tighter screening controls above.
