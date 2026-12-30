# Can the emitted channel reproduce the original circuit?

Use the [opt-in replay](../channels.py) with the core build.

```sh
python3 tests/consolidated/channels.py out/mirch --jobs 1
python3 tests/consolidated/channels.py out/mirch --case 3 --case 11
```

Cases 1–8 come from category 06 of the consolidated archive against
`e0ede08`. Cases 9–11 are the two-, four- and six-port stars from 07.05.
The replay keeps the original circuits and regenerates Touchstone data.
Case 1 uses the archived 120 logarithmic samples from 50 MHz to 1 GHz
plus the DC reflections of 2 Ω and 3 Ω resistors. The other cases use
their deck grids and `--dc extrapolate`. All references are 50 Ω.
The archive script also passed dotted case labels as `--name` for cases
2–8. Native subcircuits reserve dots for hierarchy. Here the valid name
`holdout` lets those fits reach circuit simulation.

* Require the reported gain bound and the original 0.02 or 0.03 absolute
  complex S error limits on the input data. Load the actual include file
  and compare every reflection and transmission to a new solve of the
  source circuit halfway between each adjacent pair of frequencies.
* Independently compute the crystal ladder by multiplying chain matrices
  and the stars by reducing each driven arm to a Thévenin source at the
  hub. These controls check the source solves within 10⁻¹⁰. The remaining
  AC comparisons share Mirch's port solver.
* At DC, short inductors and open capacitors. Terminate every port of the
  emitted model and drive one at a time with 2 V through 50 Ω. The voltage
  at the driven port minus 1 V gives reflection. The other port voltages
  give transmission.
  Compare all 42 operating points to both the resistive prediction and the
  reported DC matrix.

The first replay with shared states checked 18,760 complex entries across
1,403 midpoint solves and 204 DC entries. The crystal had the largest
error of 1.49 × 10⁻⁸ at both DC and the new frequencies. The other cases
stayed below 2 × 10⁻¹³. The 2 × 10⁻⁷ regression limit allows 10⁻⁷ for
recovery and 10⁻⁷ for reported gain reduction. Case 1 keeps a 10⁻¹² DC
limit for the rounded input. These are checks on specific synthetic
networks. An arbitrary finite band need not determine DC or reveal a
resonance between samples.

Each row times the `channel` command separately from the full replay,
which includes extraction, fitting and controls. Timing has no pass
threshold. Use one job to compare port counts.
