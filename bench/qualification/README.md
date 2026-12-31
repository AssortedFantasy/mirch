# Electrical release checks

Run `python3 bench/qualification/check.py /absolute/path/to/mirch` on the
unpacked executable. Python's standard library and built-in BSIM4 suffice.
The driver feeds decks on stdin with a temporary working directory, checks
JSON and exit codes, and stays silent on success. It can be copied out of
the checkout. Failure reports the first discrepancy and a replay command.

These are small variants of the [Zepto regressions](../../tests/zepto/README.md)
and [replication checks](../../tests/parser/parallel.py). The original tester
counts reproducing historical errors. Here each check requires the electrical
prediction, including signed source current and charge. One analysis must
also report a known limitation. High-Q coupled noise gives usable output
but marks input referral incomplete at a possible gain null. The
[tail bounds](../../tests/noise/check.py) motivate the finite-band RMS
tolerance. A frequency grid alone misses the resonance.

On the Linux model build at base `7ae62a1`, the command above passed.
The 17-copy RC bank delivered 10.1318658 pC in the sampled interval and
settled in 16.11809565 ns. Capacitor noise was 2.0356861 µV RMS against
2.0356861 µV from equipartition. The BSIM4 ramp drew 2.68083 fC in
agreement with the change in static gate charge. This last comparison
checks the transient against the same model's bias evaluations. A shared
model error can survive it. These probes do not establish model accuracy
against hardware or replace the longer regression suites.

From 0.3.0, the BSIM4 check also compares the transient adjoint's charge
and width derivative to the static gate charges. The [packaging checks](../../packaging/check.py)
exercise a coupled SPEF pair, a die-to-die assembly and sampled noise on
[a 10 MHz track and hold](../../examples/pss/track_hold.cir). The one-sided
sampled density at 10 kHz should approach 2 kT / (C fclk) with increasing
alias count. Check within 2% at 1024 sidebands on each side.

The packaging checks also run
[Ronna 14](../../tests/ronna/README.md) on the installed CLI. This five-stage
ring exercises the BSIM4 gate and body networks at startup. The fifth
and sixth edges must agree with the timing checks on every target.

## Checking a candidate

Use the [unpublished artifacts](../../packaging/maintainers.md) for your
platform. In an empty directory, create a virtual environment and install
the wheel with `python -m pip install --no-index /path/to/mirch.whl` using
its full filename. Check `mirch --version --json` from outside the checkout.
Unset `MIRCH_BIN` and `PYTHONPATH`. The reported solver digest must match
the executable in the matching archive. The archive and wheel file hashes
are separate.

- Run the [historical circuits](replay.md) against that installation.
  Separate expected diagnostics from completed electrical predictions.
- Use the [corpus tool](../corpus/README.md) with a second environment for
  the previous version. For timing, get each installed native executable
  with `python -I -c "import mirch; print(mirch.find_mirch())"`.
- [Compare processors](../../docs/platforms.md) on the same design decisions.
  Also check [isolated reference shifts](../pdk/README.md#does-the-ground-reference-change-the-answer)
  with modules compiled for each host. A matching result on two CPUs can
  still violate charge conservation.

Investigate new crashes, wrong decisions, numerical failures and large
cost or measurement changes. Repeat timed-out cases with smaller batches
and a longer budget. Keep evidence of known limitations with the release.
