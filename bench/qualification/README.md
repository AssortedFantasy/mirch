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
