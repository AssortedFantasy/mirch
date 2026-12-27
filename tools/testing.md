# Focused checks

Choose the smallest check that can falsify the change. Run `make check` for
integration. Both paths build with GNU Make. Unit tests also use GNU ar for
thin archives. The focused runner uses Python 3.10+ with no extra packages.

```sh
python3 tools/test.py --list
python3 tools/test.py unit/feed
python3 tools/test.py smoke/alias
python3 tools/test.py feed gradients/digital
python3 tools/test.py --time tests/logic/session.py
```

An exact ID or driver path runs one check. A component such as `feed` selects
its unit and CLI checks. `smoke` runs all groups in `tests/check.py` together.
The runner deduplicates selections and asks Make for the required binaries
once, using up to four build jobs by default. Override with `-j N`.
Each selected check runs again, even after a pass.

Success is silent. The first failure stops the run, prints a short diagnostic
and a replay command, and keeps the complete output in `out/tests/`.
Use `--time` for elapsed seconds per command and `--plan` to inspect the
commands without building or running them.

## Select from edits

```sh
python3 tools/test.py --plan --changed
python3 tools/test.py --changed
python3 tools/test.py --since HEAD^
```

A new fork or shallow checkout may have only one commit. Use `--changed`
or explicit check IDs if `HEAD^` is unavailable.

`--changed` compares the working tree with HEAD, including staged changes
and new, unignored files. `--since REV` changes the baseline. For example,
editing `tests/logic/session.py` selects `cli/logic/session`. Editing
`src/feed.cpp` selects `unit/feed`, `cli/feed`, `bench/cell` and
`gradients/digital`. These are first-pass heuristics. Inspect the plan and
add explicit IDs for other consumers. Both modes check file metadata
after building and testing and report concurrent edits as failures.

A shared header such as `src/mirch.hpp`, a deletion, or an unmapped file
stops automatic selection with a suggested broader check. Run affected
optional suites separately, including `make check-bsim4` or `make check-osdi`
when relevant. Make relies on timestamps. Use `--rebuild` for focused
checks or `make -B check` after changing compilers, flags or build rules.

## Cost of an edit

Measured on Linux with default compiler flags, revision `a1a55b3` plus
`d738ede` and `c49dfc1`. Wall time includes command startup and result
consumption. Focused rows are medians of three warm runs. The full run
is one warm sample. These cover different checks.

| Command | Wall time |
| --- | ---: |
| `python3 tools/test.py -j6 smoke/alias` | 0.12 s |
| `python3 tools/test.py -j6 feed` | 0.12 s |
| `python3 tools/test.py -j6 feed bench/cell gradients/digital` | 1.08 s |
| `make -s -j6 check` | 9.65 s |

To isolate build cost, warm `make -s -j6 unit` and time
`make -s -j6 -W src/feed.cpp unit`. This simulates one edit without
touching the source. For the same 20 unit checks, separating driver
compilation from linking and extracting only referenced objects reduced
one run from 8.05 to 1.83 seconds wall and 34.89 to 3.26 seconds CPU.
Unit binaries shrank from 1,018 to 141 MiB, plus 32 MiB of driver objects
and a 124 KiB index. A clean build still compiles all solver objects.

## Add a check

Put a driver in `tests/NAME/check.cpp` or `tests/NAME/check.py`. Python
drivers receive `out/mirch` as their first argument. Both the runner and
Make discover these paths and the extra Python drivers in
`CLI_EXTRA` in the [Makefile](../Makefile). Check the plan with
`python3 tools/test.py --plan NAME`. Add special commands or relationships
in [the runner](test.py) only when needed. Run `python3 tools/test.py tool/runner`
to verify discovery, replay, failure capture and stale-run detection.
