#!/bin/sh
# Public, offline checks. Run from a fresh checkout with no optional models.
set -eu
cd "$(dirname "$0")/.."
unset PYTHONOPTIMIZE
mkdir -p out/ci

check() {
    log=out/ci/$1.log
    phase=$1
    shift
    start=$(date +%s)
    "$@" >"$log" 2>&1 || {
        status=$?
        python3 tools/diagnostics.py "$log" || tail -n 4 "$log" >&2
        printf '\nFailed (%s) · replay from repo root · %s\nLog · %s\n' "$status" "$*" "$log" >&2
        exit "$status"
    }
    if [ "${MIRCH_CI_TIMINGS:-0}" = 1 ]; then
        printf '%-12s %ds\n' "$phase" "$(( $(date +%s) - start ))"
    fi
}

check core make -s -j4 check
check guide python3 tools/test_guide.py
check references python3 tools/references_test.py
check paths python3 bench/test_refpaths.py
check anchors python3 bench/linear/check.py --anchors
check runner python3 tools/test_runner.py
check challenge python3 tools/test_challenge.py
check verifier python3 bench/verify/check.py
check audit python3 bench/verify/audit.py all --candidate out/mirch \
    --moving-cap --sat-inductor --repeats 1 --report out/ci/verify.json
check ac python3 bench/verify/weak_ac.py out/mirch --sensor --report out/ci/ac.json
check sharing python3 bench/verify/sharing.py out/mirch --report out/ci/sharing.json
check zero python3 bench/verify/sharing.py out/mirch --zero-start --report out/ci/zero.json
