#!/bin/bash
# Rebuilds build/ with gcov instrumentation, runs the C tier's core and bgen
# groups of tests/gate-steps.sh, and fails when line coverage of src/ (fdlibm
# left out) falls below FLOOR. FLOOR is the coverage the gate's coverage job
# measured, rounded down to a whole percent.
#
# Usage: tests/check-coverage.sh
# Needs gcc or clang with gcov, uv (for gcovr), and what tests/gate-steps.sh
# needs for the C tier. It runs `make clean` first, because objects built
# without instrumentation would count as unexecuted.
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT" || exit 1
FLOOR=95

make clean
# make does not rebuild objects when only CFLAGS change, so leave no instrumented build behind.
trap 'make clean' EXIT
# Apple clang cannot vectorise the `#pragma omp simd` loops once they carry coverage counters,
# and -Werror turns that -Wpass-failed warning into an error. gcc ignores the flag.
export CFLAGS="-O2 -g --coverage -fprofile-update=atomic -Wno-pass-failed"
fail=0
for group in core bgen; do
  GATE_TIER=c GATE_GROUP=$group tests/gate-steps.sh . || fail=1
done
gcov=()
if [ "$(uname -s)" = Darwin ]; then gcov=(--gcov-executable "xcrun llvm-cov gcov"); fi
# Counters that several threads update can read negative; gcovr warns and keeps going.
# Hot loops pass billions of hits, which gcovr would otherwise reject as suspicious.
uv tool run --from gcovr==8.9 gcovr --root . --filter 'src/' --exclude 'src/jcompat/fdlibm/' \
  ${gcov[@]+"${gcov[@]}"} --gcov-ignore-parse-errors=negative_hits.warn \
  --gcov-suspicious-hits-threshold 0 \
  --print-summary --fail-under-line "$FLOOR" build/obj || fail=1
exit $fail
