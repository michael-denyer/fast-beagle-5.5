#!/bin/bash
# Run a Beagle implementation on every case in tests/oracle-cases.txt and
# compare its output to the recorded hash.
#
# Usage: tests/check-oracle.sh <command...>
#   tests/check-oracle.sh java -ea -jar data/beagle.27Feb25.75f.jar
#   tests/check-oracle.sh java -ea -cp build/classes main.Main
#   tests/check-oracle.sh build/beagle            (the C binary, once it exists)
# NTHREADS overrides the thread counts tried (default "1 2 18").
# CASES restricts the run to the named cases (default all).
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=cases.sh
source "$ROOT/tests/cases.sh"
OUT=$(mktemp -d)
trap 'rm -rf "$OUT"' EXIT

plan=$(case_plan "$ROOT/tests/oracle-cases.txt") || exit 1
fail=0 runs=0
while read -r name expect _ args; do
  for t in ${NTHREADS:-1 2 18}; do
    runs=$((runs + 1))
    out="$OUT/$name.t$t"
    if case_verdict "$expect" "$args" "$out" "$t" "$@"; then
      echo "PASS $name nthreads=$t $VERDICT"
    else
      echo "FAIL $name nthreads=$t $VERDICT"; tail -5 "$out.run.log"; fail=1
    fi
  done
done <<< "$plan"
[ "$runs" -gt 0 ] || { echo "FAIL no oracle runs"; exit 1; }
exit $fail
