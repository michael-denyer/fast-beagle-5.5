#!/bin/bash
# Builds build/beagle and the BGEN unit tests under AddressSanitizer and
# UndefinedBehaviorSanitizer, in build/san so the normal build is untouched,
# then runs every oracle case as VCF only, with bgen=plink2 and with
# bgen=phased. Every run must exit 0 with the oracle hash and no sanitizer
# report. On Linux LeakSanitizer also runs; it does not support macOS arm64.
# tests/check-tsan.sh runs ThreadSanitizer. Output refusal checks also run
# with leak detection off: util_exit leaves memory allocated by design.
#
# Usage: tests/check-sanitizers.sh
# NTHREADS overrides the thread counts tried (default "1 2").
# CASES restricts the run to the named cases (default all).
# SAN_JOBS sets how many runs go at once (default the CPU count): the runs at
# 1 and 2 threads leave cores idle otherwise.
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
# shellcheck source=cases.sh
source "$ROOT/tests/cases.sh"
SAN="$ROOT/build/san"

mkdir -p "$SAN"
rsync -a --delete --exclude build "$ROOT/Makefile" "$ROOT/java" "$ROOT/src" "$ROOT/third_party" "$ROOT/tests" "$SAN/"
SAN_CFLAGS=${SAN_CFLAGS:-"-O1 -g -fno-omit-frame-pointer -fsanitize=address,undefined,float-cast-overflow -fno-sanitize-recover=all"}
# clang cannot vectorise a `#pragma omp simd` loop that holds
# UndefinedBehaviorSanitizer checks, and reports that as -Wpass-failed, which
# -Werror turns into an error. The normal build keeps that error.
SAN_CFLAGS="$SAN_CFLAGS -Wno-pass-failed"
# make does not rebuild objects when only CFLAGS change.
make -C "$SAN" clean > /dev/null
make -C "$SAN" CFLAGS="$SAN_CFLAGS" build/beagle check-bgen-unit check-records check-tracker check-markers check-line-reader check-block-reader check-gt-rec check-sliding-window check-hmm-updater check-state-probs check-pbwt-neighbors check-pbwt-storage check-security build/security/refusals_test build/output/bgen_files_fixture \
  > "$SAN/make.log" 2>&1 || { echo "FAIL sanitizer build or BGEN unit test ($SAN/make.log)"; exit 1; }
echo "PASS sanitizer build and BGEN unit tests"

leaks=0
[ "$(uname -s)" = Linux ] && leaks=1
# Reports go to the run's stderr, which is kept in its log.
export ASAN_OPTIONS="detect_leaks=$leaks"
export UBSAN_OPTIONS="print_stacktrace=1"
REPORT='runtime error:|ERROR: (Address|Leak|UndefinedBehavior)Sanitizer'
OUT=$(mktemp -d)
trap 'rm -rf "$OUT"' EXIT

plan=$(case_plan "$ROOT/tests/oracle-cases.txt") || exit 1
fail=0
if ASAN_OPTIONS=detect_leaks=0 "$SAN/build/security/refusals_test"; then
  echo "PASS sanitizer security refusals"
else
  echo "FAIL sanitizer security refusals"; fail=1
fi
if ASAN_OPTIONS=detect_leaks=0 python3 "$ROOT/tests/check_bgen_files.py" "$SAN/build/output/bgen_files_fixture"; then
  echo "PASS sanitizer BGEN partial-file cleanup"
else
  echo "FAIL sanitizer BGEN partial-file cleanup"; fail=1
fi
if ASAN_OPTIONS=detect_leaks=0 python3 "$ROOT/tests/check_output_failures.py" "$SAN/build/beagle"; then
  echo "PASS sanitizer output refusals"
else
  echo "FAIL sanitizer output refusals"; fail=1
fi
# The runs, one per line: name expect tags nthreads mode args...
runs() {
  while read -r name expect tags args; do
    for t in ${NTHREADS:-1 2}; do
      for mode in vcf plink2 phased; do
        [ "$mode" = plink2 ] && has_tag "$tags" nonautosome && continue
        [ "$mode" = phased ] && has_tag "$tags" nonfinite && continue
        echo "$name $expect $tags $t $mode $args"
      done
    done
  done <<< "$plan"
}
# One run: prints its PASS or FAIL lines and returns 1 on FAIL. xargs runs it
# in a child bash, so it and what it calls are exported below.
# shellcheck disable=SC2329  # runs through xargs
run() {  # name expect tags nthreads mode args...
  local name=$1 expect=$2 t=$4 mode=$5 out bgen=() ok; shift 5
  out="$OUT/$name.t$t.$mode"
  [ "$mode" = vcf ] || bgen=(bgen="$mode")
  case_verdict "$expect" "$*" "$out" "$t" "$SAN/build/beagle" ${bgen[@]+"${bgen[@]}"}
  ok=$?
  if grep -Eq "$REPORT" "$out.run.log"; then
    echo "FAIL $name nthreads=$t $mode: sanitizer report"; grep -E -A12 "$REPORT" "$out.run.log" | head -40; return 1
  elif [ "$ok" -eq 0 ]; then
    echo "PASS $name nthreads=$t $mode"
  else
    echo "FAIL $name nthreads=$t $mode $VERDICT"; tail -5 "$out.run.log"; return 1
  fi
}
export -f run case_verdict case_run vcf_hash want_hash thread_dependent
export OUT SAN REPORT DATA SEED SHA
runs > "$OUT/runs" || exit 1
[ -s "$OUT/runs" ] || { echo "FAIL empty sanitizer plan"; exit 1; }
# Each run's lines go to its own file, printed in table order once every run ends.
# Each run also writes its exit status to a file, so a run that never started,
# or whose shell died, has none.
# shellcheck disable=SC2016  # the child bash expands the variables
xargs -P "${SAN_JOBS:-$(getconf _NPROCESSORS_ONLN)}" -L1 \
  bash -c 'run "$@" > "$OUT/$1.t$4.$5.lines" 2>&1; echo $? > "$OUT/$1.t$4.$5.status"' _ < "$OUT/runs" \
  || { echo "FAIL sanitizer runs: xargs exited $?"; fail=1; }
while read -r name _ _ t mode _; do
  out="$OUT/$name.t$t.$mode"
  [ ! -e "$out.lines" ] || cat "$out.lines"
  if [ ! -e "$out.status" ]; then
    echo "FAIL $name nthreads=$t $mode: the run did not finish"; fail=1
  elif [ "$(cat "$out.status")" != 0 ]; then
    fail=1
  fi
done < "$OUT/runs"

[ $leaks -eq 1 ] && echo "leak checking on" || echo "leak checking off (not supported on $(uname -s) $(uname -m))"
exit $fail
