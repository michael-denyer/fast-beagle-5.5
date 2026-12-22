#!/bin/bash
# Model-checks the TLA+ specs in tla/ with everystate, a TLC-compatible model
# checker, over a matrix of constants. docs/testing.md says what each spec
# models. Each run checks the spec's invariants, no deadlock, and its liveness
# properties. Downloads this platform's everystate EVERYSTATE_VERSION into data/,
# checked against its sha256.
#
# A spec with a tla/<Spec>.matrix also runs that matrix's witness runs, each
# of which must reach the state its reach line names. With TLA_MUTATIONS=1 it
# also checks that the runs catch every bug in tla/<Spec>.mutations. Both use
# the runners of agent-formal-verify at FORMAL_VERIFY_COMMIT, which needs git
# and Python 3.9 or later and is fetched into data/.
#
# Usage: [TLA_MUTATIONS=1] tests/check-tla.sh [Spec ...]   (default: every spec in SPECS)
# shellcheck disable=SC2329  # the function named after each spec is called through SPECS
set -uo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
SPECS=(ParallelOrdered BlockReader SlidingWindow FatalExit BgenCleanup OutputPublish OutputCleanup VcfIt LineReader Bref3It RefSeqGroup WindowChain VcfIndex BgenWriter PhasingSchedule ClusterLifecycle HmmPass CompHapTracker)
[ $# -gt 0 ] || set -- "${SPECS[@]}"
for spec in "$@"; do
  known=0
  for s in "${SPECS[@]}"; do [ "$s" != "$spec" ] || known=1; done
  [ $known = 1 ] || { echo "FAIL unknown spec $spec"; exit 1; }
done
EVERYSTATE_VERSION=v0.4.13
case "$(uname -s)-$(uname -m)" in
  Darwin-arm64) ES_ASSET=darwin-arm64 ES_SHA256=007c7ecf51531580a227f0f8521ed36103b04bd64941be615057389d8305fb40 ;;
  Darwin-x86_64) ES_ASSET=darwin-x64 ES_SHA256=e6eea418ad3e926ff9e45f1d95915716656205ae026ac507a4f1b4ed2110d7d9 ;;
  Linux-aarch64) ES_ASSET=linux-arm64 ES_SHA256=932de13ec3686c40b46abca388408d61f9de7dba7a893144565ea3f658e16231 ;;
  Linux-x86_64) ES_ASSET=linux-x64 ES_SHA256=5eed54097e679e41b8e669b2b701eaf6c9b56167fd51589d611f8330968f9691 ;;
  *) echo "FAIL everystate $EVERYSTATE_VERSION has no build for $(uname -s) $(uname -m)"; exit 1 ;;
esac
TARBALL="$ROOT/data/everystate-$EVERYSTATE_VERSION-$ES_ASSET.tar.gz"
SHA=$(command -v sha256sum || echo "shasum -a 256")

mkdir -p "$ROOT/data"
if [ ! -f "$TARBALL" ]; then
  curl -LSf -o "$TARBALL.part" "https://github.com/mattzcarey/everystate/releases/download/$EVERYSTATE_VERSION/everystate-$ES_ASSET.tar.gz" \
    || { echo "FAIL download everystate $EVERYSTATE_VERSION $ES_ASSET"; exit 1; }
  got=$($SHA "$TARBALL.part" | cut -d' ' -f1)
  [ "$got" = "$ES_SHA256" ] || { echo "FAIL $TARBALL.part has sha256 $got, want $ES_SHA256"; exit 1; }
  mv "$TARBALL.part" "$TARBALL"
fi
got=$($SHA "$TARBALL" | cut -d' ' -f1)
[ "$got" = "$ES_SHA256" ] || { echo "FAIL $TARBALL has sha256 $got, want $ES_SHA256"; exit 1; }

OUT=$(mktemp -d)
trap 'rm -rf "$OUT"' EXIT
mkdir "$OUT/bin"
tar -xzf "$TARBALL" -C "$OUT/bin" everystate || { echo "FAIL unpack $TARBALL"; exit 1; }
ES="$OUT/bin/everystate"
fail=0

# check <Spec> <label> <invariants> <properties> <<< "<constant assignments>":
# one everystate run of tla/<Spec>.tla.
check() {
  local spec=$1 label=$2
  { echo "CONSTANTS"; cat; echo "SPECIFICATION Spec"; echo "INVARIANTS $3"; echo "PROPERTIES $4"; } > "$OUT/MC.cfg"
  cp "$ROOT/tla/$spec.tla" "$OUT/"
  if "$ES" -workers 4 -config "$OUT/MC.cfg" "$OUT/$spec.tla" > "$OUT/everystate.log" 2>&1 \
      && grep -q "No error has been found" "$OUT/everystate.log"; then
    echo "PASS $spec $label $(sed -n 's/.* \([0-9,]*\) distinct states found, 0 states left on queue.*/\1/p' "$OUT/everystate.log" | tail -1) distinct states found"
  else
    echo "FAIL $spec $label: $(grep -m1 "^Error:" "$OUT/everystate.log")"; grep -v "^\s*$" "$OUT/everystate.log" | tail -60; fail=1
  fi
}

# agent-formal-verify v0.4.32.
FORMAL_VERIFY_COMMIT=88195a9bf732ccbe23d095c2a6ae5233a519ab5e

# formal_verify_scripts: prints the runners' directory, fetching the pinned
# commit into data/ when it is not there.
formal_verify_scripts() {
  local dir="$ROOT/data/agent-formal-verify-$FORMAL_VERIFY_COMMIT"
  if [ "$(git -C "$dir" rev-parse HEAD 2> /dev/null)" != "$FORMAL_VERIFY_COMMIT" ]; then
    rm -rf "$dir" "$dir.part"
    git init "$dir.part" >&2 \
      && git -C "$dir.part" fetch --depth 1 https://github.com/michael-denyer/agent-formal-verify "$FORMAL_VERIFY_COMMIT" \
      && git -C "$dir.part" -c advice.detachedHead=false checkout FETCH_HEAD \
      && [ "$(git -C "$dir.part" rev-parse HEAD)" = "$FORMAL_VERIFY_COMMIT" ] \
      && mv "$dir.part" "$dir" || return 1
  fi
  echo "$dir/skills/formal-verify/scripts"
}

# matrix_checks <Spec>: the witness runs of tla/<Spec>.matrix and, with
# TLA_MUTATIONS=1, the mutations in tla/<Spec>.mutations.
matrix_checks() {
  local spec=$1 scripts
  scripts=$(formal_verify_scripts) || { echo "FAIL fetch agent-formal-verify $FORMAL_VERIFY_COMMIT"; fail=1; return; }
  TLC_ENGINE=everystate EVERYSTATE="$ES" bash "$scripts/tlc-matrix.sh" "$ROOT/tla/$spec.matrix" witness || fail=1
  if [ "${TLA_MUTATIONS:-}" = 1 ]; then
    TLC_ENGINE=everystate EVERYSTATE="$ES" python3 "$scripts/mutate.py" "$ROOT/tla/$spec.mutations" || fail=1
  fi
}

# worker_set <n>: w1,...,w<n>
worker_set() {
  seq -f "w%g" 1 "$1" | paste -sd, -
}

ParallelOrdered() {
  # workers items window
  for model in "1 3 1" "2 4 1" "2 5 2" "3 5 2" "3 6 3" "2 3 5" "3 8 3" "4 7 2"; do
    read -r nw ni win <<< "$model"
    check ParallelOrdered "workers=$nw items=$ni window=$win" \
      "TypeOK WindowBound NoOverwrite ConsumesOwnItem InOrder" "Terminates AllConsumed" <<EOF
  Workers = {$(worker_set "$nw")}
  NItems = $ni
  Window = $win
EOF
  done
}

BlockReader() {
  local invariants="TypeOK SlotsPartition ReaderSlotExclusive InOrder FailureInOrder"
  # The code has BLOCK_READER_SLOTS = 4; Slots = 1 is the boundary where a
  # missing broadcast stalls the pipeline.
  for slots in 1 2 3 4; do
    for nb in 0 1 3 5; do
      check BlockReader "slots=$slots batches=$nb close=any" \
        "$invariants" "CloseTerminates WaitEnds Progress" <<EOF
  Slots = $slots
  NBatches = $nb
  MayClose = TRUE
EOF
      check BlockReader "slots=$slots batches=$nb close=never" \
        "$invariants" "WaitEnds SeesSentinel" <<EOF
  Slots = $slots
  NBatches = $nb
  MayClose = FALSE
EOF
    done
  done
}

SlidingWindow() {
  # windows failat
  for model in "1 {}" "1 {1}" "2 {}" "2 {1,2}" "3 {}" "3 {1,2,3}" "4 {}" "4 {1,2,3,4}" "4 {3}"; do
    read -r nw failat <<< "$model"
    check SlidingWindow "windows=$nw failat=$failat" \
      "TypeOK InOrder AheadNotGiven NoLeak ErrorAfterPrefix ErrorNoAhead" \
      "CloseTerminates NextReturns ExitOnlyOnError" <<EOF
  NWindows = $nw
  FailAt = $failat
EOF
  done
}

FatalExit() {
  for nw in 1 2; do
    check FatalExit "workers=$nw" \
      "TypeOK" "Terminates LockReleased MainNotBlocked DeferredRaised" <<EOF
  Workers = {$(worker_set "$nw")}
EOF
  done
}

BgenCleanup() {
  check BgenCleanup "members=3" \
    "TypeOK NoPartialAfterCleanup CompletedSurvive" "Terminates" <<EOF
  Members = {bgen, info, sample}
EOF
}

OutputPublish() {
  for n in 2 5; do
    check OutputPublish "members=$n" \
      "TypeOK IndexMatches Recoverable FinalNames" "Terminates" <<EOF
  N = $n
EOF
  done
}

OutputCleanup() {
  # tla/OutputCleanup.matrix's constant sets, each checked against every property.
  # N Existed WriteIndex Others OthersExit Signals ErrorBeforePub RenameFails RestoreFails Start
  while read -r n existed index others exits signals error rename restore start; do
    check OutputCleanup "n=$n existed=$existed index=$index others=$others exit=$exits signals=$signals error=$error rename=$rename restore=$restore start=$start" \
      "TypeOK OneCleanup BackupsSurvive OnlyPrivateRemoved ErrorKeepsOld SignalCleans InterruptKeeps NewNotLost ErrorRemovesDir SuccessPublishes RollbackRestores ExitEndsCleanly" \
      "Terminates" <<EOF
  N = $n
  Existed = $existed
  WriteIndex = $index
  Others = $others
  OthersExit = $exits
  Signals = $signals
  ErrorBeforePub = $error
  RenameFails = $rename
  RestoreFails = $restore
  Start = "$start"
EOF
  done <<'RUNS'
2 {1,2} FALSE {r1} FALSE 0 FALSE FALSE FALSE stage
3 {2} TRUE {r1} FALSE 0 FALSE FALSE FALSE write
3 {1,2,3} TRUE {r1} FALSE 0 FALSE FALSE FALSE publish
2 {1,2} TRUE {r1} TRUE 2 FALSE FALSE FALSE publish
2 {1,2} TRUE {r1} FALSE 1 TRUE FALSE FALSE write
2 {1,2} TRUE {r1} FALSE 1 TRUE FALSE FALSE stage
2 {1,2} TRUE {r1} FALSE 1 FALSE TRUE FALSE publish
3 {2,3} TRUE {r1} FALSE 2 FALSE TRUE FALSE publish
2 {1,2} TRUE {r1} TRUE 0 TRUE FALSE FALSE write
2 {1,2} TRUE {r1} TRUE 0 FALSE TRUE FALSE publish
2 {1,2} TRUE {r1} TRUE 0 FALSE FALSE TRUE publish
2 {1,2} TRUE {r1} FALSE 0 FALSE TRUE TRUE publish
2 {1,2} TRUE {r1} FALSE 0 TRUE TRUE FALSE publish
3 {2} TRUE {r1} TRUE 0 FALSE FALSE FALSE write
2 {1,2} TRUE {r1,r2} TRUE 1 FALSE FALSE FALSE publish
2 {2} FALSE {r1} FALSE 2 FALSE FALSE FALSE publish
2 {2} FALSE {r1} FALSE 1 TRUE FALSE FALSE publish
2 {2} FALSE {r1} TRUE 0 FALSE FALSE FALSE publish
2 {2} FALSE {r1} FALSE 1 FALSE FALSE FALSE publish
2 {2} FALSE {r1} FALSE 1 FALSE FALSE FALSE write
2 {2} FALSE {r1} FALSE 0 FALSE TRUE FALSE publish
2 {2} FALSE {r1} FALSE 0 FALSE TRUE TRUE publish
2 {2} FALSE {r1} FALSE 0 FALSE FALSE FALSE publish
3 {1,2,3} TRUE {r1} FALSE 0 TRUE FALSE FALSE stage
2 {1,2} TRUE {r1} TRUE 0 FALSE FALSE FALSE publish
2 {1,2} TRUE {r1} FALSE 2 FALSE FALSE FALSE publish
2 {2} FALSE {r1} FALSE 1 FALSE FALSE FALSE stage
2 {2} FALSE {} FALSE 1 TRUE FALSE FALSE publish
2 {2} FALSE {r1} TRUE 1 FALSE FALSE FALSE publish
2 {1,2} TRUE {r1} FALSE 1 FALSE FALSE FALSE publish
3 {1,2,3} TRUE {r1} FALSE 2 FALSE TRUE FALSE publish
2 {1,2} TRUE {r1} FALSE 0 FALSE FALSE FALSE stage
2 {1,2} TRUE {r1} FALSE 1 FALSE FALSE FALSE stage
2 {1,2} TRUE {r1} TRUE 0 FALSE FALSE FALSE write
2 {1,2} TRUE {r1,r2} TRUE 0 FALSE FALSE FALSE publish
2 {1,2} TRUE {r1} FALSE 0 TRUE FALSE FALSE write
2 {1,2} TRUE {r1} TRUE 1 FALSE FALSE FALSE publish
2 {1,2} TRUE {r1} FALSE 0 FALSE TRUE FALSE publish
3 {3} TRUE {r1} FALSE 0 FALSE TRUE FALSE publish
RUNS
  matrix_checks OutputCleanup
}

VcfIt() {
  # The code has LINE_BATCH_SIZE = 1024; Init chooses every line's kind and the
  # failing read, so each run covers every input of N lines.
  for model in "0 1" "1 1" "3 1" "3 2" "4 2" "4 3" "5 2"; do
    read -r n batch <<< "$model"
    check VcfIt "lines=$n batch=$batch" "TypeOK OnDemandPrefix ReadErrKept" "Completes" <<EOF
  N = $n
  Batch = $batch
EOF
  done
}

LineReader() {
  # Init chooses every input of up to K bytes over {a, CR, LF} and every
  # split into chunks, so one run per mode covers all of them.
  for bgzip in TRUE FALSE; do
    check LineReader "bytes<=6 bgzip=$bgzip" "TypeOK OutPrefix EofReadOnce" "Completes" <<EOF
  K = 6
  BgzipLines = $bgzip
EOF
  done
}

Bref3It() {
  # blocks records: Init chooses up to R records per block, their filter
  # verdicts, and where the file is cut short.
  for model in "0 0" "1 2" "2 2" "3 3"; do
    read -r nb r <<< "$model"
    check Bref3It "blocks=$nb records<=$r" "TypeOK OutPrefix NoReadPastEnd" "Completes" <<EOF
  NB = $nb
  R = $r
EOF
  done
}

RefSeqGroup() {
  # records haplotypes max_nseq. 4 haplotypes with max_nseq 3 is the
  # default for 2 samples; 3 with 2 makes the coder fill sooner; 2 with 3,
  # the default for 1 sample, never fills it.
  for model in "3 3 2" "4 3 2" "2 4 3" "4 2 3"; do
    read -r n h m <<< "$model"
    check RefSeqGroup "records=$n haps=$h maxnseq=$m" \
      "TypeOK OutPrefix BorrowedSubset CoderSeqs EmptyCoderFresh GroupOneChrom NoAssert" "Completes" <<EOF
  N = $n
  H = $h
  MaxNSeq = $m
  C = 2
EOF
  done
}

WindowChain() {
  # mode targ-records ref-records chromosomes positions alleles window overlap window-markers
  for model in "targ 3 0 2 3 1 2 1 2" "targ 6 0 2 3 1 2 1 4" "targ 5 0 2 3 1 3 2 4" \
      "ref 3 3 2 2 2 2 1 4" "ref 2 3 2 3 2 2 1 4" "ref 3 4 2 3 1 2 1 4" "ref 2 3 2 3 2 3 2 4" \
      "impute 3 3 2 2 2 2 1 4" "impute 2 3 2 2 2 2 1 2" "impute 2 3 2 3 2 2 1 4" "impute 3 4 1 3 2 2 1 4"; do
    read -r mode nt nr nc p a w o wm <<< "$model"
    local invariants="TypeOK CarrySuffix Paired ChromsBesideCarry StallIsReal NoSilentRepeat"
    [ "$mode" != targ ] || invariants="TypeOK WinInterval Covered OneChrom CarrySuffix BoundaryEmpty DoneAtLast StallIsReal NoSilentRepeat"
    check WindowChain "mode=$mode targ=$nt ref=$nr chroms=$nc pos=$p alleles=$a window=$w overlap=$o markers=$wm" \
      "$invariants" "Terminates" <<EOF
  Mode = "$mode"
  NT = $nt
  NR = $nr
  NC = $nc
  P = $p
  A = $a
  W = $w
  O = $o
  WM = $wm
EOF
  done
}

VcfIndex() {
  # Records whose CHROM starts with '#' are the only lines put can pass to the
  # '#' branch; Init chooses each line's kind.
  for n in 0 1 3 5 7; do
    check VcfIndex "lines=$n" "TypeOK IndexedLikeTabix HeaderEndLikeTabix" "Completes" <<EOF
  N = $n
  Kinds = {"hash", "rec"}
EOF
  done
}

BgenWriter() {
  # BgenWriter.tla instantiates BgenCleanup, and check copies only the spec it runs.
  cp "$ROOT/tla/BgenCleanup.tla" "$OUT/"
  # records chromosomes autosomes
  for model in "0 1 {1}" "2 2 {1}" "3 2 {1}" "2 3 {1,2}"; do
    read -r n nc au <<< "$model"
    check BgenWriter "records=$n chroms=$nc autosomes=$au" \
      "TypeOK WrittenAutosomes CheckedBeforeWrite HeaderCountsWritten CompleteAfterClose Plink2EmptyExits SuccessKeepsAll" \
      "Terminates" <<EOF
  N = $n
  NChroms = $nc
  Autosomes = $au
EOF
  done
}

PhasingSchedule() {
  # The defaults are burnin=3 iterations=12; par.c allows both down to 1, and
  # iterations=1 is where lr_threshold divides by zero after the last run.
  for model in "1 1" "1 2" "2 1" "3 1" "3 3" "4 4" "3 12" "5 6"; do
    read -r burnin its <<< "$model"
    check PhasingSchedule "burnin=$burnin iterations=$its" \
      "TypeOK RunBound FollowsSchedule EarlyExitOnLowRate RunThresholds LastRunOne EmInBurnin Stage2AfterStage1 PhasedRunsNothing" \
      "Terminates" <<EOF
  Burnin = $burnin
  Iterations = $its
EOF
  done
}

ClusterLifecycle() {
  # clusters passes; Init chooses every type sequence set_clusters can produce.
  for model in "3 2" "4 2" "5 2" "5 3" "6 2"; do
    read -r n passes <<< "$model"
    check ClusterLifecycle "clusters=$n passes=$passes" \
      "TypeOK CountsMatch NoExit MaskMatchesRef" "Transitions Terminates" <<EOF
  N = $n
  MaxPasses = $passes
EOF
  done
}

HmmPass() {
  # clusters samples; two samples on one phase_baum2 check begin_sample's reset.
  for model in "3 1" "4 1" "5 1" "3 2"; do
    read -r n ns <<< "$model"
    check HmmPass "clusters=$n samples=$ns" \
      "TypeOK FwdLockstep BwdLockstep IndicesMatch AheadUnchanged SwapsCountFlips RateSums SwapRange NoMarkInBurnin" \
      "LastRunPhasesAll" <<EOF
  N = $n
  S = $ns
EOF
  done
}

CompHapTracker() {
  # haps max_states max_step min_steps calls; min_steps > max_step is INT_MAX.
  # Four slots is the smallest heap whose poll sifts past a node with two children.
  for model in "3 1 2 1 4" "3 2 2 3 5" "3 2 2 1 5" "3 3 2 2 6" "4 3 3 9 5" "5 4 1 3 5"; do
    read -r nh ms st mn ev <<< "$model"
    check CompHapTracker "haps=$nh max_states=$ms steps=$st min_steps=$mn calls=$ev" \
      "TypeOK SizeBound SlotsArePrefix HeapOrdered NilIffSlot KeyBehindStep EvictsLeast TrackedNoChange" \
      "RepairEnds" <<EOF
  H = $nh
  MaxStates = $ms
  MaxStep = $st
  MinSteps = $mn
  MaxEvents = $ev
EOF
  done
}

for spec in "$@"; do "$spec"; done
exit $fail
