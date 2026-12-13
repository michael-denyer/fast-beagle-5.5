# Sourced by the scripts that run Beagle on the case tables tests/*-cases.txt:
# how a case row becomes a run, and how a run is judged. The caller sets ROOT.
# shellcheck shell=bash
DATA="$ROOT/data"
SEED=-99999
SHA=$(command -v sha256sum || echo "shasum -a 256")
# Preparation errors must stop even callers that deliberately run without -e.
"$ROOT/tests/fetch-fixtures.sh" --ensure >&2 || { echo "FAIL fixtures: tests/fetch-fixtures.sh --ensure" >&2; exit 1; }

# Read the tables once. Validate and select the same whitespace-separated
# names in table order. Callers check the result before running any case.
case_plan() {  # [--skip names] table...
  local skip=
  if [ "${1:-}" = --skip ]; then skip=$2; shift 2; fi
  [ "$#" -gt 0 ] || { echo "FAIL missing case table" >&2; return 1; }
  CASES="${CASES:-}" SKIP="$skip" awk '
    BEGIN {
      names = ENVIRON["CASES"]
      n = split(names, list, /[[:space:]]+/)
      for (i = 1; i <= n; ++i) if (list[i] != "") wanted[list[i]] = 1
      n = split(ENVIRON["SKIP"], list, /[[:space:]]+/)
      for (i = 1; i <= n; ++i) skipped[list[i]] = 1
    }
    !/^#/ && NF {
      seen[$1] = 1
      if ((names == "" || $1 in wanted) && !($1 in skipped)) { print; ++rows }
    }
    END {
      for (name in wanted) if (!(name in seen)) {
        print "FAIL " name " is not a case in the selected tables" > "/dev/stderr"; bad = 1
      }
      if (!rows) { print "FAIL empty case plan" > "/dev/stderr"; bad = 1 }
      if (bad) exit 1
    }' "$@"
}

has_tag() {  # tags tag
  [[ ",$1," == *",$2,"* ]]
}

# A case's hash field is one hash, or thread:hash pairs separated by commas
# when Beagle's output depends on the thread count.
thread_dependent() {  # expect
  [[ "$1" == *:* ]]
}

want_hash() {  # hashes nthreads
  if thread_dependent "$1"; then
    tr ',' '\n' <<< "$1" | awk -F: -v t="$2" '$1 == t {print $2}'
  else
    echo "$1"
  fi
}

vcf_hash() (  # vcf.gz
  # Sanitizer workers start a new Bash without inherited shell options.
  set -o pipefail
  gzip -dc "$1" | grep -v '^##source\|^##filedate' | $SHA | cut -c1-16
)

# Runs command with the case's arguments (@ as the data directory), then out,
# seed and nthreads, writing its standard output and error to <out>.run.log,
# since Beagle writes <out>.log itself.
case_run() {  # args out nthreads command...
  local args=$1 out=$2 t=$3; shift 3
  # shellcheck disable=SC2086  # args is the case's argument list; splitting it is the point
  "$@" ${args//@/$DATA/} out="$out" seed=$SEED nthreads="$t" > "$out.run.log" 2>&1
}

# Runs a case and judges it: the run must exit as expect says, and a case with
# a hash must exit 0 and write the VCF with the hash for nthreads. Sets VERDICT
# to the exit status and hash, followed on failure by what was wanted.
case_verdict() {  # expect args out nthreads command...
  local expect=$1 out=$3 t=$4 rc want actual expected; shift
  case_run "$@"
  rc=$?
  if [[ "$expect" == exit=* ]]; then
    VERDICT="exit=$rc"
    want=$expect
  else
    [ "$rc" -eq 0 ] || { VERDICT="exit=$rc, want exit=0"; return 1; }
    if ! expected=$(want_hash "$expect" "$t") || ! [[ "$expected" =~ ^[0-9a-f]{16}$ ]]; then
      VERDICT="missing or invalid hash for nthreads=$t"; return 1
    fi
    actual=$(vcf_hash "$out.vcf.gz") || { VERDICT="cannot decode or hash $out.vcf.gz"; return 1; }
    VERDICT="exit=0 $actual"
    want="exit=0 $expected"
  fi
  [ "$VERDICT" = "$want" ] || { VERDICT="$VERDICT, want $want"; return 1; }
}

# Judges a run that Beagle must refuse: exit 1, the message in its log, and no
# regular file at any of the paths (a caller may put a directory there to make
# the run fail). A crash after the message exits otherwise. Sets VERDICT to
# what failed.
refused() {  # log rc message [path-that-must-be-absent...]
  local log=$1 rc=$2 message=$3 path; shift 3
  VERDICT=
  [ "$rc" -eq 1 ] || { VERDICT="exit=$rc, want 1: $(tail -1 "$log")"; return 1; }
  grep -qF -- "$message" "$log" || { VERDICT="output lacks '$message': $(tail -1 "$log")"; return 1; }
  for path; do
    [ ! -f "$path" ] || { VERDICT="left $(basename "$path")"; return 1; }
  done
}
