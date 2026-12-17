#!/usr/bin/env bash
# Original-project reproduction: the unchanged fast-beagle build (make build/beagle)
# and upstream Beagle 5.5 compiled from the repo's java/src, both run on the repo's
# window-stall fixture with one reference-only marker whose ALT is "." (n = 1)
# added at chr7:199000, gp=true ap=true. Scratch output only, under /tmp/breeze-scratch.
# Exit 42 when the C output's sample column for that marker carries a value in the
# DS subfield though DS has no values (n - 1 = 0): the claimed violation.
# Exit 0 when it does not; other exits are harness errors.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../.." && pwd)
fix="$repo/tests/fuzz-regressions/window-stall"
mkdir -p /tmp/breeze-scratch
tmp=$(mktemp -d /tmp/breeze-scratch/repro.XXXXXX)
echo "source: $(git -C "$repo" rev-parse HEAD), window_writer.c sha256 $(shasum -a 256 "$repo/src/main/window_writer.c" | cut -d' ' -f1)"
git -C "$repo" status --short -- src java | grep . && { echo "source tree is modified"; exit 3; }

make -C "$repo" build/beagle >"$tmp/make.log" 2>&1 || { echo "make failed"; tail "$tmp/make.log"; exit 3; }
mkdir -p "$tmp/classes"
javac -nowarn -d "$tmp/classes" $(find "$repo/java/src" -name '*.java') >"$tmp/javac.log" 2>&1 ||
  { echo "javac failed"; tail "$tmp/javac.log"; exit 3; }

awk -F'\t' 'BEGIN{OFS="\t"} {print} $3=="m197935"{ $2=199000; $3="mmono"; $4="A"; $5="."; print }' \
  "$fix/ref.vcf" >"$tmp/ref.vcf"
grep -c mmono "$tmp/ref.vcf" | grep -qx 1 || { echo "mono marker not inserted"; exit 3; }
args=(gt="$fix/targ.vcf" ref="$tmp/ref.vcf" gp=true ap=true seed=1 nthreads=1)

"$repo/build/beagle" "${args[@]}" out="$tmp/c" >"$tmp/c.stdout" 2>&1 || { echo "C beagle failed"; tail "$tmp/c.stdout"; exit 3; }
java -cp "$tmp/classes" main.Main "${args[@]}" out="$tmp/java" >"$tmp/java.stdout" 2>&1 ||
  { echo "Java beagle failed"; tail "$tmp/java.stdout"; exit 3; }

c_line=$(gzip -dc "$tmp/c.vcf.gz" | awk -F'\t' '$3=="mmono"')
j_line=$(gzip -dc "$tmp/java.vcf.gz" | awk -F'\t' '$3=="mmono"')
[[ -n $c_line ]] || { echo "mono marker missing from C output"; exit 3; }
echo "C:    $(printf '%s' "$c_line" | cut -f1-12)"
echo "Java: $(printf '%s' "$j_line" | cut -f1-12)"
if [[ $c_line == "$j_line" ]]; then echo "C and Java records for mmono: identical bytes"; else echo "C and Java records for mmono: DIFFER"; fi
if gzip -dc "$tmp/c.vcf.gz" | grep -v '^##filedate' | cmp -s - <(gzip -dc "$tmp/java.vcf.gz" | grep -v '^##filedate'); then
  echo "whole VCF (minus ##filedate): identical"
else
  echo "whole VCF (minus ##filedate): differs"
fi

printf '%s\n' "$c_line" | python3 -I -c '
import sys
f = sys.stdin.readline().rstrip("\n").split("\t")
keys = f[8].split(":")
bad = [s for s in f[9:] if len(s.split(":")) > 1 and keys[1] == "DS"]
print(f"FORMAT {f[8]}; {len(bad)} of {len(f) - 9} samples put a value in the DS subfield (DS has 0 values for ALT .)")
sys.exit(42 if bad else 0)'
