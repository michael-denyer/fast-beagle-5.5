#!/usr/bin/env bash
# Native-run check: the encoding (Run.lean, generated from ../Verify.lean up to
# `def input`, so prog and spec cannot drift) against window_writer.c through
# its public API (driver.c), on cases.txt. Native build: the project's own
# objects (built by make with the Makefile's CFLAGS) plus driver.c at -O0 -g
# with ASan and UBSan. Exit status as bin/difftest-compare.
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
repo=$(cd "$here/../../../.." && pwd)
# The breeze directory of a code-proof checkout (skills/code-proof/breeze); its
# lake and difftest-compare run here, so it must be yours and not group/other-writable.
skill=${CODE_PROOF_BREEZE:?set CODE_PROOF_BREEZE to the breeze directory of your code-proof checkout}
for p in "$skill" "$skill/bin" "$skill/bin/difftest-compare" "$skill/lean"; do
  [[ -O $p && -z $(find "$p" -maxdepth 0 \( -perm -g+w -o -perm -o+w \)) ]] ||
    { echo "$p must exist, be owned by you and not be group- or other-writable"; exit 2; }
done

tmp=$(mktemp -d "${TMPDIR:-/tmp}/difftest.XXXXXX")
san="-fsanitize=address,undefined -fno-sanitize-recover=all"
make -C "$repo" build/output/record_fixture >"$tmp/make.log" 2>&1 || { echo "make failed: $tmp/make.log"; exit 2; }
objs=$(make -C "$repo" -pn build/output/record_fixture 2>/dev/null | sed -n 's/^BEAGLE_OBJ := //p' | head -1)
[[ -n $objs ]] || { echo "could not read BEAGLE_OBJ"; exit 2; }
hts=$(brew --prefix htslib)
# shellcheck disable=SC2086
(cd "$repo" && cc -std=c11 -O0 -g $san -Isrc -Ithird_party/libdeflate -I"$hts/include" -o "$tmp/driver" "$here/driver.c" \
   $(printf '%s\n' $objs | grep -v '^build/obj/main/main.o$') -L"$hts/lib" -Wl,-rpath,"$hts/lib" -lhts -lm -pthread) \
   >"$tmp/cc.log" 2>&1 || { echo "driver build failed: $tmp/cc.log"; cat "$tmp/cc.log"; exit 2; }
grep -v '^#' "$here/cases.txt" | "$tmp/driver" "$tmp/out" >"$tmp/native.raw" 2>"$tmp/native.err"
echo "driver exit $? (stderr: $(wc -c <"$tmp/native.err") bytes)"
python3 -I "$here/observe.py" <"$tmp/native.raw" >"$tmp/native"
{
  sed -n '1,/^def input/p' "$here/../Verify.lean" | sed '$d' | sed '/^import LHL.Notation/a\
import LHL.Interp.Program'
  cat "$here/runner.lean.part"
} >"$tmp/Run.lean"
(cd "$skill/lean" && DIFFTEST_CASES="$here/cases.txt" lake env lean "$tmp/Run.lean") >"$tmp/lean" 2>&1 ||
  { echo "Run.lean failed"; cat "$tmp/lean"; exit 2; }
cp "$tmp/native.raw" "$tmp/native" "$tmp/lean" "$tmp/Run.lean" "$here/"
total=$(grep -vc '^#' "$here/cases.txt")
"$skill/bin/difftest-compare" add_diploid-layout-fixed "$tmp/native" "$tmp/lean" "$total" \
  "native: driver -O0 -g with ASan/UBSan; project objects with the Makefile's CFLAGS"
