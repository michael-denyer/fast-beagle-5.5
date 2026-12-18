#!/bin/bash
# Runs clang-tidy with the checks in .clang-tidy over src/, leaving out fdlibm,
# which stays as upstream wrote it. Any finding fails.
#
# Usage: tests/check-clang-tidy.sh
# CLANG_TIDY names the binary (default clang-tidy). HTSLIB_INCLUDE names the
# directory that holds htslib/ (default: Homebrew's htslib on macOS, none
# elsewhere, where the system package installs it on the default path).
set -euo pipefail
ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT"

tidy=${CLANG_TIDY:-clang-tidy}
"$tidy" --version
# The flags of the Makefile's object rule that change what the compiler sees.
flags='"-std=c11", "-Isrc", "-Ithird_party/libdeflate", "-fopenmp-simd"'
if [ -z "${HTSLIB_INCLUDE:-}" ] && [ "$(uname -s)" = Darwin ]; then
  HTSLIB_INCLUDE="$(brew --prefix htslib)/include"
fi
if [ -n "${HTSLIB_INCLUDE:-}" ]; then flags+=", \"-I$HTSLIB_INCLUDE\""; fi

files=$(find src -name '*.c' -not -path 'src/jcompat/fdlibm/*' | sort)
db=build/clang-tidy
mkdir -p "$db"
{
  echo '['
  sep=
  for f in $files; do
    printf '%s{"directory": "%s", "file": "%s", "arguments": ["cc", %s, "-c", "%s"]}\n' \
      "$sep" "$ROOT" "$f" "$flags" "$f"
    sep=,
  done
  echo ']'
} > "$db/compile_commands.json"

# clang-tidy writes its findings to stdout and its warning counts to stderr.
# shellcheck disable=SC2086  # the file list splits into arguments
printf '%s\n' $files | xargs -P "$(getconf _NPROCESSORS_ONLN)" -n 8 \
  "$tidy" --quiet --warnings-as-errors='*' -p "$db" 2>/dev/null
