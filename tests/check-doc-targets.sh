#!/bin/bash
# Fails when a Markdown file names a `make check-...` target that does not
# exist, as after a unit test is renamed or removed. The lint hooks run it.
#
# Usage: tests/check-doc-targets.sh
set -euo pipefail
cd "$(dirname "$0")/.."
targets=$(git ls-files -z '*.md' | xargs -0 grep -ohE 'make( check-[a-z0-9_/-]+)+' | tr ' ' '\n' | grep '^check-' | sort -u)
# -k reports every missing target, not only the first.
# shellcheck disable=SC2086  # the list splits into arguments
make -kn $targets > /dev/null
