#!/bin/bash
# Fail unless CITATION.cff and the conda recipe name the same version, and,
# given a version, unless they name that one. The release workflow passes the
# tag's version.
set -euo pipefail
cd "$(dirname "$0")/.."
citation=$(sed -n 's/^version: "\{0,1\}\([^"]*\)"\{0,1\}$/\1/p' CITATION.cff)
recipe=$(sed -n 's/^  version: "\(.*\)"$/\1/p' release/conda/recipe.yaml)
date=$(sed -n 's/^date-released: "\{0,1\}\([^"]*\)"\{0,1\}$/\1/p' CITATION.cff)
failed=0
if [ -z "$citation" ] || [ -z "$recipe" ]; then
  echo "error: no version found in CITATION.cff ('$citation') or release/conda/recipe.yaml ('$recipe')" >&2
  exit 1
fi
if [ "$citation" != "$recipe" ]; then
  echo "error: CITATION.cff names version $citation and release/conda/recipe.yaml names $recipe" >&2
  failed=1
fi
if [ $# -gt 0 ] && [ "$citation" != "$1" ]; then
  echo "error: CITATION.cff names version $citation, not the release's $1" >&2
  failed=1
fi
if ! [[ $date =~ ^[0-9]{4}-[0-9]{2}-[0-9]{2}$ ]]; then
  echo "error: CITATION.cff date-released '$date' is not YYYY-MM-DD" >&2
  failed=1
fi
exit "$failed"
