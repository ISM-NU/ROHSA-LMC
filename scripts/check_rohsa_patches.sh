#!/usr/bin/env bash
# Check that rohsa/upstream/ROHSA-FITS is the upstream base plus the patch series in
# docs/upstream-prs/rohsa-fits/patches. Exit 0: identical. 1: they differ or a patch
# does not apply. 3: the base commit is not in this clone (needs full history).
#
# The base is the first vendored copy (BASE below): ROHSA-FITS 180a6c3, its src/,
# LICENSE, README.md and version, unchanged. To change the vendored Fortran, add a
# patch to the end of the series (git format-patch from the lmc-integration branch of
# the ROHSA-FITS fork) and rerun this script.
set -euo pipefail

BASE=${BASE:-ac0e30c}
TREE=rohsa/upstream/ROHSA-FITS
PATCHES=docs/upstream-prs/rohsa-fits/patches

root=$(git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel)
if ! git -C "$root" cat-file -e "$BASE^{commit}" 2>/dev/null; then
  echo "base commit $BASE not found; fetch the full history" >&2
  exit 3
fi

work=$(mktemp -d "${TMPDIR:-/tmp}/rohsa-patches.XXXXXX")
trap 'rm -rf "$work"' EXIT
mkdir "$work/base" "$work/vendored"

git -C "$root" archive "$BASE:$TREE" | tar -x -C "$work/base"
for p in "$root/$PATCHES"/*.patch; do
  if ! (cd "$work/base" && git apply --whitespace=nowarn "$p"); then
    echo "patch does not apply: ${p#"$root"/}" >&2
    exit 1
  fi
done

# Tracked files only, so a local build (src/ROHSA, *.o, *.mod) is not compared.
git -C "$root" ls-files -z -- "$TREE" | tar -C "$root" --null -T - -cf - |
  tar -x -C "$work/vendored" --strip-components=3

if ! diff -ruN "$work/base" "$work/vendored"; then
  echo "base plus patches differs from $TREE (diff above: - is base plus patches, + is the vendored tree)" >&2
  exit 1
fi
echo "ok: base plus $(ls "$root/$PATCHES"/*.patch | wc -l) patches equals $TREE"
