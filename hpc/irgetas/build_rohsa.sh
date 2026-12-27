#!/usr/bin/env bash
# Build the vendored ROHSA Fortran with the pinned compiler and record which one it was.
#
#   module load GCC/14.3.0 && bash hpc/irgetas/build_rohsa.sh     (rohsa.slurm does this)
#
# 1. Fails (exit 3) when gfortran is not the pinned version, unless
#    ROHSA_ALLOW_GCC_MISMATCH=1; the build-info file then says pinned=no.
# 2. Rebuilds only when the binary is missing, older than a source file, or was built
#    by a different gfortran than the one on PATH (a compiler change alone leaves
#    the file times untouched).
# 3. Writes ROHSA.build-info next to the binary (compiler, module, commit, sha256) for
#    the job's provenance. It is written after a successful build, never before.
#
# ROHSA_SRC_DIR overrides the source directory (the test uses it).
set -euo pipefail

here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
repo=$(cd "$here/../.." && pwd)
# shellcheck source=gcc_pin.sh
source "$here/gcc_pin.sh"
src=${ROHSA_SRC_DIR:-$repo/rohsa/upstream/ROHSA/src}
info="$src/ROHSA.build-info"

command -v gfortran >/dev/null || {
    echo "build_rohsa: no gfortran on PATH. On Irgetas: module load $ROHSA_GCC_MODULE (in a login shell)." >&2
    exit 3
}
version=$(gfortran -dumpfullversion)
pinned=yes
if [ "$version" != "$ROHSA_GCC_PINNED_VERSION" ]; then
    if [ "${ROHSA_ALLOW_GCC_MISMATCH:-}" = 1 ]; then
        pinned=no
        echo "build_rohsa: WARNING gfortran $version is not the pinned $ROHSA_GCC_PINNED_VERSION; ROHSA_ALLOW_GCC_MISMATCH=1, fits will not match earlier builds." >&2
    else
        echo "build_rohsa: ERROR gfortran is $version, the pin is $ROHSA_GCC_PINNED_VERSION." >&2
        echo "  Load the pinned compiler (module load GCC/$ROHSA_GCC_PINNED_VERSION), or set ROHSA_ALLOW_GCC_MISMATCH=1 to build anyway." >&2
        echo "  See docs/rohsa-build-reproducibility.md." >&2
        exit 3
    fi
fi

needs_build() {
    [ -x "$src/ROHSA" ] || return 0
    [ -f "$info" ] || return 0
    grep -qx "gfortran_version=$version" "$info" || return 0
    [ -n "$(find "$src" -maxdepth 1 \( -name '*.f' -o -name '*.f90' -o -name '*.h' -o -name Makefile \) -newer "$src/ROHSA")" ]
}

# Concurrent jobs share this source tree, and a rebuild replaces the binary while
# another job may be starting it, so builds are serialised.
if command -v flock >/dev/null; then
    exec 9>"$src/.build.lock"
    flock 9
fi

if needs_build; then
    make -C "$src" clean all
    {
        echo "built_at=$(date --iso-8601=seconds)"
        echo "repo_commit=$(git -C "$repo" rev-parse HEAD 2>/dev/null || echo unknown)"
        echo "gcc_module=$ROHSA_GCC_MODULE"
        echo "gfortran_version=$version"
        echo "pinned_version=$ROHSA_GCC_PINNED_VERSION"
        echo "pinned=$pinned"
        echo "gfortran_path=$(command -v gfortran)"
        echo "gfortran_banner=$(gfortran --version | head -n 1)"
        echo "binary_sha256=$(sha256sum "$src/ROHSA" | cut -d' ' -f1)"
    } > "$info.tmp"
    mv "$info.tmp" "$info"
    echo "build_rohsa: built with gfortran $version (pinned=$pinned), info in $info"
else
    echo "build_rohsa: binary is current (gfortran $version, pinned=$pinned)"
fi
