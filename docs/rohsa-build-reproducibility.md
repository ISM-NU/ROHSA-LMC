# Reproducible ROHSA builds on Irgetas

Status: active guidance.

## Why the compiler is pinned

The fit that ROHSA returns depends on the compiler that built it. The same source
built with a newer GCC changes the floating-point rounding (instruction selection,
vectorised `exp`, fused multiply-add). The optimiser amplifies that, and the final fit
moves about as far as a one-ulp change of the input cube does. This is not a bug of either
build, but it means a result cannot be compared one-to-one with an earlier result unless
both used the same compiler. The cluster's default `GCC` module moved from 14 to 15 and a
plain `module load GCC` silently changed every fit built afterwards.

So cluster builds are pinned and the build says what it used.

## What is pinned

- `hpc/irgetas/gcc_pin.sh` holds the pinned version (`14.3.0`) and the module that provides it (`GCC/14.3.0`).
- `hpc/irgetas/rohsa.slurm` loads that module, then calls `hpc/irgetas/build_rohsa.sh`.
- `build_rohsa.sh` checks `gfortran -dumpfullversion` against the pin before anything else and exits with status 3 on a difference.
  It also rebuilds when the existing binary was built by a different gfortran, because swapping the compiler leaves the source file times unchanged.
- After a successful build it writes `rohsa/upstream/ROHSA/src/ROHSA.build-info`: build time, repo commit, module, gfortran version and banner, pin, whether the pin held (`pinned=yes|no`), and the binary's sha256.
  A job's provenance should cite this file.
- A binary without a build-info file counts as stale and is rebuilt by the next job, so a binary from an unknown compiler is not used silently.

## Override

- `ROHSA_GCC_MODULE=GCC/<version>` chooses another module for `rohsa.slurm`.
- The check still fails for any other version unless `ROHSA_ALLOW_GCC_MISMATCH=1` is also set. The build then records `pinned=no`.
- Use the override only to study the compiler effect itself. Fits from such a build are not comparable with earlier ones.

## Moving the pin

Edit `ROHSA_GCC_PINNED_VERSION` in `gcc_pin.sh`, rebuild, and say in the commit that fits built afterwards differ from earlier ones at the rounding level.
Run the ensemble check in "Equivalence of results" of `validation/rohsa-deterministic-openmp-2026-11-13.md` on the new compiler before depending on it.

## Not covered

Local builds (`ensure_rohsa_binary` in `rohsa/runner.jl`, the tests) use whatever `gfortran` is on `PATH` and are not pinned.
The scripts under `upstream-prs/rohsa/check/` are historical and still say `module load GCC`.
The thread-independence contract (`test/rohsa_threads.jl`) holds for any one compiler; it says nothing about two compilers.
