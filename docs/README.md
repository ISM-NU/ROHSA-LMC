# Documentation map

Status: active guidance, validation evidence, historical note, or archive.

- `../README.md` - setup and commands. Active guidance.
- `../rohsa/README.md` - ROHSA wrapper workflow, source layout, config entrypoint. Active guidance.
- `../hpc/irgetas/README.md` - Irgetas runbook for ROHSA, layer cubes and de-rotation. Active guidance.
- `rohsa-build-reproducibility.md` - why cluster builds pin the compiler, how the build records it, how to override or move the pin. Active guidance.
- `validation/rohsa-live-channel-range-2026-11-22.md` - live channel range per pixel (`missing_data = "skip"`), zero noise for pixels without data, reliable ranges that drop attenuated end-of-band channels (`channel_range_file`), floored per-pixel line-free noise: design, byte-identity with the previous build, synthetic recovery. Validation evidence.
- `validation/rohsa-deterministic-openmp-2026-11-13.md` - OpenMP sums in a fixed order (output independent of thread count), fused data term; speed and rounding-level ensemble equivalence. Validation evidence.
- `validation/rohsa-openmp-parity-2026-10-17.md` - parity and speed check of the first OpenMP patch. Validation evidence, thread-count part superseded.
- `upstream-prs/rohsa/README.md` - the pull requests to upstream ROHSA, with texts, patches and checks. The patch series reproduces `rohsa/upstream/ROHSA` exactly (`scripts/check_rohsa_patches.sh`). Active guidance.
- The ROHSA paper: Marchal et al. 2019 ([ADS](https://ui.adsabs.harvard.edu/abs/2019A%26A...626A.101M/abstract)). Reference.
