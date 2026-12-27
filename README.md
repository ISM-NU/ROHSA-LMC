# ROHSA-LMC

Method repo for the ROHSA Gaussian decomposition of H I cubes, as used on the
LMC sightline. It wraps the upstream Fortran code ROHSA (Marchal et al. 2019,
A&A 626, A101; vendored in `rohsa/upstream/ROHSA` with OpenMP patches) in a
Julia package, `RohsaLMC`. The package prepares inputs, runs ROHSA, derives
FITS products from its fitted parameters, builds velocity-layer cubes and
de-rotates cubes by the disk velocity. It does not reimplement the optimizer.
Experiments that use it (scans, nulls, injections, cold-gas maps) live in
the group's LMC-field repository, which stays private until publication.

## Setup

Group members usually work from the LMC workspace (the private ISM-NU/LMC-workspace repository), whose `setup.sh` clones the related repositories side by side and links the shared `lmc-data` folder.

```bash
git clone https://github.com/ISM-NU/ROHSA-LMC.git
git clone git@github.com:ISM-NU/VGT.jl.git        # private, needs access; next to it: the Julia environment loads ../VGT.jl
cd ROHSA-LMC
ln -s ../lmc-data data          # shared data folder next to the repo, ignored by git
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

The Julia package `VGT` (FITS I/O, noise estimates, VGT) comes from a sibling
checkout of ISM-NU/VGT.jl at `../VGT.jl` (the workspace `setup.sh` clones it).
VGT.jl is private for now, so everything here that loads `RohsaLMC` or `VGT`, and most of the tests, need access to ISM-NU/VGT.jl (on request). CI has no access and runs only the tests that do not need it: `ROHSA_LMC_NO_VGT=1 julia test/runtests.jl` runs those and warns about each skipped file.
`Manifest.toml` points there by path, so ROHSA-LMC uses whatever commit that
checkout is on. Runs record the commit (see `hpc/irgetas/README.md`).

The tag `pre-rohsa-fits` (d45799c) is the last commit that vendors VGT.jl as `deps/VGT` (at 44e7f70). `git clone --recursive -b pre-rohsa-fits` reproduces the fits recorded before that submodule was dropped. Later fits record the commit they ran in their job provenance.

The Fortran binary is built on first use by the runner (needs `gfortran`). On
Irgetas, `rohsa.slurm` rebuilds it when a source is newer.

## Run

From the repository root:

```bash
julia --project=. test/runtests.jl                       # tests
julia --project=. rohsa/cli/preprocess.jl                # decomposition, default configs/rohsa/full_cube.toml
julia --project=. rohsa/cli/layer_cubes.jl <region_dir> <n_gauss> <out_dir> [options]
julia --project=. rohsa/cli/derotate_cube.jl <reference.fits> <out_dir> <config_dir> name=cube.fits ...
julia --project=. rohsa/cli/diagnostics.jl --jobs <jobs.tsv> [--figures 1]   # per-Gaussian mosaics, sigma-mu histogram, spectra, chi-square per channel
```

Each CLI prints its options in the header comment of the file. The full-cube
config is rejected on a laptop unless `force_full_cube = true`. Use
`configs/rohsa/full_cube_laptop_stride8.toml` for a small local run. Heavy runs
go to the cluster: see `hpc/irgetas/README.md`.

ROHSA workflow details: `rohsa/README.md`.

## Layout

- `src/` - package `RohsaLMC`: `rohsa.jl` (parameters, noise maps, products), `rohsa_layers.jl` (layer cubes), `derotate.jl`.
- `rohsa/` - runner, config loading, memory preflight, report writers, CLIs in `rohsa/cli/`.
- `rohsa/upstream/ROHSA/` - vendored Fortran source with OpenMP patches.
- `configs/rohsa/` - method example configs. Experiment configs live in LMC-field.
- `hpc/irgetas/` - Slurm scripts and runbook.
- `scripts/` - stand-alone evaluation scripts (`scripts/README.md`).
- `test/` - tests.
- `docs/` - validation notes, upstream pull requests, the ROHSA paper. Map: `docs/README.md`.

## Related repos

- VGT.jl (ISM-NU/VGT.jl, private for now) - the VGT method (`VGT` package). Used from the sibling checkout `../VGT.jl`.
- LMC-field (private until publication) - the LMC experiments: Milky Way foreground, Planck and starlight
  comparisons, ROHSA runs and cold H I work, optical supergiant shells. Uses this repo from `../ROHSA-LMC`.
  It replaced LMC-foreground, LMC-cold-gas and LMC-shells on 2026-12-02.

## License

MIT (`LICENSE`) for the code in this repository outside `rohsa/upstream/ROHSA`.
The vendored ROHSA source is Copyright (c) 2019 Antoine Marchal, MIT license
(`rohsa/upstream/ROHSA/LICENSE`); its bundled L-BFGS-B keeps its BSD-3-Clause
notice. Work using ROHSA should cite Marchal et al. 2019, A&A 626, A101.
