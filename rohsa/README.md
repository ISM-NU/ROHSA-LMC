# ROHSA Preprocessing

This folder contains the project-side ROHSA preprocessing workflow.

For the NU Irgetas supercomputer, start with the beginner runbook at
`hpc/irgetas/README.md`. It adds Slurm and memory guardrails without changing
the ROHSA estimator.

- `upstream/ROHSA-FITS/` is the nested ROHSA-FITS source tree (upstream base plus our
  patch series, `docs/upstream-prs/rohsa-fits`). Keep it separate from project adapter code.
  `upstream/ROHSA/` is the older tree, no longer used.
- `../configs/rohsa/` holds the editable run configurations (default `full_cube.toml`).
- `configs.jl` loads the TOML config and serializes the Fortran parameter file.
- `inputs.jl` writes full-cube or explicit-crop FITS, the ROHSA input cube (the region
  FITS itself when it is a plain float32 cube, else `<region>_rohsa.fits`) and the
  `rms_map.fits` noise map.
- `runner.jl` writes the Fortran parameter file, finds or builds the nested
  upstream binary, and invokes it.
- `products_stage.jl` consumes ROHSA's FITS output (`rohsa_n<N>.fits`, axes x, y, 3N, centres
  zero-based; old runs have `.dat`, still read) and derives FITS products.
- `selection.jl` selects a decomposition from reporting metrics when multiple
  `N` values are tested.
- `visuals.jl` writes optional PNG panels and the HTML visual index.
- `report.jl` writes CSV tables, `manifest.toml`, and the primary markdown
  report.
- `cli/preprocess.jl` is the user-facing entrypoint.

The actual Gaussian decomposition is performed by the upstream Fortran
executable at `upstream/ROHSA-FITS/src/ROHSA`. Project Julia code prepares inputs,
records trace files, and derives products from ROHSA's fitted parameters; it
does not reimplement the ROHSA optimizer.

Run the main preprocessing wrapper from the repository root:

```bash
julia --project=. rohsa/cli/preprocess.jl
```

The default config is `configs/rohsa/full_cube.toml`. It describes the exact
full-resolution input intent, but the wrapper now runs a memory preflight before
writing large input files or invoking ROHSA. On laptops, the full-resolution
LMC cube is expected to exceed memory by a large margin and will be rejected
unless `force_full_cube = true` is set in the config.

For a laptop-safe full-footprint probe, use the explicit reduced-resolution
config:

```bash
julia --project=. rohsa/cli/preprocess.jl --config configs/rohsa/full_cube_laptop_stride8.toml
```

`full_cube_laptop_stride8.toml` keeps the full sky footprint but sets
`spatial_stride = 8`, disables immediate product reconstruction, and disables
visual generation. This is not equivalent to the paper's full-resolution
whole-cube fit; it is a controlled way to exercise ROHSA on the same footprint
within a small RAM budget.

To inspect memory feasibility without writing inputs or running ROHSA, set
`preflight_only = true` in a config and run the same command. The preflight
reports the padded ROHSA grid, estimated peak memory, and a suggested
`spatial_stride` when the requested run is unsafe.

If the upstream binary is already built, it is used directly. If it is absent,
the wrapper builds `upstream/ROHSA-FITS/src` with `make` (gfortran and the system
cfitsio, `libcfitsio-dev`; set `ROHSA_FC` for another compiler). The nested upstream tree is
the only automatic ROHSA source.

The wrapper derives ROHSA products only. It does not run VGT and does not
compare ROHSA products against default VGT outputs.

Edit `configs/rohsa/full_cube.toml` to choose the input cube, output directory, crop,
visual-output setting, FITS output extension, and every ROHSA parameter. The
checked-in values started from the old ROHSA's ROHSApy.ipynb; there is no
project-specific hidden preset.

ROHSA-FITS notes for configs: `norm_var` (default `true`, always written to the namelist) switches
the width term to its normalised form, 0.5 * `lambda_var_sig` * ((sigma - b) / b)^2 with b the
mean width of the component; it only matters when `lambda_var_sig` is not 0. The exact gradient of
the smoothing term is always on, so `regul_grad_adjoint = false` is an error (the last ROHSA-LMC commit
that could reproduce it is 26f9552). Runs execute in the region directory, where ROHSA-FITS leaves a
`fort.11` file; the timestep file is written only with `save_grid = true`.

Set `fits_extension = ".fits.fz"` to write ROHSA FITS products through the same
path-based compression helper used by VGT outputs. This requires `fpack` on
`PATH`; leave the default `.fits` for uncompressed products.

Set `spectral_kernel` in `[input]` (`"hanning"` or `"gauss<σ in channels>"`, default
`"none"`) to smooth every spectrum before ROHSA. Smoothing runs on the raw crop,
before negatives are clipped, and the noise passed to ROHSA is the raw estimate
times sqrt(Σk²) (the channel-difference estimator cannot measure correlated
noise). Fitted widths include the kernel in quadrature; the kernel's equivalent
σ is written to the crop header (`SPKSIGCH`, channels) and the run summary, and
analyses must deconvolve with it before applying width cuts.

To use a different config file:

```bash
julia --project=. rohsa/cli/preprocess.jl --config path/to/rohsa.toml
```

When several `n_gauss` values are supplied in the config, the wrapper runs
every candidate, keeps every candidate product and trace, and auto-selects one
result. The full candidate list is written to `rohsa_fit_metrics.csv` and
`rohsa_product_paths.csv`; the chosen products are written separately to
`rohsa_selection_summary.csv`, `selected_rohsa_products.csv`, and
`selected_rohsa_config.toml`.

## Auto-Config

ROHSA auto-config is optional and stays inside preprocessing. Enable it with
`[auto_config] enabled = true` in `configs/rohsa/full_cube.toml`. The normal `[rohsa]`
table remains the base config; any auto-config axis that is omitted uses the
single value from `[rohsa]`.

Resolution algorithm:

1. Build a deterministic candidate grid from listed axes such as `n_gauss`,
   `lambda_amp`, `lambda_mu`, `lambda_sig`, and `lambda_var_sig`.
2. If the grid exceeds `max_candidates`, keep a deterministic coarse spread of
   candidates instead of random sampling.
3. Run every retained candidate with an isolated candidate ID, so repeated
   `n_gauss` values with different regularization do not overwrite outputs.
4. Score successful candidates as
   `reconstruction_score + physical_penalty + stability_penalty`.
5. Select the lowest score per region and write the complete ranking to
   `rohsa_auto_config_candidates.csv`.

`reconstruction_score` is the existing flux/moment residual score.
`physical_penalty` discourages negligible components, sigma-bound pileup,
excess broad-component fraction, and duplicate components. `stability_penalty`
discourages rough amplitude, centroid, and linewidth maps. This selector is a
preprocessing diagnostic, not downstream VGT or starlight validation.
