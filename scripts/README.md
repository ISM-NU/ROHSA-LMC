# Scripts

- `rohsa_holdout_score.jl` - scores a ROHSA run on held-out pixels (fitted with `holdout_mask`) and, on a null cube whose noise-free model is known, against that truth.
- `noise_cube_check/` - synthetic cubes, runs and scoring of the noise-cube check (`docs/validation/noise-cube-synthetic-2026-11-29.md`); `job.sbatch` runs it on Irgetas.
