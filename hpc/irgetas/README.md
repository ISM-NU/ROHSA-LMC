# ROHSA on NU Irgetas

How we run the ROHSA decomposition, the velocity-layer cubes and the
de-rotation on the Irgetas cluster. Login node: use it only to copy files and
submit jobs. VGT runs on the layer cubes use the VGT repo's own Slurm script
(`../VGT.jl/hpc/irgetas/vgt.slurm`, see below).

| Script | What it does |
|---|---|
| `submit_rohsa.sh <config>` | Preflight a ROHSA config, size the job from its crop and N, submit `rohsa.slurm` |
| `rohsa.slurm` | Rebuild ROHSA with the pinned GCC if its sources or compiler changed, run `rohsa/cli/preprocess.jl` with one OpenMP thread per allocated CPU |
| `build_rohsa.sh` | Check gfortran is the pinned version, build ROHSA, write `ROHSA.build-info` (called by `rohsa.slurm`) |
| `gcc_pin.sh` | The pinned GCC version and its module name (sourced by the two scripts above) |
| `rohsa_preflight.jl <config>` | Read the cube dimensions and estimate peak memory |
| `rohsa_layers.slurm` | Build low/main/high/model layer cubes and their VGT configs from a finished ROHSA run |
| `derotate.slurm` | De-rotate cubes by the disk velocity and write a VGT config for each |

Every script reads the repository root from `ROHSA_REPO` (set by
`submit_rohsa.sh`; pass it with `--export` for the others). Run configs for
experiments live in LMC-field; method examples are in `configs/rohsa/`.

## Access

Connect to the NU GlobalProtect VPN when off campus, then
`ssh YOUR_USERNAME@<irgetas login node>` (address in the NU HPC user guide). The repository goes on the cluster as
a git clone next to a clone of VGT.jl, because the Julia environment loads `../VGT.jl` and the experiment repos'
jobs record the commit of both:

```bash
cd ~ && git clone <ROHSA-LMC remote> ROHSA-LMC && git clone <VGT.jl remote> VGT.jl
```

Update with `git pull` when no job that uses the clone is queued or running. Only pushed commits reach the cluster.

The ROHSA binary is not tracked: `rohsa.slurm` builds it on the
cluster (through `build_rohsa.sh`) whenever a Fortran source is newer than the
binary or the binary was built by another gfortran. The build is pinned to one
GCC version, fails on any other, and writes `ROHSA.build-info` next to the
binary; cite that file with a result. Do not load the cluster's default `GCC`
module for ROHSA. Why, the override and how to move the pin:
`docs/rohsa-build-reproducibility.md`. Large cubes go in
`data/` with `rsync -az --partial`, which resumes after a VPN drop.

`module` only exists in a login shell: use `bash -lc "module load GCC/14.3.0 && ..."`
over ssh, and `#!/bin/bash -l` in ad-hoc batch scripts. Julia packages live in
the depot `.julia-irgetas` inside the repository (`JULIA_DEPOT_PATH`); set it up
once with `julia --project=. -e 'using Pkg; Pkg.instantiate()'`.

## ROHSA runs

```bash
bash hpc/irgetas/submit_rohsa.sh configs/rohsa/full_cube.toml
squeue --me
```

The job is named after the config. Logs:
`validation_output/rohsa_irgetas_logs/<config name>-<job id>.out|.err`.
Results: the config's `output_dir`.

ROHSA here is our OpenMP build of the upstream Fortran code
(`rohsa/upstream/ROHSA/src`; changes and parity checks in
`docs/validation/rohsa-openmp-parity-2026-10-17.md`). About half of the runtime
is still single-threaded optimizer bookkeeping, so beyond about 32 cores more
CPUs mostly sit idle.

### Resources

`submit_rohsa.sh` picks these from `crop_size` and the largest N of the run (the whole `[auto_config]` sweep counts); override with
`CPUS=`, `MEM=` or `TIME=` in front of the command.

| Run | CPUs | Measured peak memory | Measured wall time | Requested for that run |
|---|---|---|---|---|
| 512² crop, N = 6-8 | 16 | 5-6 GB | 20-31 min | 12 GB, 3 h |
| 512² crop, N = 16 | 16 | 6 GB | 20-41 min | 12 GB, 3 h |
| 1024² crop | 16 | not yet measured with OpenMP | | 40 GB, 12 h |
| 2048² crop, N = 6 | 32 | not recorded (job 31677) | ~6 h | 100 GB, 1 day |
| 2048² crop, N = 8 | 32 | 28 GB before the last level | not recorded (job 31697) | 140 GB, 1.5 days |
| 2048² crop, 159 channels, N = 16 | 32 | 89 GB | 3.4-3.9 h | 120 GB, 8 h |
| whole cube (`crop_size = 0`) | 32 | not run | | 180 GB, 3 days |

`submit_rohsa.sh` requests 120 GB at 2048² for every N above 6, so the request
never drops as N grows. The 140 GB in the N = 8 row is what job 31697 asked for;
N 7-8 has no measured peak, and N = 16 (more memory than N 8) peaked at 89 GB.

Check a finished job with
`sacct -j JOB_ID -o JobID,State,Elapsed,AllocCPUS,ReqMem,MaxRSS` and tighten the
table when a peak is known. Long time limits do not slow a run, but the
scheduler starts short jobs sooner. `TotalCPU` stays near zero because ROHSA
runs as a child of Julia; it is not a CPU-efficiency measure here.

The optimizer workspace grows as 25 × n × 8 bytes, where n = 3 × N × pixels
(N = 8 at 2048²: n = 100.7 M, 20 GB). Its offsets are 64-bit, so there is no
size limit other than memory.

### Disk

A run writes its maps, `rohsa_n<N>.dat` (the fitted parameters) and a FITS copy
of the crop. Cubes are not written by default and ROHSA's input copy is deleted
after success. Home quota is 400 GB.

## Velocity layers

After a ROHSA run has finished:

```bash
sbatch --export=ALL,ROHSA_REPO=$PWD,REGION_DIR=<run dir>/<region>,N_GAUSS=<N>,LAYER_DIR=<out dir> \
  hpc/irgetas/rohsa_layers.slurm
```

This writes `<region>_{model,low,main,high}.fits`, the layer fraction maps, and
one VGT config per cube plus `vgt_data.toml` for the original data (the
control). Pass extra `rohsa/cli/layer_cubes.jl` options (for example
`--split-by width --cold-max-fwhm 4.8 --warm-min-fwhm 4.8`) with
`LAYER_ARGS="..."` in `--export`.

Run VGT on each cube with the VGT repo's script, from the sibling VGT.jl
checkout, whose environment variable is `VGT_REPO`:

```bash
sbatch --job-name=vgt_<cube> --export=ALL,VGT_REPO=$(realpath ../VGT.jl),VGT_CONFIG=<LAYER_DIR>/vgt_<cube>.toml \
  ../VGT.jl/hpc/irgetas/vgt.slurm
```

Each config already has its own `output_dir`.

## De-rotation

```bash
sbatch --export=ALL,ROHSA_REPO=$PWD,REFERENCE=<reference_velocity_channels.fits>,OUT_DIR=<out>,CONFIG_DIR=<dir with vgt_<name>.toml>,CUBES="name=cube.fits ..." \
  hpc/irgetas/derotate.slurm
```

`reference_velocity_channels.fits` comes from the layer step. Options of the
underlying CLI are in the header of `rohsa/cli/derotate_cube.jl`.

Options go in `CUBES` before the `name=cube.fits` pairs. `--blank-from data` keeps
the survey footprint of the cube `data` (all-zero or non-finite spectra) NaN in
every output cube; without it, ROHSA crops and model cubes that hold zero outside
the survey de-rotate to zero there.

## Experiment repos that guard on a build

LMC-field `hpc/irgetas/submit_dirinj.sh` (`fits` phase) and
`submit_r1125_wts.sh` (`build_ok`) refuse to submit unless three md5 sums match:
the binary `rohsa/upstream/ROHSA/src/ROHSA`, `rohsa/inputs.jl` and
`rohsa/configs.jl`. They read `$ROHSA_REPO`, default `~/rohsa-weights`. That is
a separate checkout (`r1125-weights`, commit 2579fa5), not the sibling
`~/ROHSA-LMC` that LMC-field uses by default, so updating that checkout does
not trip them. Moving the checkout to any commit that changes one of the files
does, including the tip of `r1125-weights`.

The guard does not cover `preprocess.jl`, `auto_config.jl` or `runner.jl`, which
also change between builds.

When the build moves (a new checkout of `$ROHSA_REPO`, or a rebuild after its
sources changed), refresh, in this order:

1. The default of `regul_grad_adjoint`. The 2579fa5 build leaves it off; on
   `main` (0c061f1 onward) it is on, which changes the fits. None of the 66
   `*inject*` configs or the 10 `lmc2048_n16_smooth10_noclip_*` configs set it.
   Set `regul_grad_adjoint = false` in them to keep the old behaviour, or refit
   the baselines (`_ctl`, `_wts`, `_skip`) with the new default.
2. One baseline. Refit one and diff its `rohsa_n<N>.dat` against the recorded
   one. Continue only if the difference is expected.
3. The md5 lines in both scripts: binary (`submit_dirinj.sh:81`,
   `submit_r1125_wts.sh:62`), `inputs.jl` (`:82`, `:63`) and `configs.jl`
   (`:83`, `:64`). The binary changes whenever `rohsa.slurm` rebuilds, so
   recompute it after the first job on the new checkout has built it.

## Citations

Work using ROHSA cites Marchal et al. 2019, A&A 626, A101. NU asks users to
acknowledge Nazarbayev University Research Computing when its HPC facilities
contribute materially to published results.
