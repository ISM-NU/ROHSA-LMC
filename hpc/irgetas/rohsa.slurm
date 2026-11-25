#!/bin/bash
#SBATCH --job-name=rohsa
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=1-00:00:00
#SBATCH --output=validation_output/rohsa_irgetas_logs/%x-%j.out
#SBATCH --error=validation_output/rohsa_irgetas_logs/%x-%j.err
#SBATCH --mail-type=END,FAIL

set -euo pipefail

: "${ROHSA_REPO:?submit_rohsa.sh must set ROHSA_REPO}"
: "${ROHSA_CONFIG:?submit_rohsa.sh must set ROHSA_CONFIG}"

run_dir="${RUN_DIR:-$ROHSA_REPO}"  # config paths resolve from here
cd "$run_dir"
mkdir -p validation_output/rohsa_irgetas_logs
export JULIA_DEPOT_PATH="${JULIA_DEPOT_PATH:-$ROHSA_REPO/.julia-irgetas}"

echo "job_id=$SLURM_JOB_ID"
echo "host=$(hostname)"
echo "partition=$SLURM_JOB_PARTITION"
echo "config=$ROHSA_CONFIG"
echo "run_dir=$run_dir"
echo "julia_depot=$JULIA_DEPOT_PATH"
date --iso-8601=seconds

# Build the bundled upstream source on Irgetas, but only when the binary is
# missing or older than a source file. Concurrent jobs share this source tree,
# and rebuilding replaces the binary while another job may be starting it.
# After copying a binary from another machine, delete it so it is rebuilt here.
# ROHSA-FITS reads and writes FITS through cfitsio. Here it is a private build (hpc/irgetas/README.md),
# linked with an rpath so the binary still runs after `module purge`.
module purge
module load intel-compilers/2023.2.1
export CFITSIO="${CFITSIO:-$HOME/opt/cfitsio}"
rohsa_src="$ROHSA_REPO/rohsa/upstream/ROHSA-FITS/src"
flock "$rohsa_src/.build.lock" bash -c '
    if [ ! -x "$1/ROHSA" ] || [ -n "$(find "$1" -maxdepth 1 \( -name "*.f" -o -name "*.f90" -o -name "*.h" -o -name Makefile \) -newer "$1/ROHSA")" ]; then
        make -C "$1" clean all OUT=ROHSA LDFLAGS="-L$CFITSIO/lib -Wl,-rpath,$CFITSIO/lib"
    fi' _ "$rohsa_src"

command -v julia >/dev/null || {
    echo "Julia is not on PATH. Follow hpc/irgetas/README.md before submitting." >&2
    exit 2
}

# ROHSA's cost/gradient loop is OpenMP-parallel. Match threads to the Slurm
# allocation; an unset OMP_NUM_THREADS would start one thread per node core.
export OMP_NUM_THREADS="${SLURM_CPUS_PER_TASK:-1}"
# Headroom for automatic arrays on the stack under -fopenmp. Not the cause of
# the earlier segfault at "Start updating last level", which was the 32-bit
# L-BFGS-B workspace overflow (fixed, docs/upstream-prs/rohsa/01-*.md).
ulimit -s unlimited
export OMP_STACKSIZE=256M
echo "omp_threads=$OMP_NUM_THREADS"

srun --ntasks=1 julia --project="$ROHSA_REPO" "$ROHSA_REPO/rohsa/cli/preprocess.jl" --config "$ROHSA_CONFIG"

date --iso-8601=seconds
