#!/bin/bash -l
#SBATCH -J nc-check
#SBATCH -p ZEN4
#SBATCH -N 1
#SBATCH -c 32
#SBATCH --mem=64G
#SBATCH -t 04:00:00
#SBATCH -o logs/nc-check-%j.out
# Noise-cube check on Irgetas (docs/validation/noise-cube-synthetic-2026-11-29.md).
# Layout of the submit directory (made by the caller): src_new/ (vendored ROHSA-FITS src of the branch),
# src_base/ (the same tree before the noise-cube patch), scripts/ (this directory), logs/.
# Steps: build both with ifort; inputs for 2 truths x 8 noise draws; 16 pairs of runs (scalar sigma0 and true noise
# cube), one thread each; checks (old input unchanged byte for byte, thread-count independence of the cube arm); score.
set -uo pipefail
cd "$SLURM_SUBMIT_DIR"
_u=$-; set +u; [ -n "${MODULEPATH:-}" ] && type module >/dev/null 2>&1 || source /etc/profile
module load intel-compilers/2023.2.1; [[ $_u == *u* ]] && set -u
export CFITSIO=$HOME/opt/cfitsio
export LIBRARY_PATH=$CFITSIO/lib${LIBRARY_PATH:+:$LIBRARY_PATH}
export LD_LIBRARY_PATH=$CFITSIO/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}
PY="$HOME/rohsa-fits-check/venv/bin/python"
for v in new base; do
  (cd src_$v && make -s clean >/dev/null; make -s OUT=rohsa > build.log 2>&1) || { cat src_$v/build.log; exit 1; }
done
ls -la src_new/rohsa src_base/rohsa
mkdir -p inputs runs
for t in 1 2; do "$PY" -I scripts/synth.py inputs $t 0 8 | tee -a inputs/synth.log; done

export OMP_NUM_THREADS=1
: > tasks.txt
for t in 1 2; do for d in 0 1 2 3 4 5 6 7; do for arm in scalar cube; do
  echo "src_new/rohsa inputs $arm $t $d runs/$arm/${t}_$d" >> tasks.txt
done; done; done
xargs -P "$SLURM_CPUS_PER_TASK" -L 1 bash scripts/run_one.sh < tasks.txt
grep -L "rc 0" runs/*/*/wall.txt

# Old inputs unchanged: the scalar arm with the base build gives the same bytes as the patched build.
bash scripts/run_one.sh src_base/rohsa inputs scalar 1 0 checks/base_scalar_1_0
cmp checks/base_scalar_1_0/out.fits runs/scalar/1_0/out.fits && echo "BYTE_IDENTICAL base vs patched, scalar noise map"
# Thread count: the cube arm gives the same bytes on 4 threads as on 1.
OMP_NUM_THREADS=4 bash scripts/run_one.sh src_new/rohsa inputs cube 1 0 checks/cube_1_0_t4
cmp checks/cube_1_0_t4/out.fits runs/cube/1_0/out.fits && echo "BYTE_IDENTICAL cube arm, 4 threads vs 1"

"$PY" -I scripts/score.py . results.json results.md
echo done
