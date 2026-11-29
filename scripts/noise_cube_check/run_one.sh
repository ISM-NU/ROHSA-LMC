#!/usr/bin/env bash
# One ROHSA-FITS run of the noise-cube check.
# Usage: run_one.sh <ROHSA binary> <inputs dir> <arm: scalar|cube> <truth> <draw> <run dir>
# Production-like settings (N 16, lambda 10, lambda_var_sig 0, 800 evaluations per level, norm_var true), as the
# reference tile config of the LMC runs; the arm only changes the noise input (scalar: constant map SIGMA0;
# cube: the true noise cube). One OpenMP thread per run, set by OMP_NUM_THREADS. NG and MAXITER override N and the
# evaluation limit for smoke tests only.
set -euo pipefail
BIN=$(realpath "$1"); I=$(cd "$2" && pwd); arm=$3; t=$4; d=$5; rd=$6
mkdir -p "$rd"; rd=$(cd "$rd" && pwd)
if [[ $arm == scalar ]]; then noise="filename_noise = '$I/scalar_map.fits'"; else noise="filename_noise_cube = '$I/sigma_$t.fits'"; fi
cat > "$rd/parameters.txt" <<P
&user_parameters
    filename = '$I/data_${t}_${d}.fits'
    ,fileout = '!$rd/out.fits'
    ,timeout = '$rd/timestep.dat'
    ,$noise
    ,n_gauss = ${NG:-16}
    ,lambda_amp = 10.0d0
    ,lambda_mu = 10.0d0
    ,lambda_sig = 10.0d0
    ,lambda_var_amp = 0.0d0
    ,lambda_var_mu = 0.0d0
    ,lambda_var_sig = 0.0d0
    ,amp_fact_init = 0.66d0
    ,sig_init = 4.0d0
    ,lb_sig_init = 1.0d0
    ,ub_sig_init = 12.0d0
    ,lb_sig = 1.0d0
    ,ub_sig = 100.0d0
    ,init_option = 'mean'
    ,maxiter_init = 15000
    ,maxiter = ${MAXITER:-800}
    ,m = 10
    ,noise = .true.
    ,regul = .true.
    ,descent = .true.
    ,lstd = 1
    ,ustd = 20
    ,iprint = 0
    ,iprint_init = 0
    ,save_grid = .false.
    ,norm_var = .true.
    /
P
cd "$rd"
s=$(date +%s); rc=0
"$BIN" "$rd/parameters.txt" > stdout.log 2> stderr.log || rc=$?
echo "wall_s $(( $(date +%s) - s )) rc $rc threads ${OMP_NUM_THREADS:-NA} host $(hostname)" > wall.txt
