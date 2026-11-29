# Noise cube on synthetic broad-line cubes (2026-11-29)

Status: declaration (written and committed before any fit of the check; results are added below it). Validation
evidence once the results section is filled. Not independently reviewed.

## Question

ROHSA's data term weights each pixel by one noise level, `1 / sigma(x, y)^2`. The patch `0016` adds an input
`filename_noise_cube` that weights every voxel by `1 / sigma(x, y, v)^2` (`rohsa/README.md`, "Noise cube"). When the
real noise is larger in bright channels, the scalar weight overweights bright voxels, and the fit can spend extra
Gaussians on noise there. On a cube that contains no narrow line at all, what does the true noise cube change?

The check has a known answer: the truth holds broad Gaussians only, so any column in narrow Gaussians is an artefact.

## Design (declared)

Everything below is made by `scripts/noise_cube_check/` (`synth.py`, `run_one.sh`, `job.sbatch`, `score.py`).

- **Truth.** 64 x 64 pixels, 159 channels of 1 km/s. Five Gaussians per pixel, centres near channels 28, 55, 82,
  108, 132, widths 3.5, 5.5, 7.5, 4.5, 9 km/s (times a smooth factor within 15%), so every true width is at least
  3 km/s. Amplitude, centre (plus or minus 6 km/s) and width are smooth random fields (three cosines, wavelength at
  least the map size). One brightness ramp multiplies all amplitudes, so the peak brightness per pixel runs from
  about 2 K to about 39 K (truth 1) and 31 K (truth 2). Two truths (seeds 1 and 2); `synth.py` prints the shares of
  pixels above peak S/N 70.
- **Noise.** `sigma(x, y, v) = 0.24 K * (1 + T(x, y, v) / 50 K)`, T the noise-free brightness of that voxel, Gaussian,
  independent between voxels. 0.24 K is the noise of faint channels and 50 K the brightness at which the noise has
  doubled: parameters of the test, in the form of a radiometer law, not a measurement. Eight noise draws per truth;
  both arms of a pair fit the same draw.
- **Arms.** Same data, same settings; only the noise input differs. Scalar: a constant noise map of 0.24 K. Cube: the
  true noise cube.
- **Settings.** The reference-tile settings of the LMC runs: N = 16, lambda_amp = lambda_mu = lambda_sig = 10,
  lambda_var_sig = 0, `amp_fact_init` 0.66, `sig_init` 4, `lb_sig_init` 1, `ub_sig_init` 12, `lb_sig` 1, `ub_sig` 100,
  800 evaluations per level, m = 10, `norm_var` true, negatives kept. Build: this branch's ROHSA-FITS tree with
  ifort 2023.2 (the cluster build), one OpenMP thread per run. The fits go straight to the binary; the wrapper path
  is covered by the tests.
- **Metrics** (`score.py`, per run).
  1. Narrow share: model column of Gaussians with sigma < 2.03 km/s over the model column of all Gaussians, column of
     a Gaussian = `a sigma sqrt(2 pi)`, Gaussians with a = 0 or a centre outside the band left out. Primary: all
     pixels. Secondary: pixels whose data peak S/N (max over channels of the data over 0.24 K) exceeds 70. Because no
     narrow line exists, this share is an artefact by construction.
  2. chi2 per data voxel against the true noise cube (the common yardstick for both arms), and against the noise
     each arm assumed (the scalar arm exceeds 1 by construction in bright voxels). The model is the unwindowed sum
     of the fitted Gaussians (ROHSA's plus or minus 5 sigma window cuts less than 4e-6 of the amplitude).
  3. Descriptive, no rule: rms of (model minus noise-free truth) in true sigma, number of Gaussians with amplitude
     above 3 x 0.24 K per pixel, and whether the last cube level stopped at the evaluation limit.
- **Gate before any comparison.** The realised noise (data minus truth) over the true sigma has standard deviation
  1.00 +- 0.01 in each bin of T (edges 0.3, 1, 2, 4, 8, 16, 32 K) that holds at least 100000 voxels, and the smallest
  true width is at least 3 km/s (both in the `synth.py` log). If this fails, the inputs are wrong and no fit is scored.
- **Checks in the same job.** (i) The scalar arm of pair (1, 0) with the build from before the patch gives the same
  output bytes as the patched build. (ii) The cube arm of pair (1, 0) on 4 threads gives the same bytes as on 1.

## Rule (declared)

Unit of analysis: the 16 pairs (2 truths x 8 draws). The draws of one truth share the truth field, so the pairs are
not 16 independent samples of "the sky"; the sign count below is about noise draws given these two truths.

Primary quantity: narrow share over all pixels, pair by pair, scalar minus cube.

- **The true noise cube removes most of the artefact** if the cube arm has the lower share in at least 14 of 16 pairs
  (one-sided sign test p = 0.002) and the ratio of the medians (cube over scalar) is at most 0.5.
- **No effect** if the cube arm is lower in at most 10 of 16 pairs.
- **Partial** otherwise; the numbers are reported without a verdict word.

The bright-pixel share and the chi2 numbers are reported next to the verdict without their own rule. The check does
not say whether the scalar arm's extra narrow column is the whole story for any real cube.

## Limits (declared)

- White noise in space and velocity. Real interferometer noise is correlated over a few pixels and channels, and the
  coarse-level noise rule (`sqrt(sum sigma^2) / N_children`, per channel for a cube) assumes independent pixels. This
  test cannot say what a cube does under correlated noise.
- The noise in the test follows the voxel's own brightness; a real brightness-dependent sigma would be built from a
  smoothed brightness, which changes within a line profile less.
- The cube arm is given the exact noise. A real cube would carry an estimated sigma(x, y, v); its error is not tested.
- Two truths, one map size, one S/N range, ROHSA-FITS with its coarse-noise rule. Nothing here transfers as a number
  to another cube.
- The level-0 fit of the mean spectrum and the initial spectrum are unweighted in both arms, as before.

## Results

Not yet run.
