# Noise cube on synthetic broad-line cubes (2026-11-29)

Status: results, not independently reviewed. The declaration (Question to Limits) was committed before any fit and is
unchanged; the results follow it. Validation evidence.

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

Job 57917 (Irgetas, ifort 2023.2, 32 runs of one thread, 3 minutes). Full tables: `noise-cube-synthetic-2026-11-29-tables/results.md`
and `results.json`. Gate passed: in every bin of T with at least 100000 voxels the realised noise over the true sigma has
standard deviation 0.997 to 1.003; the smallest true width is 3.10 km/s (truth 1) and 3.19 km/s (truth 2).

**Verdict by the declared rule: no effect.** The cube arm has the lower narrow share in 6 of 16 pairs (the rule needs
at least 14 for "removes", and calls at most 10 "no effect"), and the median ratio cube over scalar is 1.01. [measured]

| quantity (medians over 16 pairs) | scalar sigma0 | true noise cube | cube lower in |
|---|---|---|---|
| narrow share, all pixels (sigma < 2.03 km/s) | 0.00643 | 0.00647 | 6 of 16 |
| narrow share, bright pixels (peak S/N > 70) | 0.00583 | 0.00435 | 6 of 16 |
| chi2 per voxel against the true noise | 0.8622 | 0.8615 | 13 of 16 |
| model minus truth, rms in true sigma | 0.3422 | 0.3385 | 14 of 16 |

chi2 per voxel against the noise each arm assumed: scalar 1.021, cube 0.862 (medians); the scalar arm's value is
above 1 in the bright voxels, as expected. Every level of all 32 runs
(192 of 192) stopped at the evaluation limit, none at convergence, so both arms are compared at the same unconverged
budget; the "no effect" verdict holds only at that budget.

**The artefact share is unstable between noise draws, and the noise weight does not touch that.** In both arms the
narrow share of one truth ranges over two to three orders of magnitude between noise draws: truth 1 from 0.002 to
0.123 (scalar) and 0.004 to 0.133 (cube); truth 2 from 0.0000 to 0.056 (scalar) and 0.0001 to 0.051 (cube). The same
draws are high in both arms (truth 1 draw 1: 0.123 scalar, 0.133 cube; truth 2 draw 6: 0.056 and 0.051). The draw
decides how much narrow column ROHSA invents; the arm does not. So the sign count above is dominated by that shared
draw effect and says little beyond "no consistent shift"; the pair medians are within 1% of each other. The bright
pixels show the same picture (median 0.0058 against 0.0044, also 6 of 16 pairs; one draw dominates the spread).
[measured]

What the cube does change here is the fit quality, a little: chi2 against the true noise and the distance of the model
from the noise-free truth are lower with the true noise in 13 and 14 of 16 pairs, by under 1% in the medians
(0.8622 to 0.8615 and 0.3422 to 0.3385). Descriptive, no rule was declared for them.

**Checks in the same job.** (i) The scalar arm of pair (1, 0) with the build from before the patch and the patched
build (both ifort) gives identical output bytes. (ii) The cube arm of pair (1, 0) on 4 threads gives the same bytes as
on 1. Both passed (`BYTE_IDENTICAL` in the job log).

**What this says and does not say.** With white noise that grows with brightness (up to a factor 1.8), weighting by the
true noise does not reduce the narrow column that ROHSA puts into a cube with no narrow line, within these two
truths. [inferred] The artefact here is draw-to-draw noise fitting that the per-voxel weight does not remove. It does not follow
that brightness-dependent noise is irrelevant for a real cube: the limits above (white noise, factor at most 1.8, two
truths, ROHSA-FITS coarse rule, exact sigma) still hold.
