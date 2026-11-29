"""Score the noise-cube check (docs/validation/noise-cube-synthetic-2026-11-29.md).

Usage: python score.py <work dir> <out.json> <out.md>
The work dir holds inputs/ (synth.py output) and runs/<arm>/<truth>_<draw>/{out.fits,stdout.log}, arm = scalar | cube.
Numpy only. The rule and the metrics are those of the declaration; nothing here is tuned after seeing a result.
"""
import glob
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from synth import NV, SIGMA0, read_fits  # noqa: E402

CUT = 2.03  # km/s, strict sigma < CUT (channels are 1 km/s)
BRIGHT_SNR = 70.0  # peak S/N (max over channels of the data / SIGMA0) of the bright pixels


def score_run(inputs, arm, t, d, out_fits, log):
    data = read_fits(f"{inputs}/data_{t}_{d}.fits")
    truth = read_fits(f"{inputs}/truth_{t}.fits")
    sigma = read_fits(f"{inputs}/sigma_{t}.fits")
    p = read_fits(out_fits)  # (3N, ny, nx): amplitude, zero-based centre, sigma per Gaussian
    amp, mu, sig = p[0::3], p[1::3], np.maximum(p[2::3], 1e-6)
    inband = (mu >= -0.5) & (mu <= NV - 0.5)
    flux = np.where((amp != 0) & inband, amp * sig * np.sqrt(2 * np.pi), 0.0)  # K km/s, per Gaussian
    narrow = np.where(sig < CUT, flux, 0.0)
    bright = (data.max(axis=0) / SIGMA0) > BRIGHT_SNR
    v = np.arange(NV, dtype=np.float64)[:, None, None]
    model = np.zeros_like(data)
    for k in range(amp.shape[0]):
        model += amp[k] * np.exp(-0.5 * ((v - mu[k]) / sig[k]) ** 2)
    assumed = np.full_like(sigma, SIGMA0) if arm == "scalar" else sigma
    stops = re.findall(r"lbfgsb_stop .*task=(\S+)", open(log).read())
    last = stops[-1] if stops else "none"
    return {
        "arm": arm, "truth": t, "draw": d,
        "narrow_share": float(narrow.sum() / flux.sum()),
        "narrow_share_bright": float(narrow[:, bright].sum() / flux[:, bright].sum()) if bright.any() else None,
        "bright_pixels": int(bright.sum()),
        "chi2_true_per_voxel": float(np.mean(((data - model) / sigma) ** 2)),
        "chi2_assumed_per_voxel": float(np.mean(((data - model) / assumed) ** 2)),
        "model_truth_rms_in_sigma": float(np.sqrt(np.mean(((model - truth) / sigma) ** 2))),
        "components_gt_3sigma0_per_pixel": float(np.mean((amp > 3 * SIGMA0).sum(axis=0))),
        "last_level_stop": last,
    }


def main():
    work, out_json, out_md = sys.argv[1:4]
    rows = []
    for arm in ("scalar", "cube"):
        for fits in sorted(glob.glob(f"{work}/runs/{arm}/*/out.fits")):
            rd = os.path.dirname(fits)
            t, d = os.path.basename(rd).split("_")
            rows.append(score_run(f"{work}/inputs", arm, int(t), int(d), fits, f"{rd}/stdout.log"))
    by = {(r["arm"], r["truth"], r["draw"]): r for r in rows}
    pairs = sorted({(r["truth"], r["draw"]) for r in rows if ("scalar", r["truth"], r["draw"]) in by and ("cube", r["truth"], r["draw"]) in by})
    n = len(pairs)

    def col(arm, key):
        return np.array([by[(arm, t, d)][key] for t, d in pairs], dtype=float)

    res = {"pairs": n, "rows": rows}
    for key in ("narrow_share", "narrow_share_bright", "chi2_true_per_voxel", "model_truth_rms_in_sigma"):
        s, c = col("scalar", key), col("cube", key)
        res[key] = {"scalar_median": float(np.nanmedian(s)), "cube_median": float(np.nanmedian(c)),
                    "cube_lower_in": int(np.sum(c < s)), "of": int(np.sum(np.isfinite(s) & np.isfinite(c)))}
    s, c = col("scalar", "narrow_share"), col("cube", "narrow_share")
    k = int(np.sum(c < s))
    ratio = float(np.median(c) / np.median(s)) if np.median(s) > 0 else float("nan")
    res["rule"] = {"cube_lower_in": k, "pairs": n, "median_ratio_cube_over_scalar": ratio,
                   "verdict": ("removes" if (k >= 14 and ratio <= 0.5) else "no effect" if k <= 10 else "partial")
                   if n == 16 else "incomplete: not 16 pairs"}
    res["chi2_assumed_median"] = {"scalar": float(np.median(col("scalar", "chi2_assumed_per_voxel"))),
                                  "cube": float(np.median(col("cube", "chi2_assumed_per_voxel")))}
    res["stops_not_at_limit"] = sum(1 for r in rows if "EXCEEDS LIMIT" not in r["last_level_stop"])
    json.dump(res, open(out_json, "w"), indent=1)

    L = ["| quantity | scalar sigma0 (median) | true noise cube (median) | cube lower in |", "|---|---|---|---|"]
    names = {"narrow_share": "narrow share, all pixels (sigma < 2.03 km/s)",
             "narrow_share_bright": "narrow share, bright pixels (peak S/N > 70)",
             "chi2_true_per_voxel": "chi2 per voxel against the true noise",
             "model_truth_rms_in_sigma": "model minus truth, rms in true sigma"}
    for key, name in names.items():
        e = res[key]
        L.append(f"| {name} | {e['scalar_median']:.4g} | {e['cube_median']:.4g} | {e['cube_lower_in']} of {e['of']} |")
    L += ["", f"chi2 per voxel against the sigma each arm assumed: scalar {res['chi2_assumed_median']['scalar']:.3f}, "
          f"cube {res['chi2_assumed_median']['cube']:.3f} (medians).",
          f"Rule: cube lower in {k} of {n} pairs, median ratio cube/scalar {ratio:.3g}: {res['rule']['verdict']}.",
          f"Last cube level not stopped at the evaluation limit: {res['stops_not_at_limit']} of {len(rows)} runs.", "",
          "| arm | truth | draw | narrow share | bright | chi2 true | chi2 assumed | model-truth rms |", "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        b = "" if r["narrow_share_bright"] is None else f"{r['narrow_share_bright']:.4f}"
        L.append(f"| {r['arm']} | {r['truth']} | {r['draw']} | {r['narrow_share']:.4f} | {b} | "
                 f"{r['chi2_true_per_voxel']:.4f} | {r['chi2_assumed_per_voxel']:.4f} | {r['model_truth_rms_in_sigma']:.4f} |")
    open(out_md, "w").write("\n".join(L) + "\n")
    print("\n".join(L[:12]))


if __name__ == "__main__":
    main()
