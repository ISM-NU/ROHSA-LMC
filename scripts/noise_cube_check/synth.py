"""Synthetic cubes for the noise-cube check (docs/validation/noise-cube-synthetic-2026-11-29.md).

A truth cube of broad Gaussians only (sigma >= 3 km/s) on a 64 x 64 map with 159 channels of 1 km/s, spatially smooth
parameter fields, brightness up to about 40 K; noise with sigma(x, y, v) = SIGMA0 * (1 + T(x, y, v) / TSYS), T the
noise-free brightness of the voxel; white in space and velocity. Writes, for one truth seed and several noise seeds:
  truth_<t>.fits          noise-free cube
  sigma_<t>.fits          the true noise cube (the cube arm's input)
  scalar_map.fits         constant map SIGMA0 (the scalar arm's input)
  data_<t>_<d>.fits       truth + noise draw d (same draw for both arms)
FITS axes follow ROHSA-FITS: NAXIS1 = x, NAXIS2 = y, NAXIS3 = v (numpy shape (v, y, x)). Only numpy is needed.

Usage: python synth.py <out dir> <truth seed> <first draw> <n draws> [--figure png]
"""
import argparse
import os

import numpy as np

NX = NY = 64
NV = 159
SIGMA0 = 0.24  # K, the noise of faint channels
TSYS = 50.0  # K, brightness at which the noise has doubled
N_COMP = 5
MU0 = np.array([28.0, 55.0, 82.0, 108.0, 132.0])  # channel centres of the five lines
SIG0 = np.array([3.5, 5.5, 7.5, 4.5, 9.0])  # km/s, all >= 3
AMP = np.array([44.0, 48.0, 39.0, 46.0, 32.0])  # K, before the brightness ramp


def smooth_field(rng, n_modes=3):
    """Random field in [-1, 1] on the map from a few cosines of wavelength >= the map size."""
    yy, xx = np.mgrid[0:NY, 0:NX] / (NX - 1.0)
    f = np.zeros((NY, NX))
    for _ in range(n_modes):
        kx, ky = rng.uniform(0.0, 1.0, 2) * 1.5 * np.pi
        f += rng.normal() * np.cos(kx * xx + ky * yy + rng.uniform(0, 2 * np.pi))
    return f / max(np.abs(f).max(), 1e-9)


def truth_cube(seed):
    """Noise-free cube T(v, y, x) and its parameter fields (amp, mu, sig), each (N_COMP, NY, NX)."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:NY, 0:NX] / (NX - 1.0)
    # one brightness ramp for every line, from faint (0.05) to bright (1) across the field, rotated by the seed
    theta = rng.uniform(0, 2 * np.pi)
    ramp = np.clip((xx * np.cos(theta) + yy * np.sin(theta) + 0.7) / 1.7, 0, 1) ** 0.8
    ramp = 0.05 + 0.95 * ramp / ramp.max()
    amp = np.empty((N_COMP, NY, NX)); mu = np.empty_like(amp); sig = np.empty_like(amp)
    for k in range(N_COMP):
        amp[k] = AMP[k] * ramp * (0.6 + 0.4 * smooth_field(rng))
        mu[k] = MU0[k] + 6.0 * smooth_field(rng)
        sig[k] = SIG0[k] * (1.0 + 0.15 * smooth_field(rng))
    v = np.arange(NV, dtype=np.float64)[:, None, None]
    cube = np.zeros((NV, NY, NX))
    for k in range(N_COMP):
        cube += amp[k] * np.exp(-0.5 * ((v - mu[k]) / sig[k]) ** 2)
    return cube, amp, mu, sig


def noise_sigma(truth):
    return SIGMA0 * (1.0 + np.maximum(truth, 0.0) / TSYS)


def card(k, v):
    return f"{k:<8}= {v:>20}".ljust(80)


def write_fits(path, arr):
    """Float32 primary image with only the structural cards; arr has numpy order (..., y, x), NAXIS1 = last axis."""
    shape = arr.shape[::-1]
    h = [card("SIMPLE", "T"), card("BITPIX", "-32"), card("NAXIS", str(len(shape)))]
    h += [card(f"NAXIS{i + 1}", str(n)) for i, n in enumerate(shape)] + ["END".ljust(80)]
    head = "".join(h).encode("ascii")
    head += b" " * (-len(head) % 2880)
    body = np.ascontiguousarray(arr, dtype=">f4").tobytes()
    body += b"\0" * (-len(body) % 2880)
    with open(path, "wb") as f:
        f.write(head + body)


def read_fits(path):
    """Float image written by write_fits or ROHSA-FITS (BITPIX -32 or -64), numpy order."""
    with open(path, "rb") as f:
        raw = f.read()
    cards, pos = {}, 0
    while True:
        c = raw[pos:pos + 80].decode("ascii"); pos += 80
        if c.startswith("END"):
            break
        if "=" in c[:10]:
            cards[c[:8].strip()] = c[10:].split("/")[0].strip()
    pos = -(-pos // 2880) * 2880
    shape = tuple(int(cards[f"NAXIS{i}"]) for i in range(int(cards["NAXIS"]), 0, -1))
    dt = {"-32": ">f4", "-64": ">f8"}[cards["BITPIX"]]
    return np.frombuffer(raw, dtype=dt, count=int(np.prod(shape)), offset=pos).reshape(shape).astype(np.float64)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("truth_seed", type=int); ap.add_argument("first_draw", type=int)
    ap.add_argument("n_draws", type=int); ap.add_argument("--figure")
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    t = a.truth_seed
    truth, amp, mu, sig = truth_cube(1000 + t)
    sigma = noise_sigma(truth)
    write_fits(f"{a.out}/truth_{t}.fits", truth)
    write_fits(f"{a.out}/sigma_{t}.fits", sigma)
    write_fits(f"{a.out}/scalar_map.fits", np.full((NY, NX), SIGMA0))
    for d in range(a.first_draw, a.first_draw + a.n_draws):
        rng = np.random.default_rng(2000 + 100 * t + d)
        write_fits(f"{a.out}/data_{t}_{d}.fits", truth + sigma * rng.standard_normal(truth.shape))
    # Gate: the realised noise over the true sigma has standard deviation 1 in every well-populated bin of T
    d0 = read_fits(f"{a.out}/data_{t}_{a.first_draw}.fits")
    z = ((d0 - truth) / sigma).ravel()
    edges = [0.3, 1, 2, 4, 8, 16, 32]
    which = np.digitize(truth.ravel(), edges)
    for b in range(len(edges) + 1):
        sel = which == b
        if sel.sum() >= 100000:
            print(f"gate truth {t}: T bin {b} ({sel.sum()} voxels) std of noise / sigma = {z[sel].std():.4f}")
    peak = truth.max(axis=0)
    print(f"truth {t}: peak T per pixel {peak.min():.1f}..{peak.max():.1f} K, share of pixels with peak/sigma0 > 70 "
          f"(T > {70 * SIGMA0:.1f} K): {np.mean(peak / SIGMA0 > 70):.2f}; min true sigma {sig.min():.2f} km/s; "
          f"noise factor 1..{(sigma / SIGMA0).max():.2f}")
    if a.figure:
        import matplotlib; matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(2, 3, figsize=(13, 7.5))
        im = ax[0, 0].imshow(truth.sum(0), origin="lower"); ax[0, 0].set_title("integrated truth (K channel)"); plt.colorbar(im, ax=ax[0, 0])
        im = ax[0, 1].imshow(peak, origin="lower"); ax[0, 1].set_title("peak truth T (K)"); plt.colorbar(im, ax=ax[0, 1])
        im = ax[0, 2].imshow((sigma / SIGMA0).max(0), origin="lower"); ax[0, 2].set_title("max noise factor 1 + T/Tsys"); plt.colorbar(im, ax=ax[0, 2])
        d0 = read_fits(f"{a.out}/data_{t}_{a.first_draw}.fits")
        for j, (y, x) in enumerate([(5, 5), (32, 32), (58, 58)]):
            ax[1, j].plot(d0[:, y, x], lw=0.6, label="data"); ax[1, j].plot(truth[:, y, x], "k", lw=1.2, label="truth")
            ax[1, j].set_title(f"pixel x={x}, y={y}"); ax[1, j].set_xlabel("channel (1 km/s)"); ax[1, j].legend()
        fig.tight_layout(); fig.savefig(a.figure, dpi=110)


if __name__ == "__main__":
    main()
