"""Extract a fixed circular aperture from SPOC target pixels, without reading SPOC light curves.
Search the whole interval using a separate, standard implementation in Astropy.
"""

import hashlib
import math
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy.signal import find_peaks, savgol_filter

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "checks/followup"
SEC = [5, 6, 32, 33, 98, 107, 108, 109]


def mad(x):
    return np.median(np.abs(x - np.median(x))) * 1.4826022185


def apmask(shape, x0, y0, radius):
    # Fixed fractional area with a 32 x 32 subsampling grid within each pixel.
    y, x = np.indices(shape)
    k = (np.arange(32) + 0.5) / 32 - 0.5
    rr = (x[:, :, None, None] - x0 + k[:, None]) ** 2 + (y[:, :, None, None] - y0 + k[None, :]) ** 2
    return (rr <= radius**2).mean(axis=(-1, -2))


def rawpix(folder, src, sec, r=1.8):
    fn = Path(folder) / f"pixel/32497972/{sec}.fits"
    meta = src[src.file == f"pixel/32497972/{sec}.fits"].iloc[0]
    assert hashlib.sha256(fn.read_bytes()).hexdigest() == meta.sha256_source
    with fits.open(fn, memmap=True) as f:
        h = f[1].header
        assert f[0].header["TICID"] == 32497972 and f[0].header["SECTOR"] == sec
        d = f[1].data
        t = d["TIME"].astype(float)
        ix = (d["QUALITY"] == 0) & np.isfinite(t)
        cube = d["FLUX"][ix].astype(float)
        mask = apmask(cube.shape[1:], h["1CRPX5"] - 1, h["2CRPX5"] - 1, r)
        y = cube[:, mask > 0] @ mask[mask > 0]
        t = t[ix]
        good = np.isfinite(y) & (y > 0)
        assert good.sum() > 10000 and np.min(np.diff(t[good])) > 0
        return t[good], y[good]


def base(t, y, mask=True):
    # Fit a smooth quadratic in a 24 h moving window on the original two-minute grid.
    # Ignore large outliers in the baseline. Mask only the catalogued 29.48 d series.
    known = (
        (np.abs((t - 1457.39545 + 29.4829022 / 2) % 29.4829022 - 29.4829022 / 2) < 0.15)
        if mask
        else np.zeros(len(t), bool)
    )
    resid = np.full(len(t), np.nan)
    valid = np.zeros(len(t), bool)
    for k in np.split(np.arange(len(t)), np.where(np.diff(t) > 0.075)[0] + 1):
        if len(k) < 500:
            continue
        x = t[k]
        F = y[k] / np.median(y[k])
        j = np.rint((x - x[0]) * 720).astype(int)
        ar = np.arange(j[-1] + 1)
        ok = ~known[k]
        if ok.sum() < 250:
            continue
        for _ in range(3):
            z = np.interp(ar, j[ok], F[ok])
            smooth = savgol_filter(
                z, 721 if len(z) >= 721 else ((len(z) - 1) // 2) * 2 + 1, 2, mode="interp"
            )[j]
            v = 1e6 * (F / smooth - 1)
            sc = mad(v[ok])
            ok = (abs(v - np.median(v[ok])) < 4.5 * sc) & ~known[k]
        resid[k] = v
        valid[k] = ok & (x > x[0] + 0.12) & (x < x[-1] - 0.12)
    use = valid & np.isfinite(resid)
    v = resid[use]
    x = t[use]
    v = v - np.median(v)
    # Estimate six-bin scatter on minimally interrupted 60-min runs.
    g = np.floor((x - x[0]) * 144).astype(int)
    b = np.r_[0, 1 + np.flatnonzero(np.diff(g))]
    counts = np.diff(np.r_[b, len(x)])
    mid = np.add.reduceat(x, b) / counts
    a = np.add.reduceat(v, b) / counts
    m = counts >= 3
    mid = mid[m]
    a = a[m]
    counts = counts[m]
    win = mid[5:] - mid[:-5] < 5.6 / 144
    s = mad(np.convolve(a, np.ones(6) / np.sqrt(6), mode="valid")[win])
    err = max(mad(a), s) * np.sqrt(5 / counts)
    assert np.isfinite(err).all()
    return mid, a, err, use.sum()


def extract(repo, folder):
    src = pd.read_csv(Path(repo) / "sources/target_products.csv")
    frames = []
    sizes = []
    for s in SEC:
        t, f = rawpix(folder, src, s)
        for label, ma in [("masked", True), ("unmasked", False)]:
            x, y, e, n = base(t, f, ma)
            frames.append(pd.DataFrame(dict(sector=s, version=label, time=x, ppm=y, sigma=e)))
            sizes.append(
                dict(
                    sector=s,
                    version=label,
                    good_input=len(t),
                    usable=n,
                    binned=len(x),
                    noise_ppm=np.median(e),
                )
            )
    d = pd.concat(frames)
    d.to_csv(
        OUT / "pixel_photometry.csv.gz", index=False, compression={"method": "gzip", "mtime": 0}
    )
    pd.DataFrame(sizes).to_csv(OUT / "pixel_counts.csv", index=False)
    return d


def scan(args):
    d, variant, sign = args
    tt = d.time.values
    # A common log grid, fixed before checking any peak, 2,910 d reference span.
    N = math.ceil(math.log(30 / 0.42) * 2910 / 0.012) + 1
    grid = np.geomspace(0.42, 30, N)
    widths = np.array([0.75, 1, 1.25, 1.5, 1.75, 2, 2.5, 3, 4]) / 24
    bls = BoxLeastSquares(tt, sign * d.ppm.values, d.sigma.values)
    vals = bls.power(grid, widths, objective="likelihood", method="fast", oversample=6)
    energy = vals.power
    assert np.isfinite(energy).all()
    ix = find_peaks(energy)[0]
    ix = np.unique(np.r_[0, ix, N - 1])
    pick = []
    for i in ix[np.argsort(-energy[ix])]:
        if all(abs(grid[i] / grid[k] - 1) > 3.0e-4 for k in pick):
            pick.append(i)
            if len(pick) == 50:
                break
    df = pd.DataFrame(
        dict(
            search=variant,
            sign=sign,
            rank=np.arange(1, len(pick) + 1),
            period_days=grid[pick],
            epoch_btjd=vals.transit_time[pick],
            width_h=vals.duration[pick] * 24,
            depth_ppm=vals.depth[pick],
            formal_error_ppm=vals.depth_err[pick],
            loglik=energy[pick],
            statistic=np.sqrt(2 * energy[pick]),
            numperiods=N,
        )
    )
    # Record the closest grid bin and best narrow peak as clearly conditional diagnostics.
    near = np.flatnonzero(np.abs(grid / 2.14277622 - 1) < 0.0001)
    j = near[np.argmax(energy[near])]
    neighborhood = dict(
        search=variant,
        sign=sign,
        period_days=grid[j],
        epoch_btjd=vals.transit_time[j],
        width_h=vals.duration[j] * 24,
        depth_ppm=vals.depth[j],
        statistic=np.sqrt(2 * energy[j]),
        higher_bins=int(np.sum(energy > energy[j])),
    )
    # Save maxima in log-period intervals for plotting, plus the entire primary spectrum.
    if variant == "full" and sign == 1:
        np.savez_compressed(OUT / "pixel_spectrum.npz", period=grid, statistic=np.sqrt(2 * energy))
    print("finished", variant, sign, df.iloc[0].to_dict(), neighborhood, flush=True)
    return df, neighborhood


if __name__ == "__main__":
    d = extract(sys.argv[1], sys.argv[2])
    mask = d[d.version == "masked"]
    a = mask[mask.sector != 108]
    variants = [
        (mask, "full", 1),
        (mask, "inverted", -1),
        (a, "omit108", 1),
        (d[d.version == "unmasked"], "unmasked", 1),
    ]
    with ProcessPoolExecutor(4) as pool:
        out = list(pool.map(scan, variants))
    pd.concat([x[0] for x in out]).to_csv(OUT / "pixel_peaks.csv", index=False)
    pd.DataFrame([x[1] for x in out]).to_csv(OUT / "pixel_near.csv", index=False)
