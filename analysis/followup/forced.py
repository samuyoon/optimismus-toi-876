"""Measure the faint neighbor on individual ZTF images regardless of catalog detection.
Exploratory. Flux ratio is internal to each exposure. No color conversion to TESS.
"""

import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates
from scipy.stats import median_abs_deviation as mad

OUT = Path(__file__).resolve().parents[2] / "checks/followup"


def robust(a):
    return mad(a, scale="normal", nan_policy="omit")


def center(x, y, a):
    r = 8
    ix = int(round(x))
    iy = int(round(y))
    u = a[iy - r : iy + r + 1, ix - r : ix + r + 1]
    yy, xx = np.mgrid[iy - r : iy + r + 1, ix - r : ix + r + 1]
    X, Y = x, y
    for k in range(4):
        R = np.hypot(xx - X, yy - Y)
        v = np.where(R <= 5, u - np.median(u[R > 6]), 0.0)
        X = (v * xx).sum() / v.sum()
        Y = (v * yy).sum() / v.sum()
    return X, Y, np.max(u)


def local(A, x, y, dx, dy):
    # Fit an empirical translated primary profile and quadratic sky to a 13x13 patch.
    # Coefficient of the primary profile equals F_neighbor / F_primary.
    ix, iy = round(x + dx), round(y + dy)
    yy, xx = np.mgrid[iy - 6 : iy + 7, ix - 6 : ix + 7]
    u = (xx - (x + dx)).ravel()
    v = (yy - (y + dy)).ravel()
    target = A[yy, xx].ravel()
    shape = map_coordinates(A, [y + v, x + u], order=3, mode="nearest", prefilter=True)
    # A few distant invalid pixels can spoil the global cubic prefilter. Use local interpolation if needed.
    if not np.isfinite(shape).all():
        shape = map_coordinates(A, [y + v, x + u], order=1, mode="nearest")
    # Equal-radius sky is estimated using rotated controls below. Radius>6.2 is omitted.
    keep = np.isfinite(shape + target) & (np.hypot(u, v) < 6.2)
    if keep.sum() < 104:
        return np.nan
    shape = shape - np.median(shape[keep])
    X = np.stack([shape, 1.0 + 0 * u, u, v, u * v, u * u, v * v], axis=1)
    return np.linalg.lstsq(X[keep], target[keep], rcond=None)[0][0]


def evaluate(r, src, root):
    file = root / "stamps" / f"{r.filefracday}.fits"
    if not file.exists() or pd.isna(r.sha256):
        return dict(status="missing")
    assert hashlib.sha256(file.read_bytes()).hexdigest() == r.sha256
    img, h = fits.getdata(file, header=True)
    img = img.astype(float)
    jd = h["OBSJD"] + 0.5 * h["EXPTIME"] / 86400
    dy = Time(jd, format="jd", scale="utc").jyear - 2017.5
    ra = src.ra + src.pmra * dy / (3.6e6 * np.cos(np.deg2rad(src.dec)))
    de = src.dec + src.pmdec * dy / 3.6e6
    (a, b), (c, d) = WCS(h).all_world2pix(np.c_[ra, de], 0)
    radius = np.hypot(c - a, d - b)
    out = dict(
        status="ok", edge_pix=min(a, b, img.shape[0] - b - 1, img.shape[1] - a - 1), sep_pix=radius
    )
    if out["edge_pix"] < radius + 8:
        return {**out, "status": "edge"}
    x, y, peak = center(a, b, img)
    out.update(
        peak=peak, saturate=h["SATURATE"], centroid_offset=np.hypot(x - a, y - b), zp=h["MAGZP"]
    )
    if not np.isfinite(peak + x + y):
        return {**out, "status": "invalid"}
    theta = np.arctan2(d - b, c - a)
    angles = theta + np.arange(16) * np.pi / 8
    vals = np.array([local(img, x, y, radius * np.cos(a), radius * np.sin(a)) for a in angles])
    sky = vals[2:-1]
    ratio = vals[0] - np.nanmedian(sky)
    out.update(
        flux_ratio=ratio,
        raw_ratio=vals[0],
        control_bias=np.nanmedian(sky),
        control_scatter=robust(sky),
        usable_controls=int(np.isfinite(sky).sum()),
    )
    # A diagnostic for the much brighter target in this band. No color term or aperture correction.
    yy, xx = np.indices(img.shape)
    rr = np.hypot(xx - x, yy - y)
    F = np.nansum(img[rr < 6] - np.nanmedian(img[(rr > 7) & (rr < 10)]))
    out.update(primary_instrumental=F * 10 ** (-0.4 * (h["MAGZP"] - 26.0)))
    if r.infobits != 0:
        out["status"] = "metadata flag"
    elif peak >= 0.90 * h["SATURATE"]:
        out["status"] = "near saturation"
    elif out["centroid_offset"] > 0.9:
        out["status"] = "centroid"
    elif not np.isfinite(ratio) or out["usable_controls"] < 10:
        out["status"] = "missing pixels"
    elif not (1 <= r.seeing <= 4):
        out["status"] = "seeing"
    return out


def run(repo, root):
    records = pd.read_csv(OUT / "ztf_frames.csv").merge(
        pd.read_csv(OUT / "stamp_manifest.csv")[["filefracday", "sha256"]],
        on="filefracday",
        how="left",
    )
    src = (
        pd.read_csv(repo / "gaia/dr4/dr4cone.csv")
        .set_index("source_id")
        .loc[[2963392606627366912, 2963392610925224832]]
    )
    data = pd.DataFrame([evaluate(r, src, root) for r in records.itertuples()])
    z = pd.concat([records.drop(columns=["url", "sha256"]), data], axis=1)
    z["alternative_mins"] = 1440 * (z.mid_bjd_tdb - 2459221.593152041185 - 2.142799570536 * z.cycle)
    z["pixel_mins"] = 1440 * (
        z.mid_bjd_tdb - 2458439.498049348 - 2.142776417707643 * (z.cycle + 365)
    )
    # Separate fields and filters so each comparison uses the same detector and passband.
    z["reference"] = False
    z["base_n"] = 0
    for (field, ccd, q, filt), d in z.groupby(["field", "ccdid", "qid", "filtercode"]):
        ref = d[
            (d.status == "ok")
            & (abs(d.mins) > 120)
            & (abs(d.alternative_mins) > 120)
            & (abs(d.pixel_mins) > 120)
        ]
        z.loc[ref.index, "reference"] = True
        z.loc[d.index, "base_n"] = len(ref)
        if len(ref) < 5:
            continue
        norm = ref.flux_ratio.median()
        if norm <= 0:
            continue
        z.loc[d.index, "baseline"] = norm
        z.loc[d.index, "neighbor_loss_pct"] = 100 * (1 - d.flux_ratio / norm)
        z.loc[d.index, "baseline_scatter_pct"] = 100 * robust(ref.flux_ratio) / norm
        z.loc[d.index, "image_scatter_pct"] = 100 * d.control_scatter / norm
        z.loc[d.index, "primary_loss_pct"] = 100 * (
            1 - d.primary_instrumental / ref.primary_instrumental.median()
        )
        z.loc[d.index, "primary_scatter_pct"] = (
            100 * robust(ref.primary_instrumental) / ref.primary_instrumental.median()
        )
    z["passes"] = (z.status == "ok") & z.neighbor_loss_pct.notna()
    z["both_timings"] = (abs(z.mins) < 49) & (abs(z.alternative_mins) < 49)
    z.to_csv(OUT / "ztf_forced.csv", index=False)
    r = z.loc[
        z.inside,
        [
            "filefracday",
            "cycle",
            "mins",
            "alternative_mins",
            "pixel_mins",
            "filtercode",
            "status",
            "base_n",
            "passes",
            "neighbor_loss_pct",
            "baseline_scatter_pct",
            "image_scatter_pct",
            "primary_loss_pct",
            "primary_scatter_pct",
        ],
    ]
    r.to_csv(OUT / "ztf_in_window.csv", index=False)
    print(z.status.value_counts(), flush=True)
    print(r.round(2).to_string(index=False))
    print(
        "Images usable",
        z.passes.sum(),
        "in window",
        (z.inside & z.passes).sum(),
        "cycles",
        z[z.inside & z.passes].cycle.nunique(),
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
