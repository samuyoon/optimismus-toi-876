"""First spatial moments in TESS apertures. Run with cwd in the pixel/prf scratch directory.
Use a shifted copy of the observed image to calibrate the moment. Instrument PRFs are
used only to inject two comparison signals. Units are ppm of aperture light, not of B.
"""

import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io import fits
from pixels import OUT, SEC, apmask
from scipy.ndimage import shift
from scipy.stats import median_abs_deviation

REPO = Path(sys.argv[1]).resolve()
sys.path.insert(0, str(REPO / "analysis"))
from prfmodel import cal, props, sample

P, T, D = 2.142776217232898, 2221.6023473582213, 97.94 / 1440.0
P0, T0, D0 = 29.4829022, 1457.39545, 2.36344 / 24.0


def sep(t, p, e):
    return t - e - np.rint((t - e) / p) * p


def robust(x):
    return median_abs_deviation(x, scale="normal", axis=0, nan_policy="omit")


def sector_data(s, gaia):
    with fits.open(f"pixel/32497972/{s}.fits") as f:
        w, X, Y, pr = props(f)
        z = f[1].data
        sel = (z["QUALITY"] == 0) & np.isfinite(z["TIME"])
        t = z["TIME"][sel].astype(float)
        cube = z["FLUX"][sel].astype(float)
        pm = np.stack([z["POS_CORR1"][sel], z["POS_CORR2"][sel]], axis=1).astype(float)
    if not np.isfinite(pm).any():
        raise ValueError("No motion measurements")
    dt = (np.median(t) + 2457000 - 2451545) / 365.25 + 2000 - 2017.5
    ra = gaia.ra.values + dt * gaia.pmra.values / (3.6e6 * np.cos(np.deg2rad(gaia.dec.values)))
    dec = gaia.dec.values + dt * gaia.pmdec.values / 3.6e6
    ast = np.array(w.world_to_pixel_values(ra, dec)).T
    x, y = ast[0]
    dx, dy = ast[1] - ast[0]
    rho = np.hypot(dx, dy)
    assert 0.48 < rho < 0.9
    radius = np.hypot(X - x, Y - y)
    use = np.isfinite(pm).all(axis=1) & np.isfinite(cube[:, radius < 3.65]).all(axis=1)
    assert use.sum() > 10000
    t, cube, pm = t[use], cube[use], pm[use]
    med = np.nanmedian(cube[::4], axis=0)
    sky = np.nanmedian(med[(radius > 3.6) & (radius < 4.8)])
    a = np.nan_to_num(med - sky)
    b = shift(a, (dy, dx), order=3, mode="nearest")
    # Independent NASA response models are used only to simulate 400 ppm of missing aperture light.
    points, *_ = cal(w, X, Y, pr, ra, dec, med)
    models = [sample(pr, X - xp, Y - yp) for xp, yp in points]
    proj = ((X - x) * dx + (Y - y) * dy) / rho
    for r in [1.9, 2.35, 2.8]:
        mask = apmask(X.shape, x, y, r)
        k = mask > 0
        assert np.isfinite(cube[:, k]).all()

        def centroid(z):
            return (z * mask * proj).sum() / (z * mask).sum()

        ca, cb = centroid(a), centroid(b)
        assert cb - ca > 0.18
        # The first channel measures all aperture light. The next two decompose it.
        # A pure loss on the empirical primary has zero projected B component.
        f = (a * mask).sum()
        B = mask * (proj - ca) / (cb - ca)
        W = np.stack([mask, mask - B, B], axis=2)[k] * 1.0e6 / f
        u = (cube[:, k] - med[k]) @ W
        sim = np.stack([z[k] * f * 0.0004 / (z * mask).sum() for z in models])
        injection = sim @ W
        np.testing.assert_allclose(injection[:, 0], 400.0, atol=1.0e-8)
        quality = np.column_stack([u[:, 0], pm])
        ok = np.all(
            abs(quality - np.median(quality, axis=0)) < 8 * np.maximum(1.0e-10, robust(quality)),
            axis=1,
        )
        yield (
            dict(
                sector=s,
                radius=r,
                separation_pix=rho,
                projected_separation_pix=cb - ca,
                accepted=int(ok.sum()),
                A_to_A=injection[0, 1],
                A_to_B=injection[0, 2],
                B_to_A=injection[1, 1],
                B_to_B=injection[1, 2],
            ),
            t[ok],
            pm[ok],
            u[ok],
            injection,
        )


def windows(t, pm, u, p, e, d, mask, mode="motion", injections=None):
    n = np.rint((t - e) / p).astype(int)
    for cycle in np.unique(n):
        c = e + p * cycle
        take = (abs(t - c) < 2.35 * d) & mask
        if take.sum() < 80:
            continue
        x = (t[take] - c) / d
        if min((x < -0.65).sum(), (x > 0.65).sum(), (abs(x) < 0.5).sum()) < 24:
            continue
        O = abs(x) > 0.65
        tr = np.clip(
            (0.5 - np.abs(x[:, None] + np.linspace(-0.95, 0.95, 20) / (1440 * d))) / 0.105, 0, 1
        ).mean(axis=1)
        G = np.c_[np.ones(len(x)), x]
        if mode == "motion":
            G = np.c_[G, pm[take] - np.mean(pm[take], axis=0)]
        l = np.column_stack([G, -tr])
        if np.linalg.matrix_rank(l) < l.shape[1]:
            continue
        beta = np.linalg.pinv(l)[-1]
        z = u[take]
        res = z[O] - G[O] @ np.linalg.lstsq(G[O], z[O], rcond=None)[0]
        err = robust(res) * np.linalg.norm(beta)
        original = beta @ z
        np.testing.assert_allclose(original[0], original[1] + original[2], atol=1.0e-5)
        if injections is not None:
            for loss in injections:
                # Fixed mask. Linear pixel projection commutes with adding an injected profile.
                np.testing.assert_allclose(
                    beta @ (z - tr[:, None] * loss) - original, loss, atol=1.0e-6
                )
        for j, kind in enumerate(["total", "A", "B"]):
            yield dict(
                cycle=cycle,
                channel=kind,
                n_inside=int((abs(x) < 0.5).sum()),
                depth_ppm=original[j],
                error_ppm=err[j],
            )


def summary(group):
    d = group.depth_ppm.to_numpy()
    err = group.error_ppm.to_numpy()
    v = 1.0 / np.maximum(err, 0.75 * np.median(err)) ** 2
    z = np.average(d, weights=v)
    s = v.sum() ** (-0.5)
    q = ((d - z) ** 2 * v).sum() / (len(d) - 1)
    return dict(events=len(d), ppm=z, formal=s, scatter_scaled=s * max(1, np.sqrt(q)), q=q)


def main():
    manifest = pd.read_csv(REPO / "sources/target_products.csv")
    files = manifest[manifest.file.str.startswith(("pixel/32497972/", "prf/"))]
    assert len(files) == 38
    for z in files.itertuples():
        assert hashlib.sha256(Path(z.file).read_bytes()).hexdigest() == z.sha256_source
    gaia = pd.read_csv(REPO / "gaia/dr4/dr4cone.csv").iloc[:2]
    assert list(gaia.source_id) == [2963392606627366912, 2963392610925224832]
    configs = []
    raw = []
    for s in SEC:
        print("sector", s, flush=True)
        for cfg, t, pm, u, inj in sector_data(s, gaia):
            configs.append(cfg)
            radius = cfg["radius"]
            labels = [
                ("short", 0.0, P, T, D, abs(sep(t, P0, T0)) > 0.15, "motion"),
                ("known", 0.0, P0, T0, D0, abs(sep(t, P, T)) > 0.085, "motion"),
                ("short", 0.0, P, T, D, abs(sep(t, P0, T0)) > 0.15, "time_only"),
            ]
            if radius == 2.35:
                for ph in np.linspace(0.08, 0.92, 43):
                    mask = (abs(sep(t, P0, T0)) > 0.15) & (abs(sep(t, P, T)) > 0.085)
                    labels.append(("offset", round(ph, 3), P, T + ph * P, D, mask, "motion"))
            for tag, ph, p, e, d, mask, mode in labels:
                for row in windows(t, pm, u, p, e, d, mask, mode, inj if ph == 0.50 else None):
                    raw.append(
                        dict(sector=s, radius=radius, signal=tag, phase=ph, mode=mode, **row)
                    )
    pd.DataFrame(configs).to_csv(OUT / "moment_calibration.csv", index=False)
    events = pd.DataFrame(raw)
    events.to_csv(
        OUT / "moment_events.csv.gz", index=False, compression={"method": "gzip", "mtime": 0}
    )
    cols = ["radius", "signal", "phase", "mode", "channel"]
    records = []
    for key, g in events.groupby(cols):
        for label, subset in [("all", g), ("omit108", g[g.sector != 108])]:
            if len(subset) >= 2:
                records.append(dict(zip(cols, key), sample=label, **summary(subset)))
    q = pd.DataFrame(records)
    q.to_csv(OUT / "moment_summary.csv", index=False)
    print(
        q.query('sample=="all" and (signal=="short" or signal=="known") and mode=="motion"')
        .round(2)
        .to_string(index=False)
    )
    print(
        q.query('sample=="all" and signal=="offset"')
        .groupby("channel")
        .ppm.agg(["size", "mean", "std", "min", "max"])
        .round(2)
    )
    print(pd.DataFrame(configs).query("radius==2.35").round(2).to_string(index=False))


if __name__ == "__main__":
    main()
