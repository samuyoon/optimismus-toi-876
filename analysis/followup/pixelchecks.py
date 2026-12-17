"""Conditional diagnostics using the historical timing and a separate photometric extraction."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
from pixels import OUT, SEC, base, rawpix


def integrated_trapezoid(delta, duration=97.94):
    r = delta[:, None] + np.linspace(-4.75, 4.75, 20)
    return np.mean(np.clip((duration * 0.5 - np.abs(r)) / (0.105 * duration), 0, 1), axis=1)


def fit(frame, offset=0.0):
    t = frame.time.values
    P = 2.142776217232898
    E = 2221.6023473582213 + P * offset
    n = np.rint((t - E) / P).astype(int)
    x = (t - E - n * P) * 1440.0
    use = abs(x) < 240.0
    rows = []
    bins = []
    for k in np.unique(n[use]):
        ix = (n == k) & use
        minute = x[ix]
        flux = frame.ppm.values[ix]
        noise = frame.sigma.values[ix]
        cover = abs(minute) < 49
        if cover.sum() < 6 or (minute < -65).sum() < 7 or (minute > 65).sum() < 7:
            continue
        shape = integrated_trapezoid(minute)
        A = np.c_[np.ones(len(minute)), minute / 240.0, -shape]
        B = A / noise[:, None]
        z = np.linalg.lstsq(B, flux / noise, rcond=None)[0]
        err = np.sqrt(np.linalg.inv(B.T @ B)[-1, -1])
        rows.append(
            dict(
                sector=int(frame.sector.values[ix][0]),
                cycle=k,
                offset=offset,
                n=len(flux),
                core=int(cover.sum()),
                depth=z[-1],
                error=err,
            )
        )
        out = abs(minute) > 65.0
        bg = np.linalg.lstsq(B[out, :2], flux[out] / noise[out], rcond=None)[0]
        y = flux - A[:, :2] @ bg
        for m, u, e in zip(minute, y, noise):
            bins.append(dict(minute=m, relative_ppm=u, sigma=e, cycle=k))
    return pd.DataFrame(rows), pd.DataFrame(bins)


def combine(d):
    w = 1.0 / d.error.values**2
    mu = np.average(d.depth, weights=w)
    s = 1 / np.sqrt(w.sum())
    q = np.sum(w * (d.depth - mu) ** 2) / (len(d) - 1)
    return dict(
        windows=len(d),
        depth_ppm=mu,
        formal_error=s,
        scaled_ppm=s * max(1, np.sqrt(q)),
        dimmer=(d.depth > 0).sum(),
    )


def main(repo, folder):
    ref = pd.read_csv(Path(repo) / "sources/target_products.csv")
    primary = pd.read_csv(OUT / "pixel_photometry.csv.gz").query('version=="masked"').copy()
    history = []
    summary = []
    sectors = []
    for r in (1.3, 1.8, 2.4):
        blocks = []
        for sec in SEC:
            t, f = rawpix(folder, ref, sec, r)
            u, y, e, _ = base(t, f)
            blocks.append(pd.DataFrame(dict(sector=sec, time=u, ppm=y, sigma=e)))
        d = pd.concat(blocks)
        if r == 1.8:
            np.testing.assert_allclose(
                primary[["time", "ppm", "sigma"]].values,
                d[["time", "ppm", "sigma"]].values,
                atol=1.0e-6,
            )
        for shift in (0.0, 0.5):
            v, b = fit(d, shift)
            v["radius"] = r
            history.append(v)
            for label, sub in [
                ("all", v),
                ("without_108", v[v.sector != 108]),
                ("even", v[v.cycle % 2 == 0]),
                ("odd", v[v.cycle % 2 != 0]),
                ("old", v[v.sector <= 33]),
                ("recent", v[v.sector > 33]),
            ]:
                summary.append(dict(radius=r, offset=shift, selection=label, **combine(sub)))
            if r == 1.8 and shift == 0:
                for sec, part in v.groupby("sector"):
                    sectors.append(dict(sector=sec, **combine(part)))
                b["phasebin"] = np.floor((b.minute + 5) / 10).astype(int) * 10
                folded = []
                for center, bb in b.groupby("phasebin"):
                    if abs(center) > 180:
                        continue
                    w = 1 / bb.sigma**2
                    flux = np.average(bb.relative_ppm, weights=w)
                    err = (
                        np.sqrt(np.sum((w * (bb.relative_ppm - flux)) ** 2))
                        / w.sum()
                        * np.sqrt(len(bb) / (len(bb) - 1))
                    )
                    folded.append(
                        dict(minute=center, flux_ppm=flux, scatter_error_ppm=err, n=len(bb))
                    )
                pd.DataFrame(folded).to_csv(OUT / "pixel_fold.csv", index=False)
    pd.concat(history).to_csv(OUT / "pixel_events.csv", index=False)
    pd.DataFrame(sectors).to_csv(OUT / "pixel_sectors.csv", index=False)
    sm = pd.DataFrame(summary)
    sm.to_csv(OUT / "pixel_depths.csv", index=False)
    print(
        sm[(sm.selection == "all") | ((sm.radius == 1.8) & (sm.offset == 0))]
        .round(2)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main(*sys.argv[1:])
