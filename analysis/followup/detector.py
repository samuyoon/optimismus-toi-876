"""Exposure-matched control stars on the same TESS CCD, and instrumental channels.
Run in the disposable, populated survey checkout. No period search in this test.
A positive coefficient means a decrease, including for motion and background.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation

OUT = Path(__file__).resolve().parents[2] / "checks/followup"
TIC = 32497972
P, E = 2.142776217232898, 2221.6023473582213
FIELDS = ["SAP_FLUX", "PDCSAP_FLUX", "SAP_BKG", "POS_CORR1", "POS_CORR2"]


def get(row):
    with np.load(f"data/{row.tic}/{row.sector}.npz") as z:
        meta = json.loads(str(z["meta"]))
        assert str(z["sha256"]) == row.sha256
        assert [meta[k] for k in ("SECTOR", "CAMERA", "CCD", "TICID")] == [
            row.sector,
            row.camera,
            row.ccd,
            row.tic,
        ]
        frame = pd.DataFrame(
            {k: z[k].astype(float) for k in FIELDS + ["TIME", "CADENCENO", "QUALITY"]}
        )
    frame = (
        frame[(frame.QUALITY == 0) & np.isfinite(frame.TIME)].set_index("CADENCENO").sort_index()
    )
    assert frame.index.is_unique
    return meta, frame


def template(dt):
    t = dt[:, None] + np.linspace(-0.9, 0.9, 10)
    return np.mean(np.clip((97.94 / 2 - abs(t)) / (97.94 * 0.105), 0.0, 1.0), axis=1)


def scatter(v):
    return median_abs_deviation(v, scale="normal", nan_policy="omit")


def estimate(t, series, fractional=True):
    good = np.isfinite(series)
    if good.sum() < 0.90 * len(series):
        return None
    x = t[good]
    y = series[good]
    if (abs(x) < 49).sum() < 30 or (x < -65).sum() < 35 or (x > 65).sum() < 35:
        return None
    if fractional:
        med = np.median(y[abs(x) > 65])
        if not med > 0:
            return None
        y = 1.0e6 * (y / med - 1.0)
    a = np.stack([np.ones(x.shape), x / 240, -template(x)], axis=1)
    c = np.linalg.inv(a.T @ a)
    v = c @ (a.T @ y)
    err = scatter(y - a @ v) * np.sqrt(c[2, 2])
    if not np.isfinite(err) or err <= 0:
        return None
    return float(v[-1]), float(err), int(len(x))


def process(s, primary, controls):
    meta, q = get(primary)
    mask = (
        abs((q.TIME - (2458457.39545 - 2457000) + 29.4829022 / 2) % 29.4829022 - 29.4829022 / 2)
        > 0.15
    )
    q = q[mask].dropna(subset=FIELDS[:2])
    time = q.TIME.to_numpy()
    f = [q[k].to_numpy() for k in FIELDS]
    others, locations = [], []
    for row in controls.itertuples():
        m, df = get(row)
        ang = 3600 * np.hypot(
            (m["RA_OBJ"] - meta["RA_OBJ"]) * np.cos(np.deg2rad(meta["DEC_OBJ"])),
            m["DEC_OBJ"] - meta["DEC_OBJ"],
        )
        locations.append(
            dict(
                sector=s,
                camera=primary.camera,
                ccd=primary.ccd,
                tic=row.tic,
                tm=m["TESSMAG"],
                approx_arcmin=ang / 60,
                include=ang > 120,
            )
        )
        if ang > 120:
            others.append((row.tic, df.reindex(q.index)[FIELDS[:2]].to_numpy()))
    measurements = []
    raw = []
    for offset in np.r_[0.0, np.arange(3, 30) / 32.0]:
        cycles = np.rint((time - E) / P - offset).astype(int)
        delta = (time - E - (cycles + offset) * P) * 1440
        for c in np.unique(cycles):
            ix = np.flatnonzero((cycles == c) & (abs(delta) < 240))
            t = delta[ix]
            if len(t) < 100:
                continue
            for j, label in enumerate(FIELDS):
                v = estimate(t, f[j][ix], j < 2)
                if v is None:
                    continue
                row = dict(
                    sector=s,
                    camera=primary.camera,
                    ccd=primary.ccd,
                    phase=offset,
                    cycle=c,
                    channel=label,
                    depth=v[0],
                    scale=v[1],
                    cadences=v[2],
                )
                if j < 2:
                    vals = []
                    for tid, z in others:
                        w = estimate(t, z[ix, j])
                        if w is None:
                            continue
                        vals.append(w[0])
                        if offset == 0:
                            raw.append(
                                dict(
                                    sector=s,
                                    cycle=c,
                                    channel=label,
                                    control_tic=tid,
                                    depth=w[0],
                                    scale=w[1],
                                    cadences=w[2],
                                )
                            )
                    if len(vals) < 5:
                        continue
                    row.update(
                        control=np.median(vals),
                        ncontrols=len(vals),
                        control_scatter=scatter(vals),
                        difference=v[0] - np.median(vals),
                    )
                measurements.append(row)
    return locations, measurements, raw


def pooled(g, k):
    w = g.scale.values**-2
    y = g[k].to_numpy()
    avg = np.average(y, weights=w)
    var = np.average((y - avg) ** 2, weights=w) / (len(g) - 1)
    return {k: avg, k + "_se": np.sqrt(var), k + "_positive": np.sum(y > 0)}


def run():
    files = pd.read_csv("sources/survey_products.csv")
    files = files[files.tic.isin(pd.read_csv("survey/top_peaks.csv").tic.unique())]
    local = "--local" in sys.argv
    prefix = "local" if local else "detector"
    if local:
        nearby = pd.read_csv(OUT / "local_products.csv")
        files = pd.concat([files[files.tic == TIC], nearby[nearby.available]], ignore_index=True)
    loc = []
    events = []
    raw = []
    for r in files[files.tic == TIC].sort_values("sector").itertuples():
        control = files[
            (files.sector == r.sector)
            & (files.camera == r.camera)
            & (files.ccd == r.ccd)
            & (files.tic != TIC)
        ].sort_values("tic")
        l, e, w = process(r.sector, r, control)
        loc += l
        events += e
        raw += w
        print(r.sector, len(control), len(e), flush=True)
    pd.DataFrame(loc).to_csv(OUT / f"{prefix}_stars.csv", index=False)
    pd.DataFrame(raw).to_csv(OUT / f"{prefix}_references.csv", index=False)
    df = pd.DataFrame(events)
    df.to_csv(
        OUT / f"{prefix}_events.csv.gz", index=False, compression=dict(method="gzip", mtime=0)
    )
    results = []
    for (phi, channel), d in df.groupby(["phase", "channel"]):
        for sel, g in [("all", d), ("without108", d[d.sector != 108])] + list(d.groupby("sector")):
            if len(g) < 2:
                continue
            unit = (
                "ppm"
                if channel in FIELDS[:2]
                else ("electrons/s" if channel == "SAP_BKG" else "pixels")
            )
            summary = dict(
                phase=phi,
                channel=channel,
                sample=str(sel),
                unit=unit,
                n=len(g),
                **pooled(g, "depth"),
            )
            if channel in FIELDS[:2]:
                summary.update(
                    min_controls=g.ncontrols.min(),
                    max_controls=g.ncontrols.max(),
                    **pooled(g, "control"),
                    **pooled(g, "difference"),
                )
            results.append(summary)
    res = pd.DataFrame(results)
    res.to_csv(OUT / f"{prefix}_summary.csv", index=False)
    omitted = []
    raw = pd.DataFrame(raw)
    for label in FIELDS[:2]:
        used = raw[raw.channel == label]
        q = df[(df.phase == 0) & (df.channel == label)].copy()
        for tid in sorted(used.control_tic.unique()):
            med = used[used.control_tic != tid].groupby(["sector", "cycle"]).depth.median()
            sub = q.copy()
            sub["control"] = [med.loc[(e.sector, e.cycle)] for e in q.itertuples()]
            sub["difference"] = sub.depth - sub.control
            omitted.append(
                dict(
                    omitted_tic=int(tid),
                    channel=label,
                    n=len(sub),
                    **pooled(sub, "control"),
                    **pooled(sub, "difference"),
                )
            )
    pd.DataFrame(omitted).to_csv(OUT / f"{prefix}_omitted.csv", index=False)
    print(
        res[(res.phase == 0) & res["sample"].isin(["all", "without108"])]
        .round(7)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run()
