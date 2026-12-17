"""Three alternative timing solutions applied to the same archival Gaia DR4 visits."""

import ast
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.stats import median_abs_deviation as mad

OUT = Path(__file__).resolve().parents[2] / "checks/followup"


def byband(raw, band, tic):
    name = band + "_obs_time"
    q = raw.dropna(subset=[name, band + "_flux", band + "_flux_error"]).copy()
    t = Time(q[name].values + 2455197.5, format="jd", scale="tcb").tdb.jd
    C = np.rint((t - 2459221.60234736) / 2.142776217232898).astype(int)
    delta = (
        np.array(
            [
                t - 2459221.60234736 - C * 2.142776217232898,
                t - 2459221.593152041185 - C * 2.142799570536,
                t - 2458439.498049348 - (C + 365) * 2.142776417707643,
            ]
        )
        * 1440
    )
    flags = np.array([ast.literal_eval(k) for k in q.phot_ccd_proc_flags])
    xp = np.array([ast.literal_eval(k) for k in q.xp_ccd_info_flags])
    ok = (q.g_n_obs >= 5).values.copy()
    fl = q[band + "_flux"].values
    err = q[band + "_flux_error"].values
    ok &= (err > 0) & (fl > 0) & (err / fl < 0.20)
    if band != "g":
        i = 0 if band == "bp" else 1
        # Exclude disabled calibration, CCD problems, satellite events and unrecoverable truncation.
        # Preserve observations flagged as outliers (bit 7) so as not to veto eclipses.
        veto = sum(1 << b for b in [0, 1, 3, 5, 8, 13])
        ok &= ((flags[:, 10 + i] & veto) == 0) & ((xp[:, i] & 3) == 0)
    else:
        ok &= err / fl < 0.05
    safe = (np.min(abs(delta), axis=0) > 120) & ok
    med = np.median(fl[safe])
    sig = 100 * mad(fl[safe], scale="normal") / med
    return pd.DataFrame(
        dict(
            tic=tic,
            band=band,
            transit_id=q.transit_id.values,
            bjd_tdb=t,
            cycle=C,
            fit_min=delta[0],
            alternate_min=delta[1],
            pixel_min=delta[2],
            basic_good=ok,
            inside_all=(np.max(abs(delta), axis=0) < 49),
            inside_nominal=(abs(delta[0]) < 49),
            baseline=safe,
            n_reference=safe.sum(),
            loss_pct=100 * (1 - fl / med),
            formal_pct=100 * err / med,
            scatter_pct=sig,
            flags_af_or_xp=[
                str(tuple(map(int, r[1:10]))) if band == "g" else str(int(r[10 + i])) for r in flags
            ],
        )
    )


def main(repo):
    g = []
    for tic, name in [(32497972, "target"), (32497970, "neighbor")]:
        raw = pd.read_csv(Path(repo) / "gaia/dr4" / (name + ".csv"))
        for b in ("g", "bp", "rp"):
            g.append(byband(raw, b, tic))
    d = pd.concat(g)
    d.to_csv(OUT / "gaia_band_timing.csv", index=False)
    k = d[d.basic_good & d.inside_all]
    print(
        k[
            [
                "tic",
                "band",
                "cycle",
                "fit_min",
                "alternate_min",
                "pixel_min",
                "loss_pct",
                "scatter_pct",
                "formal_pct",
                "n_reference",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )
    k.to_csv(OUT / "gaia_stable.csv", index=False)
    print("Hours use same approximate 98-minute window, regardless of shape.")


if __name__ == "__main__":
    main(sys.argv[1])
