"""Compare the same Pan-STARRS detector exposure with independent reference objects.
Report field-wide fluctuations before inferring any astronomical significance.
"""

import hashlib
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation

OUT = Path(__file__).resolve().parents[2] / "checks/followup"


def mad(x):
    return median_abs_deviation(x, scale="normal", nan_policy="omit")


def clean(p):
    # Keep statistical outlier flags. Excluding them could remove genuine eclipses.
    bad = (
        8
        | 16
        | 32
        | 128
        | 256
        | 1024
        | 2048
        | 4096
        | 8192
        | 32768
        | 65536
        | 131072
        | 536870912
        | 1073741824
    )
    return (
        (p.psfFlux > 0)
        & (p.psfFluxErr > 0)
        & (p.psfFluxErr / p.psfFlux < 0.2)
        & (p.psfQfPerfect >= 0.85)
        & ((p.infoFlag & bad) == 0)
        & ((p.infoFlag2 & (127 | 4096)) == 0)
        & ((p.infoFlag3 & 15) == 0)
    )


def run(root):
    hashes = pd.read_csv(OUT / "other_surveys.csv").set_index("filename")
    dates = pd.read_csv(OUT / "other_epochs.csv")
    dates = dates[(dates.survey == "Pan-STARRS") & dates["filter"].isin(["g", "r", "z"])].copy()
    dates["date"] = dates.utc.str[:10]
    dates = dates[dates.date.isin(dates.loc[dates.nominal, "date"].unique())]
    results = []
    selection = []
    for fid, band in [(1, "g"), (2, "r"), (4, "z")]:
        fname = f"field_{fid}.csv"
        source = root / "surveys" / fname
        assert hashlib.sha256(source.read_bytes()).hexdigest() == hashes.loc[fname].sha256
        raw = pd.read_csv(source)
        assert len(raw) < 100000 and set(raw.filterID) == {fid}
        raw["radius"] = (
            np.hypot((raw.ra - 84.10967) * np.cos(np.deg2rad(-24.24487)), raw.dec + 24.24487) * 3600
        )
        raw["night"] = np.floor(raw.obsTime).astype(int)
        raw["ok"] = clean(raw)
        # One detection per object per image.
        p = raw.sort_values("psfQfPerfect", ascending=False).drop_duplicates(["objID", "imageID"])
        test = dates[dates["filter"] == band]
        # Exclude the entire nights under investigation from all reference medians.
        nights = set(p.loc[p.imageID.isin(test.image), "night"])
        stable = p[p.ok & ~p.night.isin(nights) & (p.psfFluxErr / p.psfFlux < 0.08)]
        stable = stable[(stable.infoFlag3 & 0x01000000) == 0]
        med = stable.groupby("objID").psfFlux.agg(n="size", baseline="median", scatter=mad)
        med = med[(med.n >= 5) & (med.scatter / med.baseline < 0.08)]
        a = p.merge(med, left_on="objID", right_index=True, how="left")
        a["ratio"] = a.psfFlux / a.baseline
        a["mag_base"] = -2.5 * np.log10(a.baseline / 3631.0)
        for im, rows in test.groupby("image"):
            frame = a[a.imageID == im]
            ref = frame[
                (frame.radius > 25)
                & frame.ok
                & frame.ratio.notna()
                & frame.mag_base.between(14.5, 19.5)
            ]
            if ref.empty:
                continue
            for cut, subset in [
                ("full", ref),
                ("near", ref[ref.radius < 180]),
                ("bright", ref[ref.mag_base < 17.5]),
            ]:
                z = subset.ratio.median()
                sig = mad(subset.ratio)
                if len(subset) < 5:
                    continue
                if cut == "full":
                    selection.append(
                        subset[["objID", "imageID", "filterID", "radius", "n", "mag_base", "ratio"]]
                    )
                for v in rows.itertuples():
                    w = frame[frame.objID == int(v.object_id)]
                    assert len(w) == 1
                    x = w.iloc[0]
                    assert np.isclose(v.flux, x.psfFlux)
                    loss = 100 * (1 - x.ratio / z)
                    rerr = 100 * (x.psfFluxErr / x.baseline / z)
                    results.append(
                        dict(
                            utc=v.utc,
                            cycle=v.cycle,
                            date=v.date,
                            match=v.match,
                            band=band,
                            image=im,
                            nominal=v.nominal,
                            inside_all=v.inside_all,
                            offset_min=v.adopted_min,
                            cut=cut,
                            comparisons=len(subset),
                            median_ratio=z,
                            field_loss_pct=100 * (1 - z),
                            field_scatter_pct=100 * sig / z,
                            flagged_by_mean_fit=bool(x.infoFlag3 & 0x01000000),
                            quality=bool(x.ok),
                            reference_n=x.n,
                            raw_loss_pct=100 * (1 - x.ratio),
                            relative_loss_pct=loss,
                            formal_pct_of_baseline=rerr,
                            baseline_scatter_pct=100 * x.scatter / x.baseline,
                        )
                    )
    q = pd.DataFrame(results).sort_values(["utc", "match", "cut"])
    q.to_csv(OUT / "ps1_comparison.csv", index=False)
    pd.concat(selection).to_csv(OUT / "ps1_field_controls.csv", index=False)
    cols = [
        "utc",
        "band",
        "image",
        "nominal",
        "comparisons",
        "field_loss_pct",
        "field_scatter_pct",
        "raw_loss_pct",
        "relative_loss_pct",
        "formal_pct_of_baseline",
        "flagged_by_mean_fit",
    ]
    print(q[(q["match"] == "B") & (q.cut == "full")][cols].round(2).to_string(index=False))
    print(q[(q.image == 83770775) & (q["match"] == "B")].round(3).to_string(index=False))


if __name__ == "__main__":
    run(Path(sys.argv[1]))
