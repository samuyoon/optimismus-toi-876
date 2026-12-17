"""SkyMapper DR4 and Pan-STARRS DR2 timing and position checks. Compare F to same-band medians.
Use catalog detections only and keep all position matches, with image and quality flags.
"""

import hashlib
import sys
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers
from scipy.stats import median_abs_deviation as mad

iers.conf.auto_download = False
iers.conf.auto_max_age = None
OUT = Path(__file__).resolve().parents[2] / "checks/followup"
pos = SkyCoord(84.10967, -24.24487, unit="deg")


def bary(t):
    jd = (t.tdb + t.light_travel_time(pos)).jd
    n = np.rint((jd - 2459221.60234736) / 2.142776217232898).astype(int)
    a = 1440 * (jd - 2459221.60234736 - n * 2.142776217232898)
    b = 1440 * (jd - 2459221.593152041 - n * 2.142799570536)
    c = 1440 * (jd - 2458439.498049348 - (n + 365) * 2.142776417707643)
    return pd.DataFrame(
        dict(
            utc=t.utc.isot,
            bjd_tdb=jd,
            cycle=n,
            adopted_min=a,
            alt_min=b,
            pixel_min=c,
            nominal=abs(a) < 49,
            inside_all=np.max(abs(np.stack([a, b, c])), axis=0) < 49,
            baseline=np.min(abs(np.stack([a, b, c])), axis=0) > 120,
        )
    )


def match(d, t, cat):
    q = bary(t)
    for s, r in zip(["A", "B"], cat.iloc[:2].itertuples()):
        dt = t.jyear - 2017.5
        ra = r.ra + r.pmra * dt / (3.6e6 * np.cos(np.deg2rad(r.dec)))
        de = r.dec + r.pmdec * dt / 3.6e6
        q[s + "_arcsec"] = (
            SkyCoord(d.ra.to_numpy(), d.dec.to_numpy(), unit="deg")
            .separation(SkyCoord(ra, de, unit="deg"))
            .arcsec
        )
    q["match"] = np.select([q.A_arcsec < 1.5, q.B_arcsec < 1.5], ["A", "B"], default="other")
    return q


def run(repo, root):
    folder = root / "surveys"
    for r in pd.read_csv(OUT / "other_surveys.csv").itertuples():
        assert hashlib.sha256((folder / r.filename).read_bytes()).hexdigest() == r.sha256
    g = pd.read_csv(repo / "gaia/dr4/dr4cone.csv")
    p = pd.read_csv(folder / "panstarrs.csv")
    psite = EarthLocation.from_geodetic(-156.257, 20.707, 3050)
    st = EarthLocation.from_geodetic(149.0661, -31.2733, 1165)
    tp = Time(p.obsTime.values, format="mjd", scale="tai", location=psite)
    a = match(p, tp, g)
    a["survey"] = "Pan-STARRS"
    a["filter"] = p.filterID.map(dict(enumerate("grizy", 1)))
    a["object_id"] = p.objID.astype(str)
    a["image"] = p.imageID.astype(str)
    a["flag1"] = p.infoFlag
    a["flag2"] = p.infoFlag2
    a["flag3"] = p.infoFlag3
    a["psf_quality"] = p.psfQfPerfect
    a["mag"] = -2.5 * np.log10(p.psfFlux.where(p.psfFlux > 0) / 3631.0)
    a["flux"] = p.psfFlux
    a["err_pct"] = p.psfFluxErr / p.psfFlux * 100.0
    nope = (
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
    a["basic_ok"] = (
        (p.psfFlux > 0)
        & (p.psfFluxErr > 0)
        & (a.err_pct < 20)
        & (p.psfQfPerfect >= 0.85)
        & ((p.infoFlag & nope) == 0)
        & ((p.infoFlag2 & (127 | 4096)) == 0)
        & ((p.infoFlag3 & 15) == 0)
    )
    m = pd.read_csv(folder / "sm_times.csv")
    tm = Time(m.date.values, format="mjd", scale="utc", location=st) + m.exp_time.values / 2 * u.s
    sky = pd.concat([m[["image_id", "exp_time", "filter", "img_qual"]], bary(tm)], axis=1)
    sky.to_csv(OUT / "sky_times.csv", index=False)
    print(
        "SkyMapper exposures",
        len(sky),
        "in nominal window",
        int(sky.nominal.sum()),
        "in all three",
        int(sky.inside_all.sum()),
    )
    sm = (
        pd.read_csv(folder / "skymapper.csv")
        .rename(columns={"ra_img": "ra", "decl_img": "dec"})
        .merge(
            m[["image_id", "date", "exp_time", "zp_rms"]],
            how="left",
            on="image_id",
            validate="many_to_one",
        )
    )
    assert sm.date.notna().all()
    ts = Time(sm.date.values, format="mjd", scale="utc", location=st) + sm.exp_time.values / 2 * u.s
    b = match(sm, ts, g)
    b["survey"] = "SkyMapper"
    b["filter"] = sm["filter"]
    b["object_id"] = sm.object_id.astype(str)
    b["image"] = sm.image_id.astype(str)
    b["flag1"] = sm["flags"]
    b["flag2"] = sm.nimaflags
    b["flag3"] = sm.img_qual
    b["mag"] = sm.mag_psf
    b["flux"] = 3631 * 10.0 ** (-0.4 * sm.mag_psf.where(sm.mag_psf.between(0, 35)))
    b["err_pct"] = 100 * np.log(10) * 0.4 * np.hypot(sm.e_mag_psf, sm.zp_rms)
    b["basic_ok"] = (
        (sm["flags"] == 0)
        & (sm.nimaflags == 0)
        & (sm.img_qual == 1)
        & (sm.e_mag_psf > 0)
        & b.flux.notna()
        & (b.err_pct < 20)
    )
    q = pd.concat([a, b], ignore_index=True)
    q = q[q.match != "other"].copy()
    q["nref"] = 0
    for key, d in q.groupby(["survey", "match", "filter"]):
        ref = d[d.baseline & d.basic_ok]
        q.loc[d.index, "nref"] = len(ref)
        if len(ref) < 5:
            continue
        med = ref.flux.median()
        q.loc[d.index, "loss_pct"] = 100 * (1 - d.flux / med)
        q.loc[d.index, "ref_scatter_pct"] = 100 * mad(ref.flux, scale="normal") / med
    q["use"] = q.basic_ok & (q.nref >= 5)
    q.sort_values(["survey", "bjd_tdb", "match"]).to_csv(OUT / "other_epochs.csv", index=False)
    q[q.nominal].sort_values(["survey", "bjd_tdb", "match"]).to_csv(
        OUT / "other_in_window.csv", index=False
    )
    print(
        q.groupby(["survey", "match"])
        .agg(
            n=("image", "size"),
            quality=("basic_ok", "sum"),
            usable=("use", "sum"),
            nominal=("nominal", "sum"),
            all_timing=("inside_all", "sum"),
        )
        .to_string(),
        flush=True,
    )
    print(
        q.loc[
            q.nominal,
            [
                "survey",
                "match",
                "filter",
                "cycle",
                "adopted_min",
                "alt_min",
                "pixel_min",
                "mag",
                "basic_ok",
                "nref",
                "loss_pct",
                "err_pct",
                "ref_scatter_pct",
            ],
        ]
        .round(2)
        .to_string(index=False),
        flush=True,
    )
    w = pd.read_csv(folder / "ps_warps.tsv", sep=r"\s+")
    # The warp filename encodes approximate start time. A screening clock, not final photometry.
    wtimes = Time(w.mjd.values, format="mjd", scale="utc", location=psite)
    warped = pd.concat([w[["shortname", "filter", "mjd", "badflag"]], bary(wtimes)], axis=1)
    warped.to_csv(OUT / "ps_warp_screen.csv", index=False)
    print(
        warped[abs(warped.adopted_min) < 52][
            ["shortname", "filter", "adopted_min", "alt_min", "pixel_min"]
        ]
        .round(1)
        .to_string(index=False)
    )


if __name__ == "__main__":
    run(Path(sys.argv[1]), Path(sys.argv[2]))
