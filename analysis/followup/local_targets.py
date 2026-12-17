"""Rebuild the local comparison sample from MIT's two-minute lists and fetch TESS light curves.
Run in the hydrated science checkout. Verify the saved metadata against the prior
manifest unless starting a new selection with --refresh. These stars never enter the search.
"""

import hashlib
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord

sys.path.insert(0, str(Path("analysis").resolve()))
import getlc

out = Path(__file__).resolve().parents[2] / "checks/followup"
freeze = out / "local_products.csv"
cache = Path("local_lists")
tic = 32497972


def choose(r):
    url = "https://tess.mit.edu/public/target_lists/2m/all_targets_S%03d_v1.csv" % r.sector
    f = cache / url.rsplit("/", 1)[1]
    if not f.is_file():
        res = requests.get(url, timeout=60)
        res.raise_for_status()
        f.write_bytes(res.content)
    h = hashlib.sha256(f.read_bytes()).hexdigest()
    t = pd.read_csv(f, comment="#")
    t.columns = [c.strip() for c in t.columns]
    t = t[(t.Camera == r.camera) & (t.CCD == r.ccd)]
    assert (t.TICID == tic).any() and t.TICID.is_unique
    a = t[t.TICID == tic].iloc[0]
    t = t[t.Tmag.between(8.0, 13.5)].copy()
    t["arcmin"] = (
        SkyCoord(float(a.RA), float(a.Dec), unit="deg")
        .separation(SkyCoord(t.RA.to_numpy(), t.Dec.to_numpy(), unit="deg"))
        .arcmin
    )
    t = t[t.arcmin.between(3, 90)].sort_values(["arcmin", "TICID"]).head(20)
    rows = []
    for v in t.itertuples():
        fn = r.file.replace("%016d" % tic, "%016d" % v.TICID)
        assert int(fn.split("-")[2]) == v.TICID
        rows.append(
            dict(
                tic=v.TICID,
                sector=r.sector,
                camera=r.camera,
                ccd=r.ccd,
                tmag=v.Tmag,
                arcmin=v.arcmin,
                file=fn,
                url=getlc.url(fn),
                list_url=url,
                list_sha256=h,
            )
        )
    return rows


def get(row):
    p = Path("data") / str(row["tic"]) / (str(row["sector"]) + ".npz")
    if not p.exists():
        getlc.fetch(row["file"])
    row["available"] = p.is_file()
    if p.is_file():
        with np.load(p) as z:
            m = json.loads(str(z["meta"]))
            assert [m[k] for k in ["TICID", "SECTOR", "CAMERA", "CCD"]] == [
                row[k] for k in ["tic", "sector", "camera", "ccd"]
            ]
            row["sha256"] = str(z["sha256"])
            row["url"] = str(z["url"])
            assert row.get("original_sha", row["sha256"]) == row["sha256"]
    return row


def run():
    cache.mkdir(exist_ok=True)
    s = pd.read_csv("sources/survey_products.csv")
    targets = s[s.tic == tic].sort_values("sector")
    with ThreadPoolExecutor(4) as pool:
        files = [f for q in pool.map(choose, list(targets.itertuples())) for f in q]
        print(pd.DataFrame(files).groupby("sector").arcmin.agg(["min", "max", "size"]), flush=True)
        if "--refresh" not in sys.argv:
            older = pd.read_csv(freeze)
            assert [(x["tic"], x["sector"], x["list_sha256"]) for x in files] == list(
                zip(older.tic, older.sector, older.list_sha256)
            )
            for x, v in zip(files, older.itertuples()):
                if v.available:
                    x["original_sha"] = v.sha256
        new = pd.DataFrame(list(pool.map(get, files)))
    print(new.groupby("sector")["available"].agg(["sum", "size"]))
    if "--refresh" in sys.argv:
        new.to_csv(freeze, index=False)
    else:
        assert list(new.available) == list(older.available)


if __name__ == "__main__":
    run()
