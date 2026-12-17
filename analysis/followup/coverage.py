"""Check individual exposure timing at IRSA, NOIRLab and MAST, without conditioning on detection."""

import hashlib
import json
import sys
from pathlib import Path

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.table import Table
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None
OUT = Path(__file__).resolve().parents[2] / "checks/followup"
coord = SkyCoord(84.10967, -24.24487, unit="deg")
urls = {
    "ztf.tbl": "https://irsa.ipac.caltech.edu/ibe/search/ztf/products/sci?POS=84.10967,-24.24487&ct=ipac_table",
    "noirlab.xml": "https://datalab.noirlab.edu/sia/calibrated_all?POS=84.10967,-24.24487&SIZE=0.003",
    "sectors.json": "https://mast.stsci.edu/tesscut/api/v0.1/sector?ra=84.10967&dec=-24.24487",
}


def times(d, where, what):
    t = Time(
        d[what].to_numpy(dtype=float),
        format="jd" if what == "obsjd" else "mjd",
        scale="utc",
        location=EarthLocation.from_geodetic(*where),
    )
    m = t + 0.5 * d.exptime.to_numpy(dtype=float) * u.s
    k = (m.tdb + m.light_travel_time(coord)).jd
    c = np.rint((k - 2459221.60234736) / 2.142776217232898).astype(int)
    d["mid_bjd_tdb"] = k
    d["cycle"] = c
    d["mins"] = 1440 * (k - 2459221.60234736 - 2.142776217232898 * c)
    d["inside"] = abs(d.mins) < 49
    return d


def link(r, size=180):
    f = str(r.filefracday)
    prefix = f"https://irsa.ipac.caltech.edu/ibe/data/ztf/products/sci/{f[:4]}/{f[4:8]}/{f[8:]}/"
    return (
        prefix
        + f"ztf_{f}_{r.field:06d}_{r.filtercode}_c{r.ccdid:02d}_{r.imgtypecode}_q{r.qid}_sciimg.fits?center=84.10967,-24.24487&size={size}arcsec&gzip=false"
    )


if __name__ == "__main__":
    root = Path(sys.argv[1])
    if "--fetch" in sys.argv:
        import requests

        for fn, url in urls.items():
            if not (root / fn).exists():
                r = requests.get(url, timeout=120)
                r.raise_for_status()
                (root / fn).write_bytes(r.content)
    records = [
        dict(name=fn, url=url, sha256=hashlib.sha256((root / fn).read_bytes()).hexdigest())
        for fn, url in urls.items()
    ]
    pd.DataFrame(records).to_csv(OUT / "coverage_sources.csv", index=False)
    z = Table.read(root / "ztf.tbl", format="ascii.ipac").to_pandas()
    z = times(z, (-116.86, 33.36, 1713), "obsjd")
    z["url"] = [link(r) for r in z.itertuples()]
    z = z.sort_values("mid_bjd_tdb")
    show = [
        "filefracday",
        "field",
        "ccdid",
        "qid",
        "filtercode",
        "infobits",
        "obsdate",
        "obsjd",
        "exptime",
        "airmass",
        "seeing",
        "maglimit",
        "mid_bjd_tdb",
        "cycle",
        "mins",
        "inside",
        "url",
    ]
    z[show].to_csv(OUT / "ztf_frames.csv", index=False)
    print("ZTF", len(z), z.expid.nunique(), z.groupby("filtercode").inside.sum())
    print(
        z.loc[
            abs(z.mins) < 65,
            [
                "filefracday",
                "field",
                "ccdid",
                "qid",
                "filtercode",
                "infobits",
                "exptime",
                "airmass",
                "seeing",
                "maglimit",
                "cycle",
                "mins",
            ],
        ]
        .round(3)
        .to_string(index=False)
    )
    n = Table.read(root / "noirlab.xml", format="votable").to_pandas()
    n = times(n, (-70.8065, -30.169, 2200), "mjd_obs")
    fields = [
        "obs_id",
        "instrument_name",
        "prodtype",
        "obs_bandpass",
        "mjd_obs",
        "exptime",
        "mid_bjd_tdb",
        "cycle",
        "mins",
        "inside",
    ]
    n[fields].to_csv(OUT / "noirlab.csv", index=False)
    print(
        "NOIRLab",
        len(n),
        n.obs_id.nunique(),
        n[fields].drop_duplicates("obs_id").round(3).to_string(index=False),
    )
    pd.DataFrame(json.loads((root / "sectors.json").read_text())["results"]).to_csv(
        OUT / "sectors.csv", index=False
    )
