"""Date-stamped duplicate check. No accounts. Do not redistribute full catalogs."""

import datetime
import hashlib
import sys
from pathlib import Path
from urllib.parse import urlparse

import pandas as pd
import requests
from astropy.coordinates import SkyCoord

OUT = Path(__file__).resolve().parents[2] / "checks/followup"
S = Path(sys.argv[1])
work = Path(sys.argv[2]) / "catalogs"
work.mkdir(parents=True, exist_ok=True)
inputs = pd.read_csv(S / "sources/catalog_checks.csv").iloc[:4].copy()
log = []
matches = []
for q in inputs.itertuples():
    url = q.url
    assert urlparse(url).hostname in [
        "exofop.ipac.caltech.edu",
        "exoplanetarchive.ipac.caltech.edu",
    ]
    stamp = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    r = requests.get(url, timeout=120)
    r.raise_for_status()
    if b"<html" in r.content[:500].lower():
        raise ValueError("HTML returned")
    p = work / q.local_source
    p.write_bytes(r.content)
    d = pd.read_csv(p, low_memory=False)
    print(q.catalog, len(d), list(d.columns)[:12], flush=True)
    if "TIC ID" in d:
        nearby = d["TIC ID"].isin([32497972, 32497970, 708386557, 708386547])
        period = "Period (days)"
        nm = "TOI" if "TOI" in d else "CTOI" if "CTOI" in d else "cTOI" if "cTOI" in d else "TIC ID"
        tic = "TIC ID"
    else:
        coords = SkyCoord(d.ra.to_numpy(dtype=float), d.dec.to_numpy(dtype=float), unit="deg")
        radius = coords.separation(SkyCoord(84.10967, -24.24487, unit="deg")).arcsec
        d["sep_arcsec"] = radius
        nearby = radius <= 120.0
        period = "pl_orbper"
        nm = "toi" if "toi" in d else "pl_name"
        tic = "tid" if "tid" in d else "tic_id"
    assert len(d) > 4000
    if "TIC ID" in d:
        scope = "four TIC IDs in the field"
    else:
        scope = "120 arcsec from TIC 32497972"
    log.append(
        dict(
            catalog=q.catalog,
            query_utc=stamp,
            server_date=r.headers.get("Date"),
            scope=scope,
            rows=len(d),
            matches=int(nearby.sum()),
            sha256=hashlib.sha256(r.content).hexdigest(),
            url=url,
        )
    )
    for _, row in d[nearby].iterrows():
        print(row[[nm, tic, period]].to_dict(), flush=True)
        matches.append(
            dict(
                catalog=q.catalog,
                id=row[nm],
                tic=row[tic],
                period_days=row[period],
                ratio_to_short_period=row[period] / 2.142776217232898,
            )
        )
pd.DataFrame(log).to_csv(OUT / "duplicate_queries.csv", index=False)
pd.DataFrame(matches).to_csv(OUT / "catalog_matches.csv", index=False)
