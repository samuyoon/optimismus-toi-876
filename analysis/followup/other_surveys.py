"""Request public single-epoch photometry and image metadata for the TOI-876 field."""

import csv
import datetime
import hashlib
import sys
from pathlib import Path
from urllib.parse import urlencode

import requests

urls = {
    "panstarrs.csv": "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv?ra=84.10967&dec=-24.24487&radius=0.01&pagesize=20000",
    "skymapper.csv": "https://skymapper.anu.edu.au/sm-cone/public/query?RA=84.10967&DEC=-24.24487&SR=0.01&VERB=3&CATALOG=dr4.photometry&RESPONSEFORMAT=CSV",
    "ps_warps.tsv": "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py?ra=84.10967&dec=-24.24487&filters=grizy&type=warp",
}


def run(root):
    folder = root / "surveys"
    folder.mkdir(exist_ok=True)
    query = "SELECT DISTINCT i.* FROM dr4.images AS i JOIN dr4.photometry AS p ON i.image_id=p.image_id WHERE 1=CONTAINS(POINT('ICRS',p.ra_img,p.decl_img),CIRCLE('ICRS',84.10967,-24.24487,0.01))"
    urls["sm_times.csv"] = "https://api.skymapper.nci.org.au/public/tap/sync/?" + urlencode(
        dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=query)
    )
    for fid in [1, 2, 4]:
        args = dict(
            ra=84.10967,
            dec=-24.24487,
            radius=0.115,
            pagesize=100000,
            columns="[objID,detectID,imageID,filterID,ra,dec,obsTime,expTime,psfFlux,psfFluxErr,psfQfPerfect,psfMajorFWHM,infoFlag,infoFlag2,infoFlag3,zp,airMass,apFlux,apFluxErr]",
        )
        args["filterID"] = fid
        urls[f"field_{fid}.csv"] = (
            "https://catalogs.mast.stsci.edu/api/v0.1/panstarrs/dr2/detection.csv?"
            + urlencode(args)
        )
    report = []
    for name, url in urls.items():
        fn = folder / name
        if not fn.is_file():
            stamp = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
            try:
                res = requests.get(url, timeout=100)
                print(name, res.status_code, len(res.content), res.text[:100], flush=True)
                if not res.ok or b"<html" in res.content[:512].lower():
                    continue
                fn.write_bytes(res.content)
                fn.with_suffix(".utc").write_text(stamp)
            except requests.exceptions.RequestException as exc:
                print("request failed", name, str(exc)[:112], flush=True)
                continue
        report.append(
            [
                name,
                fn.with_suffix(".utc").read_text(),
                hashlib.sha256(fn.read_bytes()).hexdigest(),
                url,
            ]
        )
    with (Path(__file__).resolve().parents[2] / "checks/followup/other_surveys.csv").open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["filename", "query_utc", "sha256", "url"])
        w.writerows(report)


if __name__ == "__main__":
    run(Path(sys.argv[1]))
