"""Read public product listings solely for TIC 32497972 in Sector 110."""

import datetime
import hashlib
import sys
from pathlib import Path
from xml.etree import ElementTree as ET

import pandas as pd
import requests

OUT = Path(__file__).resolve().parents[2] / "checks/followup"
cache = Path(sys.argv[1]) / "s110"
cache.mkdir(exist_ok=True)
urls = {
    "SPOC": "https://stpubdata.s3.amazonaws.com/?list-type=2&prefix=tess/public/tid/s0110/0000/0000/3249/7972/",
    "QLP": "https://archive.stsci.edu/hlsps/qlp/s0110/0000/0000/3249/7972/hlsp_qlp_tess_ffi_s0110-0000000032497972_tess_v01_llc.fits",
    "TESS-SPOC": "https://archive.stsci.edu/hlsps/tess-spoc/s0110/target/0000/0000/3249/7972/hlsp_tess-spoc_tess_phot_0000000032497972-s0110_tess_v1_lc.fits",
}
rows = []
for key, url in urls.items():
    now = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds")
    r = requests.get(url, timeout=75)
    result = "inconclusive"
    raw = r.content
    if key == "SPOC" and r.ok:
        vals = [v.text for v in ET.fromstring(raw).iter() if v.tag.endswith("}Key")]
        result = " | ".join(vals) if vals else "no keys at prefix"
    elif r.ok and raw.startswith(b"SIMPLE"):
        result = "FITS file present"
    elif r.status_code == 404:
        result = "file not found at this URL"
    (cache / (key + ".bin")).write_bytes(raw)
    print(key, r.status_code, len(raw), result, flush=True)
    rows.append(
        dict(
            dataset=key,
            url=url,
            utc=now,
            http=r.status_code,
            result=result,
            sha256=hashlib.sha256(raw).hexdigest(),
        )
    )
pd.DataFrame(rows).to_csv(OUT / "sector110_inventory.csv", index=False)
