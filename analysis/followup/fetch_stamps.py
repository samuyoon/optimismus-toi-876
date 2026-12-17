"""Download small scientific FITS cutouts only, from IRSA's public ZTF image archive."""

import csv
import hashlib
import io
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.parse import urlsplit

import requests
from astropy.io import fits

OUT = Path(__file__).resolve().parents[2] / "checks/followup"
jobs = list(csv.DictReader((OUT / "ztf_frames.csv").open()))
work = Path(sys.argv[1]) / "stamps"
work.mkdir(exist_ok=True, parents=True)
ts = threading.local()


def run(d):
    file = d["filefracday"]
    assert file.isdigit()
    url = d["url"]
    u = urlsplit(url)
    assert (
        u.hostname == "irsa.ipac.caltech.edu"
        and u.scheme == "https"
        and u.path.startswith("/ibe/data/ztf/products/sci/")
    )
    fn = work / (file + ".fits")
    if not hasattr(ts, "session"):
        ts.session = requests.Session()
    err = ""
    stored = fn.with_suffix(".source")
    if stored.is_file():
        url = stored.read_text().strip()
    if not fn.exists() and "--retry-small" in sys.argv:
        url = url.replace("size=180arcsec", "size=120arcsec")
    if not fn.exists() and "--retry-mid" in sys.argv:
        url = url.replace("size=180arcsec", "size=150arcsec")
    assert url in {d["url"].replace("size=180arcsec", f"size={ns}arcsec") for ns in [120, 150, 180]}
    for attempt in range(3):
        try:
            if fn.exists():
                data = fn.read_bytes()
            else:
                r = ts.session.get(url, timeout=(12, 55))
                r.raise_for_status()
                data = r.content
            if data[:6] != b"SIMPLE":
                raise ValueError(data[:80])
            with fits.open(io.BytesIO(data), memmap=False) as hd:
                if hd[0].data is None or hd[0].data.ndim != 2:
                    raise ValueError("no image")
                if abs(float(hd[0].header["OBSJD"]) - float(d["obsjd"])) > 0.0001:
                    raise ValueError("time mismatch")
                shape = hd[0].data.shape
            if not fn.exists():
                fn.write_bytes(data)
                stored.write_text(url)
            return (
                file,
                "ok",
                len(data),
                hashlib.sha256(data).hexdigest(),
                shape[0],
                shape[1],
                url,
            )
        except Exception as e:
            err = str(e)[:90]
            if "404" in err or "403" in err or "401" in err:
                break
            time.sleep(1 + 2 * attempt)
    return (file, err, 0, "", 0, 0, url)


if __name__ == "__main__":
    with (OUT / "stamp_manifest.csv").open("w") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerow(["filefracday", "result", "bytes", "sha256", "rows", "cols", "retrieved_url"])
        with ThreadPoolExecutor(3) as pool:
            for i, out in enumerate(pool.map(run, jobs), 1):
                w.writerow(out)
                h.flush()
                if i % 20 == 0 or out[1] != "ok":
                    print(i, out[:3], flush=True)
