"""Retrieve the public inputs. Usage from the repository root: python -m analysis.archives.fetch"""

import csv
import hashlib
import io
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import requests

from . import CACHE, SOURCES, read, require


def download(entry):
    url = entry["url"]
    require(url.startswith("https://"), "Expected an HTTPS archive URL")
    for attempt in range(3):
        try:
            if entry["file"] == "lco_frame_index.csv":
                from analysis.lcofield import frame_index
                return frame_index(url)
            if entry["mast_request"]:
                response = requests.post(url, data={"request": entry["mast_request"]}, timeout=(15, 120))
            else:
                headers = {"Accept": "application/json"} if entry["file"] == "ch5deg.json" else {}
                response = requests.get(url, headers=headers, timeout=(15, 120))
            response.raise_for_status()
            return response.content
        except requests.RequestException:
            if attempt == 2:
                raise
            time.sleep(2**attempt)


def sorted_csv_sha256(raw):
    # TAP does not guarantee row order. Retain the header and every duplicate.
    reader = csv.reader(io.StringIO(raw.decode("utf-8"), newline=""))
    buf = io.StringIO(newline="")
    writer = csv.writer(buf, lineterminator="\n")
    writer.writerow(next(reader))
    writer.writerows(sorted(reader))
    return hashlib.sha256(buf.getvalue().encode()).hexdigest()


def check(entry, raw):
    if hashlib.sha256(raw).hexdigest() == entry["sha256"]:
        require(len(raw) == int(entry["bytes"]), entry["file"])
        return "identical"
    if entry["sorted_csv_sha256"] and sorted_csv_sha256(raw) == entry["sorted_csv_sha256"]:
        return "identical CSV rows"
    raise ValueError(f"{entry['file']} differs from the December 2026 snapshot")


def obtain(entry):
    relative = Path(entry["file"])
    require(not relative.is_absolute() and ".." not in relative.parts, str(relative))
    path = CACHE / relative
    raw = path.read_bytes() if path.exists() else download(entry)
    result = check(entry, raw)
    if not path.exists():
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(raw)
    print(relative, result, flush=True)


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(obtain, read(SOURCES)))
