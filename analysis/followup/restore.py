"""Retrieve exact public files in this review. Never substitute a different version.
Use an empty scratch directory or the set of previously verified products.
"""

import argparse
import concurrent.futures
import csv
import hashlib
import tempfile
import time
import urllib.parse
from pathlib import Path

R = Path(__file__).resolve().parents[2]


def valid(p, h):
    return hashlib.sha256(p.read_bytes()).hexdigest() == h


def fetch(job):
    path, url, h, offline = job
    if not path.exists() and not offline:
        import requests

        path.parent.mkdir(exist_ok=True, parents=True)
        for attempt in range(3):
            try:
                with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
                    dest = Path(tmp) / "response"
                    with requests.get(url, stream=True, timeout=(15, 180)) as r:
                        r.raise_for_status()
                        with dest.open("wb") as f:
                            for block in r.iter_content(chunk_size=1024**2):
                                if block:
                                    f.write(block)
                    if not valid(dest, h):
                        raise ValueError("Content changed for " + url)
                    dest.replace(path)
                break
            except requests.RequestException:
                if attempt == 2:
                    raise
                time.sleep(2**attempt)
    if not path.is_file() or not valid(path, h):
        raise ValueError("Missing or changed archive file " + str(path))
    return path


def rows(file):
    with file.open() as f:
        return list(csv.DictReader(f))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scratch", type=Path)
    parser.add_argument("groups", nargs="+", choices=["pixels", "prf", "ztf"])
    parser.add_argument("--offline", action="store_true")
    args = parser.parse_args()
    jobs = []

    def add(file, url, h, host):
        u = urllib.parse.urlsplit(url)
        if not (u.scheme == "https" and u.hostname == host and len(h) == 64):
            raise ValueError("Bad manifest row")
        path = (args.scratch / file).resolve()
        if not path.is_relative_to(args.scratch.resolve()):
            raise ValueError("Unsafe product path")
        jobs.append((path, url, h, args.offline))

    for d in rows(R / "sources/target_products.csv"):
        file = d["file"]
        if "pixels" in args.groups and file.startswith("pixel/32497972/"):
            add(file, d["url"], d["sha256_source"], "stpubdata.s3.amazonaws.com")
        if "prf" in args.groups and file.startswith("prf/"):
            add(file, d["url"], d["sha256_source"], "archive.stsci.edu")
    if "ztf" in args.groups:
        for row in rows(R / "checks/followup" / "stamp_manifest.csv"):
            if not row["filefracday"].isdigit() or row["result"] != "ok":
                raise ValueError(row["filefracday"])
            add(
                "stamps/" + row["filefracday"] + ".fits",
                row["retrieved_url"],
                row["sha256"],
                "irsa.ipac.caltech.edu",
            )
    if len(jobs) != sum(dict(pixels=8, prf=30, ztf=228)[k] for k in set(args.groups)):
        raise ValueError("Incomplete list")
    with concurrent.futures.ThreadPoolExecutor(3) as ex:
        for i, x in enumerate(ex.map(fetch, jobs), 1):
            if i % 25 == 0 or i == len(jobs):
                print("SHA-256 verified", i, "of", len(jobs), flush=True)


if __name__ == "__main__":
    main()
