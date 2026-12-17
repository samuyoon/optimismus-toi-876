"""Run from a disposable copy of the public repository. Use hash-locked NASA products."""

import concurrent.futures as cf
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path("analysis").resolve()))
import getlc


def fetch(row):
    path = Path("data") / row["tic"] / (row["sector"] + ".npz")
    if not path.is_file():
        if (
            not row["file"].startswith("tess")
            or not row["file"].endswith("-s_lc.fits")
            or "/" in row["file"]
        ):
            raise ValueError(row)
        getlc.fetch(row["file"])
    if not path.is_file():
        return "missing", str(path)
    with np.load(path, allow_pickle=False) as z:
        md = json.loads(str(z["meta"]))
        if (
            str(z["sha256"]) != row["sha256"]
            or int(md["TICID"]) != int(row["tic"])
            or int(md["SECTOR"]) != int(row["sector"])
        ):
            return "mismatch", str(path)
    return "verified", str(path)


if __name__ == "__main__":
    from collections import Counter

    targets = {x["tic"] for x in csv.DictReader(open("survey/top_peaks.csv"))}
    files = [x for x in csv.DictReader(open("sources/survey_products.csv")) if x["tic"] in targets]
    assert len(files) == 4314 and len(targets) == 779
    counts = Counter()
    t = time.time()
    with cf.ThreadPoolExecutor(6) as pool:
        for j, (s, p) in enumerate(pool.map(fetch, files), 1):
            counts[s] += 1
            if s != "verified":
                print(s, p, flush=True)
            if j % 100 == 0 or j == len(files):
                print(j, dict(counts), round(time.time() - t, 1), "s", flush=True)
    if counts["verified"] != len(files):
        sys.exit(1)
