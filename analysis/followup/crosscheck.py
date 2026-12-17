"""Independent meet-in-the-middle count for the largest family of sign patterns."""

import json
import os
from pathlib import Path

import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parents[2] / "checks/followup"
if os.environ.get("OPT_GRID") == "refined":
    OUT = OUT / "refined"


def split_count(mat, M):
    # Evaluating the two halves separately uses a linear sum of signed block terms,
    # independent of the pruning recursion in count.py.
    n = mat.shape[1] // 2
    signed = (1 - 2 * ((np.arange(1 << n)[:, None] >> np.arange(n)) & 1)).astype(float)
    hits = []
    for row in mat:
        p = signed @ row[:n]
        q = signed @ row[n:]
        right_order = np.argsort(q)
        left = np.flatnonzero(p + q.max() >= M)
        if len(left) == 0:
            continue
        j = np.searchsorted(q[right_order], M - p[left], side="left")
        vals = np.concatenate([left[k] + (right_order[s:] << n) for k, s in enumerate(j)])
        hits.append(vals)
    return np.unique(np.concatenate(hits))


if __name__ == "__main__":
    t = pd.read_csv(OUT / "crossing_templates.csv.gz")
    s = json.loads((OUT / "sign_summary.json").read_text())
    found = split_count(t.iloc[:, 6:].values, s["peak"] - s["tolerance"])
    previous = np.loadtxt(OUT / "sign_ids_run.txt", dtype=np.int64)
    np.testing.assert_array_equal(previous, found)
    print("Every identifier agrees:", len(found), flush=True)
    report = {
        "configurations_matched": int(len(found)),
        "split_size": 18,
        "duplicates_in_union": int(len(found) - len(set(found))),
    }
    (OUT / "sign_crosscheck.json").write_text(json.dumps(report, indent=2) + "\n")
