"""Pure-Python offline recount. Inspect every partition reached by a 0.01 d gap sweep.
No raw identifiers, network, external packages or compiled code required. A new count
is done from the block contributions. The full scan is necessary to audit their completeness.
"""

import csv
import gzip
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "checks/followup"


def partitions(table):
    # Adjacent runs may be joined across smaller gaps. Sectors are never joined.
    d = {}
    for cents in range(40, 601):
        edges = [
            i
            for i in range(1, len(table))
            if table[i]["sector"] != table[i - 1]["sector"]
            or float(table[i]["start"]) - float(table[i - 1]["end"]) > cents / 100
        ]
        key = (0, *edges, len(table))
        d.setdefault(key, []).append(cents)
    for p, grid in d.items():
        yield p, min(grid) / 100, max(grid) / 100


def unions(templates, threshold):
    # Sort large terms first. Discard a prefix only if even the best assignment
    # to all remaining blocks cannot make the total cross the threshold.
    seen = set()
    nhit = 0
    total = 0
    for c in templates:
        order = sorted(range(len(c)), key=lambda x: abs(c[x]), reverse=True)
        # A remaining score bound provides a branch-and-bound proof for each discarded subtree.
        upper = [0.0] * (len(c) + 1)
        for i in range(len(c) - 1, -1, -1):
            upper[i] = upper[i + 1] + abs(c[order[i]])
        if upper[0] < threshold:
            continue

        def visit(i, score, mask):
            nonlocal total
            if score + upper[i] < threshold:
                return
            if i == len(c):
                seen.add(mask)
                total += 1
                return
            j = order[i]
            visit(i + 1, score + c[j], mask)
            visit(i + 1, score - c[j], mask | (1 << j))

        before = total
        visit(0, 0.0, 0)
        nhit += int(total > before)
    assert 0 in seen
    return len(seen), nhit, total


def compute():
    output = []
    for name, src in [("original", SRC), ("refined", SRC / "refined")]:
        j = json.loads((src / "sign_summary.json").read_text())
        with gzip.open(src / "crossing_templates.csv.gz", "rt") as h:
            rows = list(csv.DictReader(h))
        with (src / "sign_blocks.csv").open() as h:
            runs = list(csv.DictReader(h))
        assert len(rows) == j["candidates_screened"] and len(runs) == 36
        mat = [[float(row[f"b{k}"]) for k in range(36)] for row in rows]
        for r, v in zip(rows, mat):
            assert abs(math.fsum(v) - float(r["actual"])) < 1.0e-9
            assert abs(math.fsum(map(abs, v)) - float(r["upper"])) < 1.0e-9
        threshold = max(map(math.fsum, mat))
        assert abs(threshold - j["peak"]) < 1.0e-10
        for edges, lo, hi in partitions(runs):
            coeff = [[math.fsum(row[a:b]) for a, b in zip(edges, edges[1:])] for row in mat]
            n = len(edges) - 1
            count, nbox, nraw = unions(coeff, j["peak"] - j["tolerance"])
            p = count / (1 << n)
            if n in (36, 20, 8):
                expected = next(q for q in j["tests"] if q["blocks"] == n)
                assert (count, nbox, nraw) == (
                    expected["unique_signs"],
                    expected["qualifying_templates"],
                    expected["crossings_with_multiplicity"],
                )
                assert math.isclose(p, expected["single_target"], abs_tol=1.0e-16)
                assert math.isclose(min(1, 779 * p), expected["bonferroni_779"], abs_tol=1.0e-15)
                print(
                    name,
                    n,
                    "blocks,",
                    count,
                    "of",
                    1 << n,
                    "adjusted",
                    format(min(1, 779 * p), ".8g"),
                    flush=True,
                )
            output.append(
                dict(
                    grid=name,
                    min_gap_days=lo,
                    max_gap_days=hi,
                    blocks=n,
                    passing=count,
                    possible=1 << n,
                    passing_boxes=nbox,
                    with_multiplicity=nraw,
                    one_star=p,
                    adjusted=min(1.0, 779 * p),
                    resolution=min(1.0, 779 / (1 << n)),
                )
            )
    return output


if __name__ == "__main__":
    rows = compute()
    fname = SRC / "gap_sensitivity.csv"
    if "--write" in sys.argv:
        with fname.open("w") as h:
            w = csv.DictWriter(h, fieldnames=list(rows[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    else:
        with fname.open() as h:
            existing = list(csv.DictReader(h))
        assert existing == [{k: str(v) for k, v in r.items()} for r in rows]
        print("PASS. All", len(rows), "rows agree with the archived coefficient tables.")
