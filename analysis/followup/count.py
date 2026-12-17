"""Count the UNION of sign assignments that reach at least one threshold.
Run in disposable clone after signscan.py. Every maximum is over that star's full grid.
"""

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from signscan import MODE, OUT, bins

EPS = 1.0e-10


def passes(c, threshold):
    # Reference orientation of c gives dot(c,sign)=sum(abs(c)).
    # Reversing term j uses 2*abs(c[j]) of the excess above threshold.
    target = (np.abs(c).sum() - threshold + EPS) / 2
    if target < 0:
        return set()
    initial = sum(1 << j for j, v in enumerate(c) if v < 0)
    terms = sorted((abs(v), 1 << j) for j, v in enumerate(c) if abs(v) <= target)
    good = set()

    def rec(beg, code, avail):
        good.add(code)
        for j in range(beg, len(terms)):
            cost, bit = terms[j]
            if cost > avail:
                break
            rec(j + 1, code ^ bit, avail - cost)

    rec(0, initial, target)
    return good


def bruteforce(mat, threshold):
    # Independent vectorized check for n<=20.
    cols = mat.shape[1]
    hit = []
    for base in range(0, 1 << cols, 16384):
        stop = min(1 << cols, base + 16384)
        labels = np.arange(base, stop)
        signs = (1 - 2 * ((labels[:, None] >> np.arange(cols)) & 1)).astype(float)
        hit.extend(labels[(signs @ mat.T).max(axis=1) >= threshold - EPS].tolist())
    return set(hit)


def validate(repo):
    p = np.load(OUT / "sign_grid.npz")
    (t, y, s, w), (f, nb, width), groups = bins()
    np.testing.assert_array_equal(f, p["freq"])
    checks = []
    for kind, key in [("observed", "actual"), ("inverted", "inverted")]:
        if MODE == "refined":
            with np.load(Path(repo) / "checks/grid_refined.npz") as zr:
                assert zr["subdivisions"] == 10
                z = {"freq": f, "score": zr[kind]}
                np.testing.assert_array_equal(
                    f[::10], np.load(Path(repo) / "checks/grid_observed.npz")["freq"]
                )
        else:
            z = np.load(Path(repo) / "checks" / ("grid_" + kind + ".npz"))
        np.testing.assert_array_equal(z["freq"], f)
        delta = abs(p[key] - z["score"])
        assert z["score"].argmax() == p[key].argmax()
        checks.append(
            dict(
                test=kind,
                compared=len(f),
                max_abs_difference=float(delta.max()),
                median_abs_difference=float(np.median(delta)),
                peak_abs_difference=float(abs(z["score"].max() - p[key].max())),
                n_absdiff_gt_0p001=int(np.sum(delta > 0.001)),
            )
        )
    cross = pd.read_csv(OUT / "crossing_templates.csv.gz", engine="c")
    coeff = cross[[f"b{j}" for j in range(36)]].values
    g = groups[0]
    expected = []

    def dev(mask):
        return np.bincount(g[mask], weights=y[mask] * w[mask], minlength=36)

    total = dev(np.ones(len(t), bool))
    for r in cross.itertuples(index=False):
        k = r.index
        step = nb[k]
        ix = np.floor(((t - t[0]) * f[k] % 1) * step).astype(int)
        window = ((ix - r.phase_bin) % step) < r.width
        W = w[window].sum()
        A = W / w.sum()
        assert W > w.sum() * 0.23 * r.width / step
        expected.append((A * total - dev(window)) / np.sqrt(W * (1 - A)))
    np.testing.assert_allclose(np.stack(expected), coeff, rtol=1.0e-9, atol=1.0e-10)
    assert abs(p["actual"].max() - cross.actual.max()) < EPS
    assert np.sum(p["bound"] >= 7.44) == len(cross["index"].unique())
    return p, checks, cross, coeff, groups


def evaluate(p, checks, cross, coeff, groups):
    # Fixed reported comparison uses the unflipped double-precision maximum.
    threshold = p["actual"].max()
    assert threshold > 7.44 + EPS
    report = dict(
        peak=float(threshold),
        period_days=float(1 / p["freq"][np.argmax(p["actual"])]),
        frequencies=len(p["freq"]),
        valid_templates=int(p["ntests"].sum()),
        candidates_screened=len(coeff),
        grid_checks=checks,
        tolerance=EPS,
    )
    report["tests"] = []
    table = pd.read_csv(OUT / "sign_blocks.csv")
    rows = []
    for name, key in [("gap_0.4d", "run"), ("gap_1d", "long"), ("sector", "whole")]:
        lab = table[key].values
        M = coeff @ np.eye(int(lab.max() + 1))[lab]
        n = M.shape[1]
        touched = set()
        allhits = 0
        nst = 0
        for i, c in enumerate(M):
            hits = passes(c, threshold)
            if hits:
                nst += 1
                allhits += len(hits)
                touched |= hits
                rows.append(
                    dict(
                        unit=name,
                        row=i,
                        index=int(cross.iloc[i]["index"]),
                        n_assignment=len(hits),
                        bound=np.abs(c).sum(),
                        unflipped=c.sum(),
                    )
                )
        assert 0 in touched
        if n <= 20:
            assert touched == bruteforce(M, threshold)
        with open(OUT / f"sign_ids_{key}.txt", "w") as out:
            for v in sorted(touched):
                print(v, file=out)
        prob = len(touched) / (1 << n)
        report["tests"].append(
            dict(
                unit=name,
                blocks=n,
                unique_signs=len(touched),
                configurations=1 << n,
                qualifying_templates=nst,
                crossings_with_multiplicity=allhits,
                single_target=prob,
                bonferroni_779=min(1.0, 779 * prob),
                direct_crosscheck=n <= 20,
            )
        )
    pd.DataFrame(rows).to_csv(OUT / "sign_hits_per_template.csv", index=False)
    print(json.dumps(report, indent=2))
    (OUT / "sign_summary.json").write_text(json.dumps(report, indent=2) + "\n")


if __name__ == "__main__":
    evaluate(*validate(sys.argv[1]))
