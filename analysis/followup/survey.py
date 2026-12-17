"""Compute a matched opposite-sign control for every unique star in the discovery cohort.
Run in a throwaway clone of the referenced commit with all input NPZ files.
"""

import argparse
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.signal import find_peaks

sys.path.insert(0, str(Path("analysis").resolve()))
import seek
from checktop import robust, score

ROOT = Path(__file__).resolve().parents[2]
tops = pd.read_csv("survey/top_peaks.csv")
targets = tops.drop_duplicates("tic").set_index("tic")
files = pd.read_csv("sources/survey_products.csv")
sources = {
    int(t): {str(int(x.sector)): x.sha256 for x in z.itertuples()} for t, z in files.groupby("tic")
}
assert (
    len(tops) == 785
    and len(targets) == 779
    and sum(map(lambda t: len(sources[t]), targets.index)) == 4314
)
assert tops.groupby("tic")[["P", "bls", "rad"]].nunique().max().max() == 1
ref = targets.loc[32497972].bls
assert abs(ref - 7.44624900818) < 1.0e-7


def ready(t):
    return {p.stem for p in Path(f"data/{t}").glob("*.npz")} == sources[t].keys()


def topsearch(t, b, rad, sign):
    x, y, s, w = b
    y = sign * y
    fq, r = seek.search((x, y, s, w), seek.factor(rad), pmin=0.42, pmax=30, osamp=2.85)
    ids = find_peaks(r[:, 0], distance=4)[0]
    # Match seek.find exactly, including its sort order for numerically equal peaks.
    # argmax would pick the first tie, which differs on single-event contaminants.
    ordered = ids[np.argsort(r[ids, 0])[::-1]]
    i = ordered[0]
    ties = ordered[r[ordered, 0] == r[i, 0]]
    p = 1 / fq[i]
    tc = x[0] + p * (r[i, 1] % 1)
    dur = p * r[i, 2]
    q = seek.stats((x, y, s, w), (p, tc, dur))
    return dict(
        tic=int(t),
        polarity=int(sign),
        P=p,
        bls=r[i, 0],
        t0=tc,
        dur=dur * 24,
        nperiods=len(fq),
        bins=len(x),
        grid_max=r[:, 0].max(),
        ties=len(ties),
        first_tied_period=1 / fq[np.min(ties)],
        tied_periods=" ".join("%.14g" % (1 / fq[k]) for k in ties),
        **q,
    )


def vet(d):
    good = (
        (d["signal"] >= 7.0)
        and (d["js"] > 2.6)
        and (abs(d["oddz"]) < 3.5)
        and (d["ne"] >= 3)
        and (d["resid"] < 3.9)
        and (d["side"] > -0.43 * d["depth"])
        and (abs(d["secondary"]) < 4.5)
    )
    d["gate"] = bool(good)
    for label in ["local_sap", "local_pdc"]:
        d[label] = None
    if good and d["bls"] >= ref - 1.0e-8:
        v = score(int(d["tic"]), d["P"], d["t0"], d["dur"])
        if v is not None:
            for key, output in [("SA", "local_sap"), ("PD", "local_pdc")]:
                v[key + "d"] *= d["polarity"]
                d[output] = float(robust(v, key)[3])
    return d


def process(t):
    tick = time.monotonic()
    for sector, dig in sources[t].items():
        with np.load(f"data/{t}/{sector}.npz", allow_pickle=False) as z:
            assert str(z["sha256"]) == dig
    row = targets.loc[t]
    rad = float(row.rad)
    b = seek.binning(
        seek.get(t, edge=0.185, dt=max(0.72, min(1.4, rad * 1.55))), minutes=8 if rad < 0.56 else 10
    )
    pos = topsearch(t, b, rad, 1)
    neg = topsearch(t, b, rad, -1)
    if t == 32497972:
        u, v, s, sc = seek.get(t, edge=0.185, dt=rad * 1.55, apply_clip=False)
        ix = abs(v) < 4.6 * sc
        retained = seek.get(t, edge=0.185, dt=rad * 1.55)[0]
        tab = pd.DataFrame(
            {"sector": s, "z": v / sc, "as_used": np.isin(u, retained), "symmetric": ix}
        )
        tab["different"] = tab.as_used != tab.symmetric
        tab.groupby("sector").agg(
            n=("z", "size"),
            z_min=("z", "min"),
            z_max=("z", "max"),
            used=("as_used", "sum"),
            symmetric=("symmetric", "sum"),
            different=("different", "sum"),
        ).to_csv(ROOT / "checks/followup" / "clipping_check.csv")
        np.testing.assert_array_equal(retained, u[ix])
    results = [vet(pos), vet(neg)]
    return results, round(time.monotonic() - tick, 2)


def run():
    parser = argparse.ArgumentParser()
    parser.add_argument("--workers", type=int, default=6)
    parser.add_argument(
        "--stream", action="store_true", help="Process input files while they are retrieved"
    )
    args = parser.parse_args()
    folder = Path("paired_work")
    folder.mkdir(exist_ok=True)
    start = time.monotonic()
    while True:
        missing = [t for t in targets.index if not (folder / f"{t}.json").exists()]
        todo = [t for t in missing if ready(t)]
        if not missing:
            break
        if not todo:
            if not args.stream or time.monotonic() - start > 5400:
                raise RuntimeError(f"Missing {len(missing)} inputs, first {missing[:5]}")
            time.sleep(4)
            continue
        with ThreadPoolExecutor(args.workers) as pool:
            for job in as_completed([pool.submit(process, t) for t in todo]):
                rows, secs = job.result()
                path = folder / f"{rows[0]['tic']}.json"
                path.with_suffix(".part").write_text(json.dumps(rows, default=lambda v: v.item()))
                path.with_suffix(".part").replace(path)
                print(path.stem, rows[1]["nperiods"], round(rows[1]["bls"], 4), secs, flush=True)
    table = pd.DataFrame(
        [r for t in targets.index for r in json.loads((folder / f"{t}.json").read_text())]
    )
    ca = table.loc[(table.tic == 32497972) & (table.polarity == 1)].iloc[0]
    table["pass_grid"] = table.bls >= ref - 1.0e-8
    table["pass_previous"] = (
        table.pass_grid
        & table.gate
        & (table.local_sap >= ca.local_sap - 1e-5)
        & (table.local_pdc >= ca.local_pdc - 1e-5)
    )
    tab = table.sort_values(["tic", "polarity"])
    assert len(tab) == 1558
    dest = ROOT / "checks/followup"
    tab.to_csv(dest / "survey_controls.csv", index=False)
    pos = tab[tab.polarity == 1].set_index("tic").reindex(targets.index)
    assert pos.ties.min() >= 1
    for col in ["P", "bls", "t0", "dur"]:
        pos["saved_" + col] = targets[col]
        pos["delta_" + col] = pos[col] - targets[col]
    pos["match"] = np.isclose(pos.P, targets.P, rtol=1.0e-10, atol=1.0e-10) & np.isclose(
        pos.bls, targets.bls, rtol=2.0e-5
    )
    pos.sort_index().to_csv(dest / "positive_replay.csv")
    tab[tab.ties > 1].to_csv(dest / "tied_peaks.csv", index=False)
    old = pd.read_csv("checks/paired_inversions.csv")
    paired = table[table.polarity == -1].merge(old[old.kind == "invert"], on="tic")
    paired["match"] = np.isclose(paired.bls, paired.peak, rtol=2.0e-5) & np.isclose(
        paired.P, paired.p, rtol=1.0e-10, atol=1.0e-10
    )
    paired[["tic", "bls", "peak", "P", "p", "match"]].to_csv(
        dest / "inverted_replay.csv", index=False
    )
    assert len(paired) == 346
    summary = {
        "tics": len(targets),
        "product_count": sum(len(sources[t]) for t in targets.index),
        "inversions_matched": int(paired.match.sum()),
        "positive_matched": int(pos.match.sum()),
        "max_abs_score_delta": float(abs(pos.delta_bls).max()),
        "max_abs_period_delta_days": float(abs(pos.delta_P).max()),
        "original_rerun": int(tab.loc[tab.polarity == 1, "grid_max"].count()),
        "periods_per_direction": int(tab.loc[tab.polarity == 1, "nperiods"].sum()),
        "directions": {},
    }
    for pol, label in [(1, "dips"), (-1, "brightenings")]:
        a = tab[tab.polarity == pol]
        summary["directions"][label] = dict(
            tied_peaks=int((a.ties > 1).sum()),
            first_tie_difference=int((a.first_tied_period != a.P).sum()),
            endpoint_higher=int((a.grid_max > a.bls).sum()),
            at_threshold=int(a.pass_grid.sum()),
            initial=int((a.pass_grid & a.gate).sum()),
            both_checks=int(a.pass_previous.sum()),
            overlap_toi_hosts=int(a.loc[a.tic.isin(old.tic), "pass_previous"].sum()),
        )
    print(summary, flush=True)
    (dest / "survey_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    assert int(pos.match.sum()) == 779 and paired.match.all(), (
        "Peak mismatch. Inspect both replay files."
    )


if __name__ == "__main__":
    run()
