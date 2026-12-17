"""Missing-data sensitivity only. The 64 trials are neither false alarm nor injection tests."""

import csv
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from matched import (
    EPOCH,
    LATE,
    PERIOD,
    PRIOR_EPOCH,
    PRIOR_PERIOD,
    compute,
    indices,
    original,
    read_sector,
    target,
)
from paths import CACHE, OUT

GRID = [(PRIOR_EPOCH, PRIOR_PERIOD)] + [
    (EPOCH + dt / 1440, PERIOD + dp / 1e6) for dp in range(-10, 11) for dt in range(-12, 13)
]
FIX = GRID.index((EPOCH, PERIOD))


def select(o):
    # All timing pairs have the same set of possible cycles in this dataset.
    choices = [indices(o, 1.5, e, p) for e, p in GRID]
    assert all(np.array_equal(cyc, choices[0][0]) for cyc, j in choices)
    return np.array([j for cyc, j in choices])


def contributions(st, j):
    c, n, w = [a[j] for a in st]
    ok = np.isfinite(c + n + w) & (n > 0) & (w > 0)
    return np.array([np.where(ok, w * c, 0).sum(axis=1), np.where(ok, n * n, 0).sum(axis=1)])


def run_batch(args):
    sector, seeds = args
    o = read_sector(next(CACHE.glob(f"*-s{sector:04d}-*-s_lc.fits")))
    j = select(o)
    return np.array(
        [
            contributions(compute(o, 1.5, mask=True, fill_mode="random", seed=seed), j)
            for seed in seeds
        ]
    )


if __name__ == "__main__":
    seeds = range(876, 940)
    early = target()[:4]
    start = sum(contributions(original(o, 1.5), select(o)) for o in early)
    with ProcessPoolExecutor(4) as pool:
        batches = list(pool.map(run_batch, [(s, seeds) for s in LATE]))
    total = sum(batches) + start
    scores = total[:, 0, :] / np.sqrt(total[:, 1, :])
    rows = []
    for k, seed in enumerate(seeds):
        r = 1 + np.argmax(scores[k, 1:])
        e, p = GRID[r]
        rows.append(
            [
                seed,
                scores[k, FIX],
                scores[k, 0],
                scores[k, r],
                round((p - PERIOD) * 1e6),
                round((e - EPOCH) * 1440),
            ]
        )
    OUT.mkdir(exist_ok=True, parents=True)
    # Keep the full search behind every reported maximum, including losing trials.
    with (OUT / "timing_trials.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["seed", "period_shift_microdays", "epoch_shift_minutes", "diagnostic"])
        for k, seed in enumerate(seeds):
            for j, (e, p) in enumerate(GRID[1:], start=1):
                writer.writerow(
                    [seed, round((p - PERIOD) * 1e6), round((e - EPOCH) * 1440), scores[k, j]]
                )
    with open(OUT / "gap_seeds.csv", "w", newline="") as f:
        csv.writer(f).writerows(
            [
                (
                    "seed",
                    "full_fit_timing",
                    "pre_110_timing",
                    "best_of_local_grid",
                    "best_period_shift_microdays",
                    "best_epoch_shift_min",
                ),
                *rows,
            ]
        )
    print("Gap sensitivity, minimum, median, maximum (no probability interpretation)")
    print(np.quantile(np.array(rows)[:, 1:4], (0, 0.5, 1), axis=0))
    print("Runs exceeding 7.1", (np.array(rows)[:, 1:4] > 7.1).sum(axis=0))
