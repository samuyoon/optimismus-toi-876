"""Refine the original box search on the same eight sectors, in both flux directions."""

import csv
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from controls import init, rad
from seek import factor, search

STEPS = 10
OUTPUT = Path("checks")
DIRECTIONS = ("observed", "inverted")


def frequencies(coarse):
    """Retain every original frequency and add nine equal steps inside each interval."""
    result = np.empty(STEPS * (len(coarse) - 1) + 1)
    result[::STEPS] = coarse
    for step in range(1, STEPS):
        result[step::STEPS] = coarse[:-1] + (step / STEPS) * np.diff(coarse)
    return result


def refine(direction):
    (t, y, sector, weight), coarse = init()
    with np.load(OUTPUT / f"grid_{direction}.npz") as prior:
        np.testing.assert_allclose(coarse, prior["freq"], rtol=1e-12)
        prior_scores = prior["score"]
    if direction == "inverted":
        y = -y
    freq = frequencies(coarse)
    scores = np.empty(len(freq), dtype=np.float32)
    best = -np.inf
    for start in range(0, len(freq), 100_000):
        chunk = freq[start : start + 100_000]
        _, results = search((t, y, sector, weight), factor(rad), freq=chunk)
        scores[start : start + len(chunk)] = results[:, 0]
        i = int(np.argmax(results[:, 0]))
        if results[i, 0] > best:
            best, phase, fraction, depth = results[i]
            period = 1 / chunk[i]
            center = t[0] + period * (phase % 1)
            duration = 24 * period * fraction
    if not np.isfinite(scores).all():
        raise ValueError(f"Invalid grid scores for {direction}")
    idx = int(np.argmax(prior_scores))
    rows = [
        [direction, 1, len(coarse), 1 / coarse[idx], prior_scores[idx]],
        [direction, STEPS, len(freq), period, best],
    ]
    print(
        direction,
        rows,
        "Recalculated coarse maximum",
        scores[::STEPS].max(),
        "BTJD, hours, ppm",
        center,
        duration,
        depth,
        flush=True,
    )
    return scores, rows


if __name__ == "__main__":
    with ProcessPoolExecutor(max_workers=2) as pool:
        results = list(pool.map(refine, DIRECTIONS))
    # The C++ search uses single precision for the score. Frequencies reconstruct
    # exactly from checks/grid_observed.npz and the subdivision count.
    np.savez_compressed(
        OUTPUT / "grid_refined.npz",
        subdivisions=STEPS,
        **{d: result[0] for d, result in zip(DIRECTIONS, results)},
    )
    with (OUTPUT / "period_refinement.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(["flux", "subdivisions", "periods", "best_period_days", "box_score"])
        for _, rows in results:
            writer.writerows(rows)
