"""Verify stored dense-grid peaks and all shared scores without the compiled search."""

import csv
from pathlib import Path

import numpy as np

CHECKS = Path(__file__).resolve().parents[1] / "checks"


def check_peak(row, scores, coarse, subdivisions):
    if int(row["periods"]) != len(scores) or not np.isfinite(scores).all():
        raise ValueError("Incomplete grid")
    peak = int(np.argmax(scores))
    index, part = divmod(peak, subdivisions)
    frequency = coarse[index]
    if part:
        frequency += (coarse[index + 1] - frequency) * part / subdivisions
    np.testing.assert_allclose(1 / frequency, float(row["best_period_days"]), rtol=1e-12)
    np.testing.assert_allclose(scores[peak], float(row["box_score"]), rtol=1e-7)


def main():
    with (CHECKS / "period_refinement.csv").open() as source:
        rows = {(r["flux"], int(r["subdivisions"])): r for r in csv.DictReader(source)}
    with np.load(CHECKS / "grid_refined.npz") as refined:
        steps = int(refined["subdivisions"])
        for direction in ("observed", "inverted"):
            with np.load(CHECKS / f"grid_{direction}.npz") as original:
                freq, before = original["freq"], original["score"]
            scores = refined[direction]
            if len(scores) != (len(freq) - 1) * steps + 1:
                raise ValueError("Unexpected subdivision count")
            np.testing.assert_array_equal(before, scores[::steps])
            check_peak(rows[direction, 1], before, freq, 1)
            check_peak(rows[direction, steps], scores, freq, steps)
            print(
                direction,
                "peak verified across",
                len(scores),
                "periods.",
                len(before),
                "original scores match.",
            )


if __name__ == "__main__":
    main()
