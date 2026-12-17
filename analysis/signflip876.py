"""Enumerate the complete sign-flip distribution for the original Sector 110 forecast."""

import csv
import itertools
import json
from pathlib import Path

import numpy as np
from heldout import measure, measure_events
from testcut import extract


def main():
    forecast = json.loads(Path("predictions/32497972.json").read_text())
    data = {110: extract(forecast["tic"], 110, 84.10967, -24.24487)}
    timing = (forecast["period"], forecast["center"], forecast["duration_h"] / 24)
    events = measure_events(data, *timing)
    depth, error, _, n = measure(data, *timing)
    if n != 9:
        raise ValueError("The saved forecast should have nine usable windows")
    weights = events[:, 4] ** -2
    # Each factor preserves or reverses the corresponding observed signed depth.
    # Include the unchanged sample and count ties in the one-sided upper tail.
    flips = np.array(list(itertools.product((1, -1), repeat=n)))
    averages = np.sum(flips * (events[:, 3] * weights), axis=1) / weights.sum()
    np.testing.assert_allclose(averages[0], depth, atol=1e-8)
    reaches = averages >= averages[0]
    path = Path("checks")
    with (path / "sector110_events.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(
            ["sector", "cycle", "predicted_btjd", "depth_ppm", "error_ppm", "depth_over_error"]
        )
        for s, cycle, *row in events:
            writer.writerow([int(s), int(cycle), *row])
    with (path / "sector110_sign_flips.csv").open("w", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(
            [f"factor_cycle_{int(k)}" for k in events[:, 1]]
            + ["weighted_depth_ppm", "reaches_observed"]
        )
        for signs, avg, hit in zip(flips, averages, reaches, strict=True):
            writer.writerow([*signs, avg, int(hit)])
    print(f"Sector 110 forecast, {depth:.3f} +/- {error:.3f} ppm across {n} windows")
    print(f"One-sided sign-flip test, {reaches.sum()}/{len(flips)} = {reaches.mean():.8f}")


if __name__ == "__main__":
    main()
