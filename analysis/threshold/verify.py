"""Check the published scores with the Python standard library and no downloads."""

import csv
import itertools
import math
from statistics import median

from paths import OUT, ROOT, SOURCES


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def check(condition, description):
    if not condition:
        raise ValueError(description)


def equal(x, y):
    check(math.isclose(float(x), float(y), rel_tol=1e-10, abs_tol=1e-9), f"{x} vs {y}")


def verify_forecast():
    events = read(ROOT / "checks/sector110_events.csv")
    flips = read(ROOT / "checks/sector110_sign_flips.csv")
    check(len(events) == 9 and len(flips) == 512, "Sector 110 sample sizes")
    weights = [float(e["error_ppm"]) ** -2 for e in events]
    contributions = [w * float(e["depth_ppm"]) for w, e in zip(weights, events)]
    measured = sum(contributions) / sum(weights)
    check(round(measured, 2) == 275.03, "Fixed-timing forecast depth")
    check(round(sum(weights) ** -0.5, 2) == 136.44, "Formal forecast error")
    tail = 0
    expected = itertools.product((1, -1), repeat=len(events))
    for signs, result in zip(expected, flips, strict=True):
        check(
            tuple(int(result["factor_cycle_" + e["cycle"]]) for e in events) == signs,
            "Each sign combination must occur once",
        )
        depth = sum(x * s for x, s in zip(contributions, signs)) / sum(weights)
        equal(depth, result["weighted_depth_ppm"])
        check(int(result["reaches_observed"]) == int(depth >= measured), "Upper-tail membership")
        tail += depth >= measured
    check(tail == 54, "Sign-flip count")
    print(f"Sector 110 sign flips, {tail}/{len(flips)} = {tail / len(flips):.8f}")


def verify_timing():
    seeds = read(OUT / "gap_seeds.csv")
    trials = read(OUT / "timing_trials.csv")
    check([int(r["seed"]) for r in seeds] == list(range(876, 940)), "Gap seeds")
    grid = list(itertools.product(range(-10, 11), range(-12, 13)))
    check(len(trials) == len(seeds) * len(grid), "Timing trial count")
    for k, summary in enumerate(seeds):
        block = trials[k * len(grid) : (k + 1) * len(grid)]
        values = []
        for (dp, dt), r in zip(grid, block):
            check(
                (r["seed"], int(r["period_shift_microdays"]), int(r["epoch_shift_minutes"]))
                == (summary["seed"], dp, dt),
                "Timing grid",
            )
            values.append(float(r["diagnostic"]))
        check(all(map(math.isfinite, values)), "Nonfinite timing value")
        equal(values[grid.index((0, 0))], summary["full_fit_timing"])
        equal(max(values), summary["best_of_local_grid"])
        check(
            grid[values.index(max(values))]
            == (
                int(summary["best_period_shift_microdays"]),
                int(summary["best_epoch_shift_min"]),
            ),
            "Location of timing peak",
        )
    for key, expected in [
        ("full_fit_timing", (6.74, 6.97, 7.16)),
        ("pre_110_timing", (6.82, 7.04, 7.23)),
        ("best_of_local_grid", (6.95, 7.17, 7.42)),
    ]:
        values = [float(r[key]) for r in seeds]
        actual = tuple(round(f(values), 2) for f in (min, median, max))
        check(actual == expected, key)
        print(key, "minimum, median, maximum", actual)
    return seeds[0]


def verify_events(first):
    settings = read(OUT / "sensitivity.csv")
    archived = read(OUT / "archived_four.csv")
    check(
        len(archived) == 15 and round(max(float(r["weighted"]) for r in archived), 2) == 6.12,
        "Archived template scan",
    )
    early = next(r for r in archived if float(r["hours"]) == 1.5)
    for mode in ("random", "mean"):
        measurements = read(OUT / f"events_{mode}.csv")
        used = [r for r in measurements if r["used"] == "True"]
        check(
            len(used) == 82
            and len({r["cycle"] for r in measurements}) == len(measurements) == 113,
            "Transit centers",
        )
        check(sum(r["overlaps_prior_mask"] == "True" for r in measurements) == 1, "Other signal")
        for r in used:
            check(
                r["finite_measurement"] == "True"
                and r["overlaps_prior_mask"] == "False"
                and float(r["w"]) > 0
                and abs(float(r["offset_min"])) < 1.01,
                "Invalid transit center",
            )
            equal(float(r["w"]) * float(r["C"]), r["weighted_numerator"])
            equal(float(r["N"]) ** 2, r["denominator_squared"])

        def score(group):
            signal = sum(float(r["weighted_numerator"]) for r in group)
            noise = math.sqrt(sum(float(r["denominator_squared"]) for r in group))
            return signal / noise

        original = [r for r in used if r["source"] == "archived residual"]
        check(len(original) == 42, "Usable archived centers")
        equal(score(original), early["weighted"])
        reference = next(
            r
            for r in settings
            if r["fill"] == mode
            and float(r["hours"]) == 1.5
            and r["mask_other_signal_in_reconstruction"] == "True"
            and int(r["trend_samples"]) == 1441
        )
        equal(score(used), reference["combined_full_timing"])
        grid = read(OUT / f"local_timing_{mode}.csv")
        center = next(
            r
            for r in grid
            if int(r["period_shift_microdays"]) == 0 and int(r["epoch_shift_minutes"]) == 0
        )
        equal(score(used), center["diagnostic"])
        if mode == "random":
            equal(score(used), first["full_fit_timing"])
            equal(reference["combined_pre_110_timing"], first["pre_110_timing"])
            equal(max(float(r["diagnostic"]) for r in grid), first["best_of_local_grid"])


def verify_controls():
    rows = read(OUT / "controls.csv")
    for mode, expected in [("random", 0.34), ("mean", 0.51)]:
        subset = [r for r in rows if r["fill"] == mode]
        check(len(subset) == 12 and len({r["tic"] for r in subset}) == 11, "Comparison sample")
        errors = [float(r["reconstructed"]) - float(r["spoc_mes"]) for r in subset]
        for err, r in zip(errors, subset):
            equal(err, r["error"])
        check(round(median(map(abs, errors)), 2) == expected, "Median absolute difference")
    entries = read(SOURCES / "tce_files.csv")
    matches = read(OUT / "catalog_matches.csv")
    check(
        len(entries) == 134 and sum(int(r["n_rows"]) for r in entries) == 343215,
        "Archived catalog inventory",
    )
    check(
        sorted(float(r["fitted_period_days"]) for r in matches) == [10.855, 29.4829, 38.6963],
        "Fitted periods in catalog",
    )


if __name__ == "__main__":
    verify_forecast()
    verify_events(verify_timing())
    verify_controls()
    print("Verified event scores, timing maxima and comparison summaries.")
