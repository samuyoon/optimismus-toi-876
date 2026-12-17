"""Recreate the derived tables using only the Python standard library."""

import math
from collections import defaultdict
from statistics import mean, median

from . import ROOT, OUT, read, require


def grouped(rows, *fields):
    groups = defaultdict(list)
    for row in rows:
        groups[tuple(row[key] for key in fields)].append(row)
    return sorted(groups.items())


def high_overlap(row):
    return (row["nominal_in"] == "True" and float(row["timing_fraction"]) > 0.90
            and row["overlap_29d"] == "False")


def accepted(row):
    return high_overlap(row) and row["quality"] == "pass"


def count(group, field):
    return len({r[field] for r in group})


def coverage(rows):
    totals, events, nominal = [], [], []
    fit = {next(iter(row.values())): float(row["0.5"])
           for row in read(ROOT / "checks/fit_full_32497.csv")}
    for (survey,), group in grouped(rows, "survey"):
        good = [r for r in group if accepted(r)]
        for row in group:
            if row["nominal_in"] == "True":
                nominal.append(dict(**row, accepted=accepted(row)))
        totals.append(dict(
            survey=survey, records=len(group), nominal_in=sum(r["nominal_in"] == "True" for r in group),
            high_overlap_unmasked=sum(map(high_overlap, group)), passing_records=len(good),
            distinct_exposures=count(good, "exposure"), predicted_events=count(good, "cycle"),
            closest_minutes=min(abs(float(r["minutes_from_center"])) for r in group),
        ))
        for (cycle,), points in grouped(good, "cycle"):
            minutes = [float(r["minutes_from_center"]) for r in points]
            times = [r["utc"] for r in points]
            events.append(dict(
                survey=survey, cycle=cycle,
                predicted_center_btjd=fit["btjd"] + fit["period_days"] * int(cycle),
                first_utc=min(times), last_utc=max(times),
                records=len(points), exposures=count(points, "exposure"),
                min_offset_minutes=min(minutes), max_offset_minutes=max(minutes),
                min_timing_fraction=min(float(r["timing_fraction"]) for r in points),
            ))
    events.sort(key=lambda e: e["first_utc"])
    return totals, events, nominal


def comparisons(rows, flux):
    # Compare each event to the same field and band. Retain separate fields if
    # two pointings cover the same event. No period or depth is optimized here.
    index = {(r["survey"], r["reference"]): r for r in rows}
    results = []
    light = []
    for f in flux:
        obs = index[(f["survey"], f["reference"])]
        require(obs["quality"] == "pass" and obs["overlap_29d"] == "False", f["reference"])
        light.append({**obs, **f})
    for (survey, band, field), series in grouped(light, "survey", "band", "field"):
        days = {"NEOWISE": 2, "ASAS-3": 180}[survey]
        for (cycle,), points in grouped(filter(accepted, series), "cycle"):
            center = mean(float(r["btjd"]) for r in points)
            baseline = [float(r["relative_mmag"]) for r in series
                        if abs(float(r["btjd"]) - center) < days and float(r["timing_fraction"]) < 0.01]
            require(baseline, f"Missing baseline for {survey} {cycle}")
            level = median(baseline)
            difference = mean(float(r["relative_mmag"]) for r in points) - level
            scatter = 1.4826 * median(abs(m - level) for m in baseline)
            times = [r["utc"] for r in points]
            results.append(dict(
                survey=survey, band=band, field=field, cycle=cycle,
                utc_first=min(times), utc_last=max(times), in_count=len(points),
                reference_count=len(baseline), baseline_halfwidth_days=days,
                difference_mmag=difference, loss_pct=100 * (1 - 10 ** (-0.0004 * difference)),
                median_error_proxy_pct=median(float(r["error_proxy_pct"]) for r in points),
                local_mad_sigma_pct=0.04 * math.log(10) * scatter,
            ))
    return sorted(results, key=lambda r: (r["utc_first"], r["band"]))


def sensitivities(pixels):
    results = []
    for (radius,), group in grouped(pixels, "radius_px"):
        for strict in (False, True):
            keep = [r for r in group if r["central_clean"] == "True"
                    and (not strict or r["finite_pixels"] == r["aperture_pixels"])]
            # Conditional noise estimate with independent variances, a fixed
            # baseline at every wavelength and identical fractional dimming.
            errors = [1e6 * float(r["sigma_sum"]) / float(r["flux_sum"]) for r in keep]
            require(all(e > 0 for e in errors), "Invalid SPHEREx uncertainty")
            results.append(dict(
                radius_px=radius, whole_aperture_clean=strict, images=len(keep),
                exposures=count(keep, "obs_id"), events=count(keep, "cycle"),
                median_noise_ppm=median(errors), pooled_noise_ppm=sum(e ** -2 for e in errors) ** -0.5,
            ))
    return results


def derived_tables():
    rows = read(OUT / "observations.csv")
    stats, events, nominal = coverage(rows)
    tables = {
        "coverage.csv": stats,
        "event_times.csv": events,
        "nominal_windows.csv": nominal,
        "brightness_comparisons.csv": comparisons(rows, read(OUT / "relative_photometry.csv")),
        "spherex_sensitivity.csv": sensitivities(read(OUT / "spherex_pixels.csv")),
    }
    for items in tables.values():
        for row in items:
            for key, val in row.items():
                if isinstance(val, float):
                    row[key] = f"{val:.11g}"
    return tables
