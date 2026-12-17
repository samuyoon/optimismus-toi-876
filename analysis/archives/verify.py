"""Verify the archive arithmetic offline without installing astronomy packages."""

import math
from collections import Counter
from pathlib import Path

from . import ROOT, OUT, SOURCES, read, require
from .cameras import camera_tables
from .tables import accepted, derived_tables


def compare(name, calculated):
    saved = read(OUT / name)
    require(len(saved) == len(calculated), f"Row count in {name}")
    for i, (row, expected) in enumerate(zip(saved, calculated, strict=True), start=2):
        require(row.keys() == expected.keys(), f"Columns in {name}")
        for key, value in expected.items():
            if row[key] != str(value):
                require(math.isclose(float(row[key]), float(value), abs_tol=1e-9, rel_tol=1e-10),
                        f"{name} line {i}, {key}")


def verify_windows():
    rows = read(OUT / "observations.csv")
    fit = {next(iter(r.values())): float(r["0.5"]) for r in read(ROOT / "checks/fit_full_32497.csv")}
    require(len(rows) == len({(r["survey"], r["reference"]) for r in rows}) == 3212,
            "Archive observation identifiers")
    for row in rows:
        btjd, cycle = float(row["btjd"]), int(row["cycle"])
        offset = (btjd - fit["btjd"] - cycle * fit["period_days"]) * 1440
        require(abs(offset) <= fit["period_days"] * 720, "Nearest event")
        require(abs(offset - float(row["minutes_from_center"])) < 0.00001, "Time offset")
        require(str(abs(offset) < fit["duration_h"] * 30) == row["nominal_in"], "Nominal window")
        other = abs((btjd - 1457.39545 + 29.4829022 / 2) % 29.4829022 - 29.4829022 / 2)
        require(str(other < 0.15) == row["overlap_29d"], "29.48-day exclusion")
        draws = float(row["timing_fraction"]) * 49248
        require(0 <= draws <= 49248 and abs(draws - round(draws)) < 1e-7, "Timing fraction")

    selected = [r for r in rows if accepted(r)]
    exposures = {(r["survey"], r["exposure"]) for r in selected}
    require(Counter(s for s, _ in exposures) == {"SPHEREx": 14, "NEOWISE": 5, "ASAS-3": 12},
            "Independent exposure counts")
    require(len({r["cycle"] for r in selected}) == 19, "Distinct predicted events")
    required = {(r["survey"], r["reference"], band)
                for r in rows if r["survey"] in {"NEOWISE", "ASAS-3"}
                and r["quality"] == "pass" and r["overlap_29d"] == "False"
                for band in r["band"].split()}
    flux = read(OUT / "relative_photometry.csv")
    require(len(flux) == len(required) == 1332 and
            {(r["survey"], r["reference"], r["band"]) for r in flux} == required,
            "Band, exposure and reference measurements")
    print("3,212 archive records checked. 31 qualifying exposures in 19 predicted windows.")


def verify_images():
    entries = read(SOURCES)
    cuts = {Path(r["file"]).stem for r in entries if r["file"].endswith(".fits")}
    require(len({r["file"] for r in entries}) == len(entries) == 49 and len(cuts) == 28,
            "Public archive manifest")
    times = {r["reference"]: r for r in read(OUT / "nominal_windows.csv") if r["survey"] == "SPHEREx"}
    require(cuts == times.keys(), "Image coverage")
    pixels = read(OUT / "spherex_pixels.csv")
    expected = {(image, radius) for image in cuts for radius in (2.0, 2.5, 3.0)}
    require(len(pixels) == len(expected) and
            {(r["id"], float(r["radius_px"])) for r in pixels} == expected, "Image apertures")
    for r in pixels:
        match = times[r["id"]]
        require(match["exposure"] == r["obs_id"] and match["cycle"] == r["cycle"], "SPHEREx timing")
        require(abs(float(match["btjd"]) - float(r["btjd"])) * 86400 < 0.1, "Image midpoint")
        require((r["central_clean"] == "True") == (match["quality"] == "pass"), "Central pixel")
        noise = 1e6 * float(r["sigma_sum"]) / float(r["flux_sum"])
        require(math.isclose(noise, float(r["noise_ppm"]), rel_tol=1e-10), "Image uncertainty")
    print("28 SPHEREx images, three aperture sizes and six combined noise estimates checked.")


def verify_archives():
    for name, table in camera_tables().items():
        compare(name, table)
    print("Nine TESS source hashes, camera and CCD assignments, and grouped depths checked.")
    verify_windows()
    verify_images()
    for name, table in derived_tables().items():
        compare(name, table)
    print("Recomputed the archive coverage, event times and 20 brightness comparisons.")


if __name__ == "__main__":
    verify_archives()
