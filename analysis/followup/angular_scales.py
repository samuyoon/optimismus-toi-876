"""Illustrative angular scales based on the nominal Gaia DR4 orbit and parallax.
The companion mass bounds are scenarios, not an orbit posterior. No comparison of
filters, astrometric false alarm or continuous speckle sensitivity is inferred.
"""

import csv
from pathlib import Path

R = Path(__file__).resolve().parents[2]


def read(name):
    with (R / name).open() as f:
        return list(csv.DictReader(f))


def compute():
    binary = next(e for e in read("gaia/dr4/dr4binary.csv") if e["solution_type"] == "Orbital")
    assert int(binary["source_id"]) == 2963392606627366912
    parallax = float(binary["parallax"])
    p = float(binary["period"])
    ecc = float(binary["eccentricity"])
    fit = {row[""]: float(row["0.5"]) for row in read("checks/fit_full_32497.csv")}
    out = []
    # Kepler's third law in AU, Julian years and solar masses. The angular
    # semimajor axis of the relative orbit differs from Gaia's photocenter fit.
    for m2 in (0.0, 0.1, 0.3, 0.59):
        a = ((0.59 + m2) * (p / 365.25) ** 2) ** (1 / 3)
        out.append(
            dict(
                parallax_mas=parallax,
                primary_solar=0.59,
                assumed_secondary_solar=m2,
                period_d=p,
                eccentricity=ecc,
                relative_semimajor_au=a,
                relative_semimajor_mas=a * parallax,
                nominal_apastron_mas=a * parallax * (1 + ecc),
                bound_orbit_upper_mas=a * parallax * 2,
                short_signal_scale_mas=fit["a_au"] * parallax,
            )
        )
    with (R / "checks/followup" / "angular_scales.csv").open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(out[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(out)
    for row in out:
        print(
            row["assumed_secondary_solar"],
            row["relative_semimajor_mas"],
            row["nominal_apastron_mas"],
            row["bound_orbit_upper_mas"],
        )


if __name__ == "__main__":
    compute()
