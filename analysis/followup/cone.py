"""Spherical cone check for different TIC identifiers in the four public tables."""

import csv
import hashlib
import math
import sys
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "checks/followup"
root = Path(sys.argv[1]) / "catalogs"


def dms(x):
    h, m, s = map(float, x.split(":"))
    return math.copysign(abs(h) + m / 60.0 + s / 3600.0, h)


def sep(ra, dec):
    a, b, c, d = map(math.radians, [ra, dec, 84.10967, -24.24487])
    v = math.sin(0.5 * (b - d)) ** 2 + math.cos(b) * math.cos(d) * math.sin(0.5 * (a - c)) ** 2
    return math.degrees(2 * math.asin(math.sqrt(v))) * 3600


with (OUT / "duplicate_queries.csv").open() as s:
    logs = list(csv.DictReader(s))
select = []
stats = []
for info, name in zip(logs, ["toi", "ctoi", "nea_toi", "planets"], strict=True):
    f = root / (name + ".csv")
    assert hashlib.sha256(f.read_bytes()).hexdigest() == info["sha256"]
    count = 0
    items = []
    with f.open() as s:
        for row in csv.DictReader(s):
            if name == "toi":
                ra = dms(row["RA"]) * 15
                dec = dms(row["Dec"])
            elif name == "ctoi":
                ra, dec = float(row["RA"]), float(row["Dec"])
            else:
                ra, dec = float(row["ra"]), float(row["dec"])
            distance = sep(ra, dec)
            if not math.isfinite(distance):
                continue
            count += 1
            key = row.get("TOI") or row.get("CTOI") or row.get("toi") or row.get("pl_name")
            period = row.get("Period (days)") or row.get("pl_orbper")
            rec = dict(
                catalog=info["catalog"],
                identifier=key,
                period_days=period,
                sep_arcsec=round(distance, 4),
            )
            items.append(rec)
            if distance <= 120:
                select.append(rec)
    nearest = min(items, key=lambda x: x["sep_arcsec"])
    stats.append(
        dict(
            catalog=info["catalog"],
            rows=info["rows"],
            valid_positions=count,
            within_120as=sum(x["sep_arcsec"] <= 120 for x in items),
            nearest_name=nearest["identifier"],
            nearest_arcsec=nearest["sep_arcsec"],
        )
    )
for filename, data in [("cone_queries.csv", stats), ("cone_matches.csv", select)]:
    with (OUT / filename).open("w") as s:
        w = csv.DictWriter(s, fieldnames=list(data[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(data)
    print(data)
