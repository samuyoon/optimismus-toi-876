"""Build a self-contained reviewer page from two small CSVs. Python standard library."""

import csv
import json
import argparse
from pathlib import Path

R = Path(__file__).resolve().parents[2]


def table(name):
    with (R / "checks/followup" / name).open() as h:
        return list(csv.DictReader(h))


data = {"original": [], "refined": [], "tests": []}
for r in table("gap_sensitivity.csv"):
    low, high = round(100 * float(r["min_gap_days"])), round(100 * float(r["max_gap_days"]))
    row = [low, high, int(r["blocks"]), int(r["passing"])]
    adj = min(1, 779 * row[3] / (1 << row[2]))
    assert abs(adj - float(r["adjusted"])) < 1.0e-12
    data[r["grid"]].append(row)
for key in ["original", "refined"]:
    assert [i for s, e, n, p in data[key] for i in range(s, e + 1)] == list(range(40, 601))
for r in table("pixel_predictions.csv"):
    desc = r["omitted"]
    assert all(z.isdigit() for z in desc.split())
    opt = lambda k: float(r[k]) if r[k] else None
    data["tests"].append(
        [
            desc,
            float(r["first_period"]),
            r["match"] == "True",
            opt("depth_ppm"),
            opt("scaled_ppm"),
            int(r["windows"]),
            float(r["max_omitted_time_diff_minutes"]),
        ]
    )
assert len(data["tests"]) == 11 and all(v[2] for v in data["tests"][:8])
s = (Path(__file__).with_name("review.template")).read_text()
assert s.count("__RECORD__") == 1
text = s.replace("__RECORD__", json.dumps(data, allow_nan=False, separators=(",", ":")))
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument(
    "--check", action="store_true", help="Verify the published page without writing it."
)
target = R / "worksheet/TOI-876-sensitivity.html"
if parser.parse_args().check:
    if target.read_bytes() != text.encode("utf-8"):
        raise SystemExit(f"{target.name} is out of date")
    print(f"Verified {target.name} against the gap and prediction tables.")
else:
    target.write_bytes(text.encode("utf-8"))
    print(f"Built {target.name}")
