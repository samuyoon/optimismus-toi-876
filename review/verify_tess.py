"""Read-only reproduction of the supplied light-curve calculations.

Uses the Python standard library. Does not fetch data, refit the orbit or search
for a signal. Repeating these calculations is not independent confirmation.
"""
import csv
import hashlib
import json
import math
from collections import defaultdict
from pathlib import Path

base = Path(__file__).resolve().parent


def require(ok, label):
    if not ok:
        raise ValueError("Check failed: " + label)


def records(name):
    with (base / name).open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle))


def close(a, b, tol=0.0002):
    require(abs(a - b) < tol, f"{a} vs {b}")


def combine(rows):
    weights = [1 / se ** 2 for _, se in rows]
    d = sum(w * x for w, (x, _) in zip(weights, rows)) / sum(weights)
    scatter = sum(((x - d) / se) ** 2 for x, se in rows)
    err = math.sqrt(max(1, scatter / (len(rows) - 1)) / sum(weights))
    return d, err


def main():
    # SHA-256 confirms local file integrity, not identity, priority or date.
    for line in (base / "SHA256SUMS").read_text().splitlines():
        expected, filename = line.split("  ", 1)
        require(Path(filename).name == filename, "manifest filename")
        actual = hashlib.sha256((base / filename).read_bytes()).hexdigest()
        require(actual == expected, "checksum of " + filename)
    forecast = json.loads((base / "forecast.json").read_text())
    fit = {list(row.values())[0]: float(row['0.5']) for row in records("fit.csv")}
    duration = forecast["duration_h"] / 24
    fluxes = records("photometry.csv")
    events, bins = defaultdict(list), defaultdict(list)
    for r in fluxes:
        cycle = int(r["cycle"])
        t, y = float(r["btjd"]), float(r["flux_ppm"])
        events[cycle].append((t, y, float(r["exposure_seconds"]) / 86400))
        minute = (t - fit["btjd"] - fit["period_days"] * cycle) * 1440
        k = math.floor((minute + 5) / 10)
        if -18 <= k <= 18:
            weight = (1.18 * float(r["noise_ppm"])) ** -2
            bins[k].append((minute, y, weight))
    require(len(fluxes) == 22754 and len(events) == 90, "window selection")
    folded = records("fold_10min.csv")
    require(len(folded) == len(bins) == 37, "number of bins")
    for k, row in zip(range(-18, 19), folded):
        bucket = bins[k]
        w = sum(pt[2] for pt in bucket)
        require(len(bucket) == int(float(row["count"])), "bin count")
        close(sum(t * a for t, _, a in bucket) / w, float(row["minutes"]), 0.00001)
        close(sum(y * a for _, y, a in bucket) / w, float(row["flux_ppm"]))
        close(w ** -0.5, float(row["error_ppm"]))
    print("Rebuilt the 37 time bins in the figure.")
    depths, sectors = [], []
    windows = records("windows.csv")
    require(sorted(events) == sorted(int(r["cycle"]) for r in windows), "cycle numbers")
    for row in windows:
        n = int(row["cycle"])
        center = forecast["center"] + forecast["period"] * n
        close(center, float(row["btjd"]), 1e-7)
        num, den = 0.0, 0.0
        for t, y, exposure in events[n]:
            # Average a trapezoid over ten subintervals of each cadence.
            # Ingress and egress each last 10.5% of the predicted duration.
            ds = [abs(t - center + exposure * j / 20) for j in range(-9, 10, 2)]
            shape = sum(max(0, min(1, (0.5 - d / duration) / 0.105)) for d in ds) / 10
            num -= shape * y
            den += shape ** 2
        measured = num / den
        close(measured, float(row["depth"]))
        depths.append((measured, float(row["se"])))
        sectors.append(int(row["sector"]))
    pos = sum(x > 0 for x, _ in depths)
    require(pos == 73 and len(set(sectors)) == 9, "dimming counts")
    print(f"{len(fluxes):,} samples in {len(set(sectors))} sectors. {pos} of {len(depths)} windows dimmer.")
    for exclude, expected in [(None, (395.64, 49.19)), (108, (358.89, 49.35)), (110, (408.43, 51.09))]:
        selected = [v for v, s in zip(depths, sectors) if s != exclude]
        d, e = combine(selected)
        close(d, expected[0], 0.01)
        close(e, expected[1], 0.01)
        desc = "All sectors" if exclude is None else f"Without sector {exclude}"
        print(f"{desc}: {d:.2f} +/- {e:.2f} ppm.")
    print(f"Supplied fit period: {fit['period_days']:.8f} days. Reference midpoint: {fit['btjd'] + 2457000:.5f} BJD TDB.")
    print("All arithmetic checks passed. The origin and novelty of the signal are unsettled.")


if __name__ == "__main__":
    main()
