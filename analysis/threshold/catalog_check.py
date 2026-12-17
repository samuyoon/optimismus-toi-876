"""Verify the SPOC detection catalogs and extract every row for TIC 32497972."""

import argparse
import csv
import io
import re
from concurrent.futures import ThreadPoolExecutor

from fetch import retrieve, verified_bytes
from paths import OUT, SOURCES

URL = "https://archive.stsci.edu/missions/tess/catalogs/tce/"
PATTERN = r"tess\d+-s\d+-s\d+_dvr-tcestats.csv"


def audit(entry):
    filename = entry["file"]
    if not re.fullmatch(PATTERN, filename) or entry["url"] != URL + filename:
        raise ValueError(f"Unexpected catalog entry {filename}")
    data = verified_bytes(filename, entry["url"], entry["sha256"])
    stream = io.StringIO(data.decode())
    rows = csv.DictReader(line for line in stream if not line.startswith("#"))
    matches = []
    count = 0
    for row in rows:
        count += 1
        if int(row["ticid"]) == 32497972:
            matches.append(
                (
                    entry["interval"],
                    row["ticid"],
                    row["tce_period"],
                    row["tce_max_mult_ev"],
                    filename,
                )
            )
    if count != int(entry["n_rows"]):
        raise ValueError(f"Row count mismatch for {filename}")
    return count, matches


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--live", action="store_true", help="Also compare the live MAST file list"
    )
    args = parser.parse_args()
    with (SOURCES / "tce_files.csv").open() as f:
        rows = list(csv.DictReader(f))
    if args.live:
        live = set(re.findall(PATTERN, retrieve(URL).decode()))
        pinned = {r["file"] for r in rows}
        if live != pinned:
            raise ValueError(
                f"Archive listing changed. Added {sorted(live - pinned)}, missing {sorted(pinned - live)}"
            )
    with ThreadPoolExecutor(4) as pool:
        results = list(pool.map(audit, rows))
    hits = [hit for _, matches in results for hit in matches]
    print(
        "Verified catalogs",
        len(results),
        "total rows",
        sum(n for n, _ in results),
        "matches",
        len(hits),
    )
    OUT.mkdir(exist_ok=True, parents=True)
    with (OUT / "catalog_matches.csv").open("w", newline="") as f:
        csv.writer(f).writerows(
            [
                (
                    "search_interval",
                    "tic",
                    "fitted_period_days",
                    "official_mes_for_that_other_period",
                    "file",
                ),
                *hits,
            ]
        )


if __name__ == "__main__":
    main()
