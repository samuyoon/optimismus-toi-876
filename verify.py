"""Check the public snapshot offline with Python 3.10+."""
import base64
import csv
import hashlib
from pathlib import Path
import re
import subprocess
import sys

root = Path(__file__).resolve().parent


def digest(data):
    return hashlib.sha256(data).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    entries = (root / "SHA256SUMS").read_text().splitlines()
    for line in entries:
        expected, name = line.split("  ", 1)
        require(digest((root / name).read_bytes()) == expected, name)
    print(f"Verified {len(entries)} files.", flush=True)
    html = (root / "worksheet/TOI-876-worksheet.html").read_bytes()
    embedded = dict(re.findall(rb'id="fits(\d+)">([^<]+)</script>', html))
    with (root / "review/tess_sources.csv").open() as source:
        rows = list(csv.DictReader(source))
    require(len(embedded) == 8 and len(rows) == 9, "sector count")
    for row in rows:
        sector = row["sector"]
        if sector == "110":
            data = (root / "ffi/32497972/110.fits").read_bytes()
        else:
            data = base64.b64decode(embedded[sector.encode()], validate=True)
        require(digest(data) == row["sha256_at_retrieval"], f"Sector {sector}")
    print("Eight embedded SPOC FITS and the Sector 110 cutout match the source hashes.", flush=True)
    subprocess.run([sys.executable, str(root / "review/verify_tess.py")], check=True)
    subprocess.run([sys.executable, str(root / "analysis/threshold/verify.py")], check=True)


if __name__ == "__main__":
    main()
