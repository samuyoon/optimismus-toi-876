"""Get the pinned public files and verify each against the recorded digest."""

import csv
import hashlib
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from urllib.request import urlopen

from paths import CACHE, SOURCES


def retrieve(url):
    for attempt in range(4):
        try:
            with urlopen(url, timeout=120) as response:
                return response.read()
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def verified_bytes(name, url, sha256):
    relative = Path(name)
    if relative.is_absolute() or ".." in relative.parts:
        raise ValueError(f"Invalid cache path {relative}")
    path = CACHE / relative
    data = path.read_bytes() if path.is_file() else retrieve(url)
    if hashlib.sha256(data).hexdigest() != sha256:
        raise ValueError(f"Source differs from the research snapshot at {name}")
    if not path.exists():
        path.parent.mkdir(exist_ok=True, parents=True)
        path.write_bytes(data)
    return data


def download(row):
    size = len(verified_bytes(row["path"], row["url"], row["sha256"]))
    if size != int(row["bytes"]):
        raise ValueError(f"Size mismatch for {row['path']}")
    return size


if __name__ == "__main__":
    with (SOURCES / "threshold_inputs.csv").open() as f:
        rows = list(csv.DictReader(f))
    with ThreadPoolExecutor(4) as pool:
        sizes = list(pool.map(download, rows))
    print(len(rows), "source files verified,", sum(sizes), "bytes")
