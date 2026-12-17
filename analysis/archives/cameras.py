"""Read sector, camera and CCD from the original TESS FITS headers, offline."""

import base64
import hashlib
import re

from review.verify_tess import combine
from . import ROOT, OUT, read, require, save


def tess_detectors():
    worksheet = (ROOT / "worksheet/TOI-876-worksheet.html").read_bytes()
    embedded = dict(re.findall(rb'id="fits(\d+)">([^<]+)</script>', worksheet))
    sources = read(ROOT / "review/tess_sources.csv")
    require(len(embedded) == 8 and len(sources) == 9, "TESS source count")
    detectors = {}
    for source in sources:
        sector = int(source["sector"])
        if sector == 110:
            data = (ROOT / "ffi/32497972/110.fits").read_bytes()
        else:
            data = base64.b64decode(embedded[str(sector).encode()], validate=True)
        require(
            hashlib.sha256(data).hexdigest() == source["sha256_at_retrieval"],
            f"Source hash for Sector {sector}",
        )
        # Only three integer primary-header cards are needed. No FITS dependency.
        header = {}
        for offset in range(0, len(data), 80):
            card = data[offset : offset + 80].decode("ascii")
            key = card[:8].strip()
            if key == "END":
                break
            if key in ("SECTOR", "CAMERA", "CCD"):
                header[key] = int(card[10:].split("/")[0])
        require(header["SECTOR"] == sector and sector not in detectors, f"Sector {sector}")
        detectors[sector] = (header["CAMERA"], header["CCD"])
    return detectors


def camera_tables():
    detectors = tess_detectors()
    windows = read(ROOT / "checks/windows.csv")
    require(set(detectors) == {int(w["sector"]) for w in windows}, "Sector coverage")
    require(len(windows) == len({w["cycle"] for w in windows}) == 90, "Unique TESS events")
    total_weight = sum(float(w["se"]) ** -2 for w in windows)

    def stats(sectors):
        selected = [(float(w["depth"]), float(w["se"])) for w in windows
                    if int(w["sector"]) in sectors]
        depth, error = combine(selected)
        weight = sum(se ** -2 for _, se in selected)
        return dict(
            events=len(selected),
            positive_depth=sum(d > 0 for d, _ in selected),
            depth_ppm=f"{depth:.5f}",
            scaled_se_ppm=f"{error:.5f}",
            weight_pct=f"{100 * weight / total_weight:.5f}",
        )

    sectors = [
        dict(sector=s, camera=c, ccd=d, **stats([s]))
        for s, (c, d) in sorted(detectors.items())
    ]
    cameras = []
    for c in sorted({x[0] for x in detectors.values()}) + ["all"]:
        group = sorted(s for s, (cam, _) in detectors.items() if c == "all" or cam == c)
        cameras.append(dict(camera=c, sectors=" ".join(map(str, group)), **stats(group)))
    return {"tess_cameras.csv": cameras, "tess_sectors.csv": sectors}


if __name__ == "__main__":
    for name, table in camera_tables().items():
        save(OUT / name, table)
        print(name, len(table), "rows")
