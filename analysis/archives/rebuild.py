"""Rebuild the archive tables from verified downloads. Run from the repository root."""

import json

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord

from . import CACHE, OUT, SOURCES, read, require, save
from .cameras import camera_tables
from .fetch import check
from .spherex import process
from .surveys import observations
from .tables import derived_tables
from .timing import Ephemeris, from_mjd


def search_results(timing):
    queries = {
        "esapos_irac": "ESASky Spitzer IRAC footprint",
        "esapos_cheops": "ESASky CHEOPS footprint",
        "esapos_om": "ESASky XMM-Newton OM footprint",
        "esa_corot_exo": "ESASky CoRoT exoplanet targets",
        "esa_corot_ast": "ESASky CoRoT asteroseismology targets",
        "esa_center_cheops": "ESASky CHEOPS pointing centers",
        "esa_center_irac": "ESASky Spitzer IRAC pointing centers",
        "ngts_sources1": "ESO NGTS V1",
        "ngts_sources2": "ESO NGTS V2",
        "kelt": "NASA Exoplanet Archive KELT",
        "wasp": "NASA Exoplanet Archive SuperWASP",
    }
    rows = []
    for name, description in queries.items():
        source = name + ".csv"
        rows.append(dict(query=description, source=source, rows=len(read(CACHE / source))))

    mast = json.loads((CACHE / "mast.json").read_text())
    require(mast["status"] == "COMPLETE" and mast["paging"]["rowsTotal"] == len(mast["data"]),
            "Incomplete MAST response")
    inventory = pd.DataFrame(mast["data"])
    for collection in sorted(set(inventory.obs_collection) | {"HST", "JWST", "Kepler", "K2"}):
        found = inventory[inventory.obs_collection == collection]
        rows.append(dict(query="MAST " + collection, source="mast.json", rows=len(found)))
    # The two GALEX products share a visit. Test the entire bracket, without
    # pretending its midpoint or elapsed time is an exposure time.
    visits = []
    for obs_id, group in inventory[inventory.obs_collection == "GALEX"].groupby("obs_id"):
        utc, (start, end) = from_mjd([group.t_min.min(), group.t_max.max()])
        nxt = int(np.ceil((start - timing.center) / timing.period))
        prev_end = timing.epoch + timing.p * (nxt - 1) + timing.half
        next_start = timing.epoch + timing.p * nxt - timing.half
        require(np.all((start > prev_end) & (end < next_start)), "GALEX time range overlaps a draw")
        visits.append(dict(
            obs_id=obs_id, products=len(group), utc_start=utc.isot[0], utc_end=utc.isot[1],
            btjd_start=start, btjd_end=end, previous_cycle=nxt - 1, next_cycle=nxt,
            min_hours_after_previous=24 * (start - prev_end.max()),
            min_hours_before_next=24 * (next_start.min() - end),
        ))
    archive = json.loads((CACHE / "ch5deg.json").read_text())
    args = {p["variableName"]: p for p in archive["parameters"]}
    pointings = SkyCoord(args["ra_deg"]["doubleValues"], args["dec_deg"]["doubleValues"], unit="deg")
    separation = pointings.separation(SkyCoord(84.10938, -24.2445, unit="deg")).deg
    rows.append(dict(query="DACE CHEOPS 5 deg", source="ch5deg.json", rows=len(pointings),
                     nearest_deg=separation.min()))
    return pd.DataFrame(rows), pd.DataFrame(visits)


def main():
    for source in read(SOURCES):
        check(source, (CACHE / source["file"]).read_bytes())
    timing = Ephemeris()
    images, pixels = process(timing)
    ledger, photometry = observations(timing, images)
    catalogs, galex = search_results(timing)
    data = {
        "observations.csv": ledger,
        "relative_photometry.csv": photometry,
        "spherex_pixels.csv": pixels,
        "catalog_searches.csv": catalogs,
        "galex_visit.csv": galex,
    }
    OUT.mkdir(exist_ok=True, parents=True)
    for filename, table in data.items():
        table.to_csv(OUT / filename, index=False, float_format="%.13g", lineterminator="\n")
    for name, table in {**camera_tables(), **derived_tables()}.items():
        save(OUT / name, table)
    print(f"Checked {len(ledger)} records against {len(timing.p)} joint timing draws.")
    print((OUT / "coverage.csv").read_text())


if __name__ == "__main__":
    main()
