"""Project the joint timing samples to archival visits. The fractions are conditional
on a circular transit, constant period and published model, with no jitter or
alternative source. They measure timing overlap only. Ground-based times are
exposure midpoints. Apply this to individual measurements, never coadd as events.
Run from a copy of the frozen discovery repository.
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path("analysis").resolve()))
from orbit876 import summary

out = Path(__file__).resolve().parents[2] / "checks/followup"


def main():
    draws = summary(np.load("checks/fit_full_32497.npz")["samples"])
    period = draws.period_days.to_numpy()
    epoch = 2457000 + draws.btjd.to_numpy()
    half = draws.duration_h.to_numpy() * 30
    flat = draws.flat_h.to_numpy() * 30
    records = []

    def measure(survey, source, image, band, t, c, quality):
        delta = (t - epoch - c * period) * 1440
        low, median, high = np.quantile(delta, [0.16, 0.5, 0.84])
        assert abs(median) < 90
        inside = np.count_nonzero(abs(delta) < half)
        full = np.count_nonzero(abs(delta) < flat)
        records.append(
            dict(
                survey=survey,
                source=source,
                image=image,
                band=band,
                bjd_tdb=t,
                cycle=c,
                screen_pass=quality,
                offset_p16_min=low,
                offset_median_min=median,
                offset_p84_min=high,
                samples=len(draws),
                overlap_draws=inside,
                inside_fraction=inside / len(draws),
                flat_draws=full,
                flat_fraction=full / len(draws),
            )
        )

    for q in pd.read_csv(out / "other_in_window.csv").itertuples():
        measure(q.survey, q.match, q.image, q.filter, q.bjd_tdb, q.cycle, q.use)
    for q in pd.read_csv(out / "ztf_forced.csv").itertuples():
        if q.inside:
            measure("ZTF", "field", q.filefracday, q.filtercode, q.mid_bjd_tdb, q.cycle, q.passes)
    for q in pd.read_csv(out / "gaia_band_timing.csv").itertuples():
        if q.inside_nominal:
            measure(
                "Gaia",
                "A" if q.tic == 32497972 else "B",
                q.transit_id,
                q.band,
                q.bjd_tdb,
                q.cycle,
                q.basic_good,
            )
    df = pd.DataFrame(records).sort_values(["bjd_tdb", "source"])
    df.to_csv(out / "archive_overlap.csv", index=False)
    print(
        df[df.screen_pass & (df.source != "A")][
            [
                "survey",
                "source",
                "band",
                "image",
                "offset_p16_min",
                "offset_median_min",
                "offset_p84_min",
                "inside_fraction",
                "flat_fraction",
            ]
        ]
        .round(3)
        .to_string(index=False)
    )


if __name__ == "__main__":
    main()
