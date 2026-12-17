"""Compare exposure times to the existing TESS fit, without fitting a new period."""

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import SkyCoord, get_body_barycentric
from astropy.time import Time
from astropy.utils import iers

from analysis.orbit876 import summary
from . import ROOT, require

iers.conf.auto_download = False
STAR = pd.read_csv(ROOT / "gaia/32497972.csv").iloc[0]
require(int(STAR.source_id) == 2963392606627366912, "Unexpected Gaia source")


def position(t):
    """Gaia DR3 position in ICRS, propagating the catalog proper motion from 2016."""
    years = t.jyear - 2016
    ra = STAR.ra + years * STAR.pmra / (3.6e6 * np.cos(np.deg2rad(STAR.dec)))
    dec = STAR.dec + years * STAR.pmdec / 3.6e6
    return SkyCoord(ra, dec, unit="deg")


def delay(body, t):
    xyz = get_body_barycentric(body, t).xyz
    return ((xyz * position(t).cartesian.xyz).sum(axis=0) / c).to_value(u.day)


def from_mjd(mjd):
    utc = Time(np.asarray(mjd), format="mjd", scale="utc")
    return utc, utc.tdb.mjd - 56999.5 + delay("earth", utc)


def from_hjd(hjd):
    # ASAS-3 reports heliocentric Julian dates. Approximate the clock as UTC.
    t = Time(hjd, format="jd", scale="utc")
    sun = delay("sun", t)
    btjd = t.tdb.jd - 2457000 + sun
    utc = Time(hjd - (delay("earth", t) - sun), format="jd", scale="utc")
    return utc, btjd


class Ephemeris:
    def __init__(self):
        with np.load(ROOT / "checks/fit_full_32497.npz") as chain:
            fit = summary(chain["samples"])
        self.p = fit.period_days.to_numpy()
        self.epoch = fit.btjd.to_numpy()
        self.half = fit.duration_h.to_numpy() / 48
        self.period, self.center, self.radius = map(np.median, (self.p, self.epoch, self.half))
        published = pd.read_csv(ROOT / "checks/fit_full_32497.csv", index_col=0)["0.5"]
        np.testing.assert_allclose(
            [self.period, self.center, self.radius],
            [published.period_days, published.btjd, published.duration_h / 48],
            rtol=1e-11,
        )

    def count(self, btjd, cycle):
        return np.count_nonzero(np.abs(btjd - self.epoch - cycle * self.p) < self.half)

    def tag(self, label, table, times, coords=None):
        utc, btjd = times
        cycles = np.rint((btjd - self.center) / self.period).astype(int)
        offsets = btjd - self.center - self.period * cycles
        overlap = np.array([self.count(t, n) for t, n in zip(btjd, cycles, strict=True)])
        table["survey"] = label
        table["utc"] = utc.utc.isot
        table["btjd"] = btjd
        table["cycle"] = cycles
        table["minutes_from_center"] = offsets * 1440
        table["nominal_in"] = np.abs(offsets) < self.radius
        table["timing_fraction"] = overlap / len(self.p)
        # Apply the same 29.48-day exclusion interval as the ASAS-SN analysis.
        other = (btjd - 1457.39545 + 29.4829022 / 2) % 29.4829022 - 29.4829022 / 2
        table["overlap_29d"] = np.abs(other) < 0.15
        if coords is not None:
            catalog = SkyCoord(*[np.asarray(col) for col in coords], unit="deg")
            table["offset_arcsec"] = position(utc).separation(catalog).arcsec
        return table
