"""Observer handoff with site UTC and local times. Offline Astropy, solar system ephemeris builtin."""

import datetime
import json
import sys
from pathlib import Path
from zoneinfo import ZoneInfo

import astropy.units as u
import numpy as np
import pandas as pd
from astropy.coordinates import AltAz, EarthLocation, SkyCoord, get_body, get_sun
from astropy.time import Time
from astropy.utils import iers

iers.conf.auto_download = False
iers.conf.auto_max_age = None
R = Path(__file__).resolve().parents[2]
OUT = R / "checks/followup"


def stamp(t):
    return t.utc.to_datetime(timezone=datetime.timezone.utc).replace(microsecond=0)


def solve(j, site, star):
    b = Time(j, format="jd", scale="tdb", location=site)
    v = b.copy()
    for it in range(4):
        v = b - v.light_travel_time(star, kind="barycentric")
    assert abs(((v.tdb + v.light_travel_time(star)).jd - j) * 86400) < 0.0002
    return v.utc


def main(repo):
    dates = pd.read_csv(repo / "checks/observing_windows.csv").query("best==1")
    pos = pd.read_csv(repo / "followup/field_positions.csv").query("jyear==2027.02")
    v = pos.iloc[0]
    star = SkyCoord(v.ra_deg, v.dec_deg, unit="deg")
    other = SkyCoord(pos.iloc[1].ra_deg, pos.iloc[1].dec_deg, unit="deg")
    print(
        "separation",
        star.separation(other).arcsec,
        star.to_string("hmsdms", precision=3),
        other.to_string("hmsdms", precision=3),
    )
    params = json.loads((repo / "predictions/32497972.json").read_text())
    draw = np.load(repo / "checks/fit_full_32497.npz")["samples"]
    P = params["period"] + draw[:, 0] * 1.0e-6
    E = 2457000 + params["center"] + draw[:, 1] / 1440.0
    prior = pd.read_csv(repo / "checks/transit_predictions.csv").set_index("cycle")
    alt = (
        pd.read_csv(repo / "checks/alternate_bls.csv")
        .query('test=="local" & flux=="PDCSAP_FLUX"')
        .iloc[0]
    )
    px = pd.read_csv(OUT / "pixel_peaks.csv").query('search=="full" & rank==1').iloc[0]
    iv = int(np.rint((np.median(E) - 2457000 - px.epoch_btjd) / px.period_days))
    arr = []
    for d in dates.itertuples():
        t = d.cycle
        q025, q50, q975 = np.quantile(E + P * t, [0.025, 0.5, 0.975])
        assert abs(q50 - prior.loc[t].center_bjd_tdb) < 1.0e-8
        site = EarthLocation.from_geodetic(d.longitude, d.latitude, d.elevation_m)
        alt_j = 2457000 + alt.epoch_btjd + t * alt.period
        px_j = 2457000 + px.epoch_btjd + (t + iv) * px.period_days
        center = solve(q50, site, star)
        old = Time(d.center_utc, scale="utc")
        assert abs((center - old).sec) < 1
        start = center - 135 * u.min
        end = center + 135 * u.min
        sample = center + np.arange(-135, 136, 1) * u.min
        coords = AltAz(location=site, obstime=sample, pressure=0 * u.Pa)
        height = star.transform_to(coords).alt.deg
        sun = get_sun(sample).transform_to(coords).alt.deg
        moon = get_body("moon", center, site)
        malt = moon.transform_to(AltAz(obstime=center, location=site, pressure=0 * u.Pa)).alt.deg
        sep = moon.separation(star.transform_to(moon.frame)).deg
        assert min(height) >= 30 and max(sun) <= -18
        tz = ZoneInfo("America/Santiago" if "Chile" in d.site else "Australia/Sydney")
        fmt = lambda dt: stamp(dt).strftime("%Y-%m-%dT%H:%M:%SZ")
        short = lambda dt: stamp(dt).astimezone(tz).isoformat()
        # A human can check the catalog times to within rounding (1 second).
        ingress = solve(prior.loc[t].first_bjd_tdb, site, star)
        egress = solve(prior.loc[t].last_bjd_tdb, site, star)
        row = dict(
            cycle=t,
            site=d.site,
            longitude_east_deg=d.longitude,
            latitude_deg=d.latitude,
            elevation_m=d.elevation_m,
            start_utc=fmt(start),
            first_utc=fmt(ingress),
            mid_utc=fmt(center),
            last_utc=fmt(egress),
            end_utc=fmt(end),
            start_local=short(start),
            end_local=short(end),
            timezone=str(tz),
            bjd_tdb=round(q50, 8),
            low_mid_utc=fmt(solve(q025, site, star)),
            high_mid_utc=fmt(solve(q975, site, star)),
            pixel_mid_utc=fmt(solve(px_j, site, star)),
            corrected_mid_utc=fmt(solve(alt_j, site, star)),
            pixel_offset_min=round((px_j - q50) * 1440, 2),
            corrected_offset_min=round((alt_j - q50) * 1440, 2),
            min_alt_deg=round(min(height), 1),
            max_sun_deg=round(max(sun), 1),
            moon_sep_deg=round(sep, 1),
            moon_alt_deg=round(malt, 1),
        )
        arr.append(row)
        print(
            t,
            row["start_utc"],
            row["mid_utc"],
            row["end_utc"],
            row["pixel_offset_min"],
            row["corrected_offset_min"],
            row["start_local"],
            row["end_local"],
        )
    pd.DataFrame(arr).to_csv(OUT / "observing_times.csv", index=False)


if __name__ == "__main__":
    main(Path(sys.argv[1]))
