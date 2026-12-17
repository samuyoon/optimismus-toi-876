"""Noise estimates for SPHEREx DR1 spectral images of the star."""

import warnings

import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import FITSFixedWarning, WCS
from scipy.interpolate import RegularGridInterpolator

from . import CACHE, require
from .timing import position

RADII = (2.0, 2.5, 3.0)
SOURCE = 1 << 21


def wavelength(hdus, x, y):
    # WCS-WAVE indexes detector pixels directly. The sky distortion already
    # entered the calculation of x and y and must not be applied a second time.
    header = hdus["IMAGE"].header
    tab = hdus["WCS-WAVE"].data[0]
    lookup = RegularGridInterpolator((tab["Y"], tab["X"]), tab["VALUES"])
    ix = header["CRVAL1W"] + (x + 1 - header["CRPIX1W"]) * header["CDELT1W"]
    iy = header["CRVAL2W"] + (y + 1 - header["CRPIX2W"]) * header["CDELT2W"]
    return lookup([iy, ix])[0]


def apertures(path):
    with fits.open(path, memmap=False) as h:
        header = h["IMAGE"].header
        image = h["IMAGE"].data.astype(float)
        flags = h["FLAGS"].data.astype("int64")
        variance = h["VARIANCE"].data.astype(float)
        mjd = header["MJD-AVG"]
        time = Time(mjd, format="mjd", scale="utc")
        require(header["TIMESYS"] == "UTC", path.name)
        require(header["BUNIT"] == "MJy / sr" and h["VARIANCE"].header["BUNIT"] == "MJy2 / sr2",
                "Check SPHEREx units")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            x, y = map(float, WCS(header).world_to_pixel(position(time)))
        lam, width = wavelength(h, x, y)
        yy, xx = np.indices(image.shape)
        distance = np.hypot(xx - x, yy - y)
        # Only the SOURCE bit is allowed. Reject overflows even if SOURCE is set.
        valid = ((flags & ~SOURCE) == 0) & np.isfinite(image) & np.isfinite(variance) & (variance > 0)
        center = round(y), round(x)
        annulus = (distance >= 5) & (distance <= 9) & valid
        require(annulus.any(), f"No sky for {path.name}")
        sky = np.median(image[annulus])
        info = dict(
            id=path.stem, obs_id=header["OBSID"], det=header["DETECTOR"], mjd=mjd,
            exp_s=(header["MJD-END"] - header["MJD-BEG"]) * 86400,
            x=x, y=y, lambda_um=lam, width_um=width, core_flags=flags[center],
            central_clean=valid[center], sky=sky, sky_pixels=annulus.sum(),
        )
        for radius in RADII:
            disk = distance <= radius
            use = disk & valid
            signal = np.sum(image[use] - sky)
            sigma = np.sqrt(np.sum(variance[use]))
            peak = np.unravel_index(np.argmax(np.where(disk & np.isfinite(image), image, -np.inf)),
                                    image.shape)
            yield dict(
                **info, radius_px=radius, peak_pixel_dist=distance[peak],
                aperture_pixels=disk.sum(), finite_pixels=use.sum(),
                unflagged_fraction=use.sum() / disk.sum(),
                flux_sum=signal, sigma_sum=sigma, noise_ppm=1e6 * sigma / signal if signal > 0 else np.nan,
            )


def process(timing):
    from .timing import from_mjd

    archive = pd.read_csv(CACHE / "spherex.csv")
    q = archive[archive.obs_collection.isin(["spherex_dr1", "spherex_qr3"])].copy()
    q["reference"] = q.access_url.map(lambda url: url.rsplit("?", 1)[-1].replace("/", "_"))
    q["exposure"] = q.obs_id
    q["band"] = q.reference.str.rsplit("_", n=1).str[-1]
    q = timing.tag("SPHEREx", q, from_mjd((q.t_min + q.t_max) / 2))
    expected = q[q.nominal_in & (q.timing_fraction > 0.90) & ~q.overlap_29d]
    files = sorted((CACHE / "cuts").glob("*.fits"))
    require({f.stem for f in files} == set(expected.reference), "Mismatch in SPHEREx product list")
    px = pd.DataFrame(row for file in files for row in apertures(file))
    px = timing.tag("SPHEREx", px, from_mjd(px.mjd))
    require((px.nominal_in & (px.timing_fraction > 0.90) & ~px.overlap_29d).all(),
            "FITS midpoints disagree with catalog selection")
    base = px[px.radius_px == 2.5].set_index("id")
    check = expected.set_index("reference").loc[base.index]
    require((base.obs_id == check.obs_id).all(), "Check exposure identities")
    require(((base.btjd - check.btjd).abs() * 86400 < 0.1).all(), "Check cutout midpoints")
    q["quality"] = q.reference.map(base.central_clean.map({True: "pass", False: "core_flag"}))
    q["quality"] = q.quality.fillna("not_tested")
    return q, px.sort_values(["obs_id", "det", "radius_px"])
