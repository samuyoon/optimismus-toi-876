"""Independent diagnostic for TIC 32497972. Not NASA SPOC or its TESS search code."""

import csv
import json
from dataclasses import dataclass
from functools import lru_cache
from xml.etree import ElementTree as ET

import bottleneck as bn
import numpy as np
from astropy.io import fits
from paths import CACHE, ROOT
from scipy.fft import irfft, rfft
from scipy.interpolate import CubicSpline

EARLY = (5, 6, 32, 33)
LATE = (98, 107, 108, 109)
HOURS = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.5, 5.0, 6.0, 7.5, 9.0, 10.5, 12.5, 15.0)
# Read both timing models from this research snapshot, with no new fit.
with (ROOT / "checks/fit_full_32497.csv").open() as f:
    fit = {row[""]: float(row["0.5"]) for row in csv.DictReader(f)}
prediction = json.loads((ROOT / "predictions/32497972.json").read_text())
PERIOD, EPOCH = fit["period_days"], fit["btjd"]
PRIOR_PERIOD, PRIOR_EPOCH = prediction["period"], prediction["center"]
TIC = 32497972
LO = np.array(
    [
        0.111540743350,
        0.494623890398,
        0.751133908021,
        0.315250351709,
        -0.226264693965,
        -0.129766867567,
        0.097501605587,
        0.027522865530,
        -0.031582039318,
        0.000553842201,
        0.004777257511,
        -0.001077301085,
    ]
)


def arr(x):
    return np.array(x, dtype=np.float64)


def group(x):
    return np.flatnonzero(np.diff(np.r_[0, x, 0])).reshape(-1, 2)


def center_median(a, m):
    return bn.move_median(np.pad(a, (m // 2, m - 1 - m // 2), mode="wrap"), m)[m - 1 :]


@lru_cache(None)
def shape():
    source = next((CACHE / "src").rglob("load_master_pulse_polyfit.m")).read_text()
    raw = np.fromstring(source.split("polyFit = [")[1].split("]")[0], sep=" ")
    assert len(raw) > 100 and np.allclose(raw, raw[::-1], atol=0.03)
    return CubicSpline(np.linspace(0, 1, len(raw)), raw)


def template(m, kind="poly"):
    if kind == "box":
        return -np.ones(m)
    vals = shape()((np.arange(m) + 0.5) / m)
    return vals / abs(vals.min())


def estimated_weights(good, large=720, medium=720):
    """Approximate Kepler-type taper around major gaps. Not the TPS gap classifier."""
    n = len(good)
    w = good.astype(float)
    for i, j in [(0, 0), (n, n), *group(~good)]:
        width = large if j - i >= 300 or i == 0 or j == n else (medium if j - i >= 100 else 0)
        if width:
            r = np.arange(1, width + 1) / width
            taper = 1 - (1 - r) * np.exp(-2 * r)
            w[j : j + width] = np.minimum(w[j : j + width], taper[: min(width, n - j)])
            w[max(i - width, 0) : i] = np.minimum(
                w[max(i - width, 0) : i], taper[: min(width, i)][::-1]
            )
    return w


def fill(flux, valid, seed=876, trend=1441, fill_mode="random"):
    """Normalize a sector, remove a running median and fill internally for the transform only."""
    x = flux.copy()
    x[~valid] = np.nan
    x = x / np.nanmedian(x) - 1
    if trend:
        m = bn.move_median(np.pad(x, trend // 2, constant_values=np.nan), trend, min_count=24)[
            trend - 1 :
        ]
        x -= m
    good = np.isfinite(x)
    z = x[good]
    scale = np.nanmedian(abs(np.diff(z))) / (0.6745 * np.sqrt(2))
    rng = np.random.default_rng(seed)
    if fill_mode in ("random", "mean", "linear", "weak"):
        x[~good] = rng.normal(0.0, scale, (~good).sum())
        if fill_mode != "random":
            for i, j in group(~good):
                if j - i < 100:
                    if fill_mode == "mean":
                        x[i:j] = 0.0
                    if fill_mode == "weak":
                        x[i:j] *= 0.35
                    if fill_mode == "linear":
                        x[i:j] = np.linspace(x[max(i - 1, 0)], x[min(j, len(x) - 1)], j - i + 2)[
                            1:-1
                        ]
    elif fill_mode == "resample":
        x[~good] = rng.choice(z, size=(~good).sum())
    elif fill_mode == "reflect":
        ii = np.flatnonzero(good)
        for i, j in group(~good):
            k = np.searchsorted(ii, i)
            n = j - i
            left = n // 2 if 0 < k < len(ii) else (n if k == len(ii) else 0)
            if left:
                x[i : i + left] = np.resize(z[:k][::-1], left)
            if n > left:
                x[i + left : j] = np.resize(z[k:][::-1], n - left)
    else:
        raise ValueError(fill_mode)
    return x


def wave(x, hours=1.5, window=7.0, kind="poly", reverse=False, shift=0):
    """Nondecimated db6 analysis, robust local whitening, band-wise matched filtering."""
    m = round(hours * 30)
    n = len(x)
    length = 1 << int(n - 1).bit_length()
    y = np.pad(x, (0, length - n), mode="symmetric")
    s = template(m, kind)
    lo = LO[::-1] if reverse else LO
    hi = lo[::-1] * (-1.0) ** np.arange(len(lo))
    X = rfft(y)
    S = rfft(s, n=length)
    banks = []
    lowpass = 1.0
    for b in range(int(np.log2(length)) - int(np.floor(np.log2(len(lo))))):
        step = 2**b
        taps = np.arange(len(lo)) * step
        band = lowpass * rfft(np.bincount(taps, weights=hi, minlength=length))
        lowpass = lowpass * rfft(np.bincount(taps, weights=lo, minlength=length))
        data = irfft(X * band)
        model = irfft(S * band)
        width = int(np.floor(window * m)) * step
        dev = (
            center_median(abs(data), min(9000, width))
            if width < length
            else np.full(length, np.median(abs(data)))
        )
        weights = (0.6745 / np.maximum(dev, 1.0e-14)) ** 2
        banks.append((step, data, model, weights))
    means = np.array([np.mean(w) for step, _, _, w in banks if 200 * step < length])
    typical = np.median(means)
    cutoff = typical + 6 * 1.4826 * np.median(abs(means - typical))
    corr = np.zeros(len(X), complex)
    norm2 = np.zeros(len(X), complex)
    for step, data, model, w in banks:
        if 200 * step >= length and np.mean(w) > cutoff:
            w.fill(typical)
        corr += rfft(data * w) * rfft(model).conj() / (2 * step)
        norm2 += rfft(w) * rfft(model**2).conj() / (2 * step)
    roll = m // 2 + shift
    return np.roll(irfft(corr), roll)[:n], np.sqrt(np.maximum(np.roll(irfft(norm2), roll)[:n], 0))


def interp_time(t):
    good = np.isfinite(t)
    ind = np.flatnonzero(good)
    k = np.arange(len(t))
    return np.interp(k, ind, t[ind] - ind / 720) + k / 720


@dataclass
class Sector:
    sector: int
    tic: int
    time: np.ndarray
    cadence: np.ndarray
    flux: np.ndarray
    valid: np.ndarray
    w: np.ndarray
    official: dict


def read_sector(lc, dvt=None):
    with fits.open(lc) as f:
        a = f[1].data
        sector = int(f[0].header["SECTOR"])
        tic = int(f[0].header["TICID"])
        t = arr(a["TIME"])
        cad = a["CADENCENO"].astype(int)
        assert np.all(np.diff(cad) == 1)
        flux = arr(a["PDCSAP_FLUX"])
        valid = np.isfinite(flux) & np.isfinite(t)
        w = estimated_weights(valid)
    official = {}
    if dvt is not None:
        with fits.open(dvt) as f:
            st = f["Statistics"].data
            j = cad - int(st["CADENCENO"][0])
            assert j.min() >= 0 and j.max() < len(st) and np.array_equal(st["CADENCENO"][j], cad)
            for field in (
                "DEWEIGHTS",
                "RESIDUAL_LC",
                "TIME",
                *(nm for nm in st.names if nm.startswith("SES_")),
            ):
                official[field] = arr(st[field][j])
            assert np.nanmax(abs(t - official["TIME"])) < 0.1 / 1440
    return Sector(sector, tic, interp_time(t), cad, flux, valid, w, official)


def original(obj, h):
    tag = f"{h:.1f}".replace(".", "_")
    return (
        obj.official["SES_CORR_" + tag],
        obj.official["SES_NORM_" + tag],
        obj.official["DEWEIGHTS"],
    )


def compute(obj, h, mask=False, seed=876, trend=1441, fill_mode="random", **opts):
    valid = obj.valid.copy()
    if mask:
        assert obj.tic == TIC
        valid &= (
            np.abs((obj.time - 1457.39545 + 29.4829022 / 2) % 29.4829022 - 29.4829022 / 2) > 0.15
        )
    x = fill(obj.flux, valid, seed + obj.sector, trend, fill_mode)
    c, n = wave(x, h, **opts)
    return c, n, obj.w * valid


def indices(obj, h, epoch, period, midpoint=False):
    # Even-width templates have their center between adjacent exposures.
    off = 0 if midpoint or round(30 * h) % 2 else 1.0 / 1440
    t = obj.time - off
    cycles = np.arange(
        np.ceil((t[0] - epoch - 1 / 1440) / period),
        np.floor((t[-1] - epoch + 1 / 1440) / period) + 1,
        dtype=int,
    )
    target = epoch + period * cycles
    j = np.clip(np.searchsorted(t, target), 1, len(t) - 1)
    j -= abs(t[j - 1] - target) < abs(t[j] - target)
    assert np.all(abs(t[j] - target) < 1.05 / 1440)
    return cycles, j


def score(c, n, w):
    ok = np.isfinite(c + n + w) & (n > 0) & (w > 0)
    if not np.any(ok):
        return np.nan
    return np.dot(c[ok], w[ok]) / np.linalg.norm(n[ok])


def events(obj, h, stat, epoch=EPOCH, period=PERIOD, midpoint=False):
    _, j = indices(obj, h, epoch, period, midpoint)
    return np.array([a[j] for a in stat])


def target():
    dvt = next(CACHE.glob("*s0001-s0036*dvt.fits"))
    return [
        read_sector(next(CACHE.glob(f"*-s{s:04d}-*-s_lc.fits")), dvt if s in EARLY else None)
        for s in EARLY + LATE
    ]


def controls():
    for d in sorted((CACHE / "cal").glob("S*")):
        obj = read_sector(next(d.glob("*lc.fits")), next(d.glob("*dvt.fits")))
        a = ET.parse(next(d.glob("*dvr.xml"))).find(".//{*}planetCandidate").attrib
        yield (
            obj,
            float(a["trialTransitPulseDurationInHours"]),
            float(a["epochTjd"]),
            float(a["orbitalPeriodInDays"]),
            float(a["maxMultipleEventSigma"]),
        )
