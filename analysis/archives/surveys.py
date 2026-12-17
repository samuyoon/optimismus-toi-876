"""Produce a time and quality record for each archival measurement or image."""

import re

import numpy as np
import pandas as pd
from astropy.time import Time

from . import CACHE, require
from .timing import from_hjd, from_mjd

COLUMNS = [
    "survey", "reference", "exposure", "field", "band", "utc", "btjd", "cycle",
    "minutes_from_center", "timing_fraction", "nominal_in", "overlap_29d", "quality",
    "offset_arcsec",
]


def reasons(table, **failures):
    result = pd.Series("", index=table.index)
    for label, mask in failures.items():
        result.loc[mask] += label + "|"
    return result.str.rstrip("|").replace("", "pass")


def wise(timing, neo):
    file = "neo.csv" if neo else "allwise.csv"
    q = pd.read_csv(CACHE / file, dtype={"cc_flags": str, "moon_masked": str})
    q["reference"] = q.source_id if neo else q.frame_id
    q["exposure"] = q.reference
    q["band"] = "W1 W2"
    common = dict(
        artifacts=q.cc_flags.ne("0000"), saa=~(q.saa_sep > 0), multiple=q.nb.ne(1),
    )
    if neo:
        q["quality"] = reasons(
            q, **common, frame=~(q.qual_frame > 0), moon=q.moon_masked.ne("00"),
            photometry=q.ph_qual.ne("AA"), saturation=q.w1sat.ne(0) | q.w2sat.ne(0),
        )
    else:
        q["quality"] = reasons(
            q, **common, frame=~(q.qi_fact > 0), moon=~q.moon_masked.str.fullmatch("0+", na=False),
            error=~((q.w1sigmpro_ep > 0) & (q.w2sigmpro_ep > 0)),
        )
    name = "NEOWISE" if neo else "AllWISE"
    q = timing.tag(name, q, from_mjd(q.mjd), (q.ra, q.dec))
    if neo:
        # IRSA's single-exposure supplement lists the individual W1/W2 offsets
        # from the catalog frame time. Check the selection at both clocks.
        seconds = np.where(q.mjd < 57196.47882488, 1.57, 0.57)
        shifted = timing.tag(name, q.copy(), from_mjd(q.mjd - seconds / 86400))
        require(q.cycle.equals(shifted.cycle) and q.nominal_in.equals(shifted.nominal_in)
                and q.overlap_29d.equals(shifted.overlap_29d)
                and (q.timing_fraction > 0.90).equals(shifted.timing_fraction > 0.90)
                and (q.timing_fraction < 0.01).equals(shifted.timing_fraction < 0.01),
                "Review NEOWISE band timing offsets")
    return q


def asas(timing):
    raw = (CACHE / "asas3txt").read_text()
    rows = []
    for block in raw.split("LIGHT CURVE BEGINS NEXT LINE")[-1].split("#dataset=")[1:]:
        field = block.splitlines()[0].split()[-1]
        label = re.search(r"#desig=\s+(\S+)", block)[1]
        ra = 15 * float(re.search(r"#ra=\s+([0-9.]+)", block)[1])
        dec = float(re.search(r"#dec=\s+([-0-9.]+)", block)[1])
        for line in block.splitlines()[1:]:
            if not line.strip() or line.startswith("#"):
                continue
            values = line.split()
            require(len(values) == 13, f"ASAS-3 row format in {field}")
            date, grade, frame = values[0], values[11], values[12]
            rows.append(dict(
                field=field, band="V", reference=f"{label}/{field}/{frame}/{date}",
                exposure=f"{field}/{frame}/{date}", ra=ra, dec=dec, grade=grade,
                hjd=2450000 + float(date), mag0=float(values[1]), err0=float(values[6]),
            ))
    q = pd.DataFrame(rows)
    q = timing.tag("ASAS-3", q, from_hjd(q.hjd.to_numpy()), (q.ra, q.dec))
    q["quality"] = reasons(
        q, grade=~q.grade.isin(["A", "B"]), position=~(q.offset_arcsec < 6),
        magnitude=~q.mag0.between(0, 25), error=~(q.err0 > 0),
    )
    return q


def panstarrs(timing):
    detections = pd.read_csv(CACHE / "ps1det.csv")
    q = detections[detections.objID == 78900841091777214].copy()
    q["reference"] = q.detectID.astype(str)
    q["exposure"] = q.imageID.astype(str)
    q["band"] = q.filterID.map(dict(enumerate("grizy", start=1)))
    q["quality"] = reasons(
        q, satstar=(q.infoFlag & 128) != 0, badpsf=(q.infoFlag & 1024) != 0,
        defect=(q.infoFlag & 2048) != 0, saturated=(q.infoFlag & 4096) != 0,
        flux=~(q.psfFlux > 0), error=~(q.psfFluxErr > 0), psf=~(q.psfQfPerfect >= 0.85),
    )
    return timing.tag("PanSTARRS", q, from_mjd(q.obsTime), (q.ra, q.dec))


def skymapper(timing):
    q = pd.read_csv(CACHE / "smobs.csv")
    require(q.object_id.eq(23353317).all(), "SkyMapper object identifier")
    q["reference"] = q.image_id.astype(str) + "/" + q.ccd.astype(str)
    q["exposure"] = q.image_id.astype(str)
    q["band"] = q["filter"]
    q["quality"] = reasons(
        q, flags=q["flags"].ne(0), pixels=q.nimaflags.ne(0),
        image=~(q.img_qual <= 2), error=~((q.e_mag_psf > 0) & (q.e_mag_psf < 0.1)),
    )
    midpoint = q.date + q.exp_time / 172800
    return timing.tag("SkyMapper", q, from_mjd(midpoint), (q.ra_img, q.decl_img))


def twomass(timing):
    inventory = pd.read_csv(CACHE / "irsaobs.csv")
    scan = inventory[inventory.obs_collection == "twomass_allsky"].iloc[0]
    require(scan.starttime == scan.endtime, "Expected a single 2MASS scan timestamp")
    q = pd.DataFrame([dict(reference="twomass_allsky", exposure="2MASS", quality="timing_only")])
    return timing.tag("2MASS", q, from_mjd([scan.starttime]))


def lco(timing):
    q = pd.read_csv(CACHE / "lco_frame_index.csv")
    require(q.id.is_unique and q.reduction_level.eq(91).all(), "Check LCO frame selection")
    q["reference"] = q.id.astype(str)
    q["exposure"] = q.reference
    q["field"] = q.site_id
    q["band"] = q.primary_optical_element
    q["quality"] = "timing_only"
    stamp = pd.to_datetime(q.observation_date, utc=True, format="mixed")
    utc = Time(stamp.dt.tz_localize(None).to_numpy(dtype="datetime64[ns]"), scale="utc")
    return timing.tag("LCO", q, from_mjd(utc.mjd + q.exposure_time / 172800))


def relative_photometry(q, band, mag, error):
    """Publish differences per field rather than the provider's original light curve."""
    good = q[q.quality.eq("pass") & ~q.overlap_29d].copy()
    # A common offset within each field cancels in the local brightness comparison.
    level = good.groupby("field")[mag].transform("median") if "field" in good else good[mag].median()
    return pd.DataFrame(dict(
        survey=good.survey, reference=good.reference, band=band,
        relative_mmag=1000 * (good[mag] - level),
        error_proxy_pct=40 * np.log(10) * good[error],
    ))


def observations(timing, spectral_images):
    neo, optical = wise(timing, True), asas(timing)
    tables = [
        neo, wise(timing, False), panstarrs(timing), skymapper(timing),
        spectral_images, twomass(timing), optical, lco(timing),
    ]
    ledger = pd.concat([q.reindex(columns=COLUMNS) for q in tables], ignore_index=True)
    require(not ledger.duplicated(["survey", "reference"]).any(), "Ambiguous observation keys")
    flux = pd.concat([
        relative_photometry(neo, "W1", "w1mpro", "w1sigmpro"),
        relative_photometry(neo, "W2", "w2mpro", "w2sigmpro"),
        relative_photometry(optical, "V", "mag0", "err0"),
    ], ignore_index=True)
    return (ledger.sort_values(["survey", "btjd", "reference"]),
            flux.sort_values(["survey", "reference", "band"]))
