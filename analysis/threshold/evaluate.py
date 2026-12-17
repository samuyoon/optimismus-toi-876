"""Fixed timing scores, model checks, and per-event diagnostics. Run after fetch.py."""

import csv
import math
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree as ET

import numpy as np
from matched import (
    EARLY,
    EPOCH,
    HOURS,
    PERIOD,
    PRIOR_EPOCH,
    PRIOR_PERIOD,
    compute,
    controls,
    estimated_weights,
    events,
    indices,
    original,
    read_sector,
    score,
    target,
)
from paths import CACHE, OUT


def write(name, header, rows):
    with open(OUT / (name + ".csv"), "w", newline="") as f:
        csv.writer(f).writerows([header, *rows])


def fixed(objs, stats, h=1.5, epoch=EPOCH, period=PERIOD):
    return np.hstack([events(o, h, st, epoch, period) for o, st in zip(objs, stats, strict=True)])


def measured(arr):
    c, n, w = arr
    valid = np.isfinite(c + n + w) & (n > 0)
    return [
        int(valid.sum()),
        int((valid & (w > 0)).sum()),
        score(c, n, w),
        score(c, n, (w > 0).astype(float)),
        score(c, n, np.ones_like(w)),
    ]


def archived(objs):
    rows = []
    for h in HOURS:
        sts = [original(o, h) for o in objs]
        row = [h, *measured(fixed(objs, sts, h))]
        row += [
            score(*fixed(objs, sts, h, e, p))
            for e, p in [
                (PRIOR_EPOCH, PRIOR_PERIOD),
                (EPOCH - 2 / 1440, PERIOD),
                (EPOCH + 2 / 1440, PERIOD),
            ]
        ]
        rows.append(row)
    write(
        "archived_four",
        [
            "hours",
            "finite_samples",
            "positive_weights",
            "weighted",
            "unit_weight_positive_only",
            "unit_weight_all_finite",
            "weighted_pre_110",
            "weighted_minus_2min",
            "weighted_plus_2min",
        ],
        rows,
    )
    print("Archived, 1.5 h", rows[2], "max at fixed timing", max(rows, key=lambda z: z[3]))


def selected(sector):
    cat = next(CACHE.glob(f"*-s{sector:04d}-s{sector:04d}*tcestats.csv"))
    with cat.open() as f:
        rows = list(csv.DictReader(l for l in f if not l.startswith("#")))
    counts = Counter(r["ticid"] for r in rows)
    ranked = []
    for r in rows:
        if counts[r["ticid"]] != 1 or int(r["tce_plnt_num"]) != 1 or r["tce_full_conv"] != "true":
            continue
        period = float(r["tce_period"])
        dur = float(r["tce_duration"])
        depth = float(r["tce_depth"])
        if not (
            float(r["tce_num_transits"]) >= 4
            and 7.1 <= float(r["tce_max_mult_ev"]) <= 13.0
            and 0.5 <= dur <= 4
            and 0.7 <= period <= 5
            and depth > 0
        ):
            continue
        distance = (
            abs(math.log(period / 2.1427762))
            + abs(math.log(dur / 1.63))
            + 0.2 * abs(math.log(depth / 1000))
        )
        ranked.append((distance, int(r["ticid"]), float(r["tce_max_mult_ev"])))
    return {tic: mes for d, tic, mes in sorted(ranked)[:3]}


def validate_controls():
    rows = []
    for o, h, e, p, official in controls():
        rc, rn, rw = original(o, h)
        for how in ("mean", "random", "reflect", "resample", "linear", "weak"):
            c, n, w = compute(o, h, fill_mode=how)
            ok = (rw > 0.98) & np.isfinite(rc + rn) & (n > 0) & (rn > 0) & o.valid
            corr = np.corrcoef(c[ok] / n[ok], rc[ok] / rn[ok])[0, 1]
            nnratio = np.median(n[ok] / rn[ok])
            approx = score(*events(o, h, (c, n, w), e, p))
            knownw = score(*events(o, h, (c, n, rw), e, p))
            wt_error = np.mean(abs(w - rw))
            rows.append(
                (
                    o.tic,
                    o.sector,
                    h,
                    e,
                    p,
                    how,
                    official,
                    approx,
                    approx - official,
                    knownw,
                    corr,
                    nnratio,
                    wt_error,
                )
            )
    for sector in (98, 107, 108, 109):
        chosen = selected(sector)
        used = {r[0]: r[6] for r in rows if r[1] == sector}
        if chosen.keys() != used.keys() or any(
            abs(used[t] - chosen[t]) >= 0.0001 for t in chosen
        ):
            raise ValueError(f"Control selection or catalog score mismatch in Sector {sector}")
    write(
        "controls",
        [
            "tic",
            "sector",
            "hours",
            "xml_epoch_btjd",
            "xml_period_days",
            "fill",
            "spoc_mes",
            "reconstructed",
            "error",
            "with_published_weights",
            "off_event_ses_correlation",
            "median_norm_ratio",
            "mean_absolute_weight_difference",
        ],
        rows,
    )
    for how in ("mean", "random"):
        r = [row for row in rows if row[5] == how]
        d = np.array([row[8] for row in r])
        print(
            "Reference detections",
            how,
            len(d),
            "median |error|, max |error|, RMSE",
            np.median(abs(d)),
            max(abs(d)),
            np.mean(d * d) ** 0.5,
        )


def target_controls():
    rows = []
    for xml in sorted(CACHE.glob("*dvr.xml")):
        a = ET.parse(xml).find(".//{*}planetCandidate").attrib
        e = float(a["epochTjd"])
        p = float(a["orbitalPeriodInDays"])
        h = float(a["trialTransitPulseDurationInHours"])
        real = float(a["maxMultipleEventSigma"])
        sectors = {"s0001-s0036": EARLY, "s0001-s0006": (5, 6), "s0032-s0032": (32,)}
        key = next(k for k in sectors if k in xml.name)
        stars = [
            read_sector(
                next(CACHE.glob(f"*-s{s:04d}-*-s_lc.fits")),
                Path(str(xml).replace("_dvr.xml", "_dvt.fits")),
            )
            for s in sectors[key]
        ]
        for how in ["mean", "random"]:
            st = [compute(o, h, fill_mode=how) for o in stars]
            raw = score(*fixed(stars, st, h, e, p))
            wt = [(c, n, o.official["DEWEIGHTS"]) for o, (c, n, w) in zip(stars, st)]
            calc = score(*fixed(stars, wt, h, e, p))
            rows.append((key, h, e, p, how, real, raw, calc, calc - real))
    write(
        "other_signals_same_star",
        [
            "archive_run",
            "hours",
            "epoch_btjd",
            "xml_search_period_days",
            "fill",
            "spoc_mes",
            "reconstructed",
            "with_published_weights",
            "error_with_published_weights",
        ],
        rows,
    )


def per_event(objs, stats, label):
    rows = []
    for o, st in zip(objs, stats):
        cycles, ids = indices(o, 1.5, EPOCH, PERIOD)
        for k, j in zip(cycles, ids):
            t = EPOCH + k * PERIOD
            c, n, w = [z[j] for z in st]
            overlap = abs((t - 1457.39545 + 29.4829022 / 2) % 29.4829022 - 29.4829022 / 2) < 0.15
            use = bool(np.isfinite(c + n + w) and n > 0 and w > 0)
            rows.append(
                [
                    o.sector,
                    "archived residual" if o.official else label,
                    k,
                    t,
                    o.cadence[j],
                    o.time[j],
                    (o.time[j] - t) * 1440,
                    bool(o.valid[j]),
                    bool(overlap),
                    c,
                    n,
                    w,
                    use,
                    w * c if use else 0,
                    n * n if use else 0,
                ]
            )
    write(
        "events_" + label,
        [
            "sector",
            "source",
            "cycle",
            "predicted_btjd",
            "cadence",
            "cadence_btjd_interpolated_if_missing",
            "offset_min",
            "finite_measurement",
            "overlaps_prior_mask",
            "C",
            "N",
            "w",
            "used",
            "weighted_numerator",
            "denominator_squared",
        ],
        rows,
    )
    assert len({r[2] for r in rows}) == len(rows)


def timing_grid(objs, stats, how):
    # All offset pairs in a limited diagnostic grid. These are correlated trials.
    rows = []
    for dp in np.arange(-10, 11):
        for dt in np.arange(-12, 13):
            r = fixed(objs, stats, 1.5, EPOCH + dt / 1440, PERIOD + dp / 1e6)
            rows.append([dp, dt, score(*r)])
    write(
        "local_timing_" + how,
        ["period_shift_microdays", "epoch_shift_minutes", "diagnostic"],
        rows,
    )
    print("Local 21 x 25 grid, " + how, "largest diagnostic", max(rows, key=lambda z: z[2]))


def target_results(ts):
    archived(ts[:4])
    rows = []
    bysector = []
    for h in HOURS:
        early = [original(o, h) for o in ts[:4]]
        options = [("random", True, 1441)]
        if h == 1.5:
            options += [
                (m, True, 1441) for m in ["mean", "weak", "reflect", "linear", "resample"]
            ]
            options += [
                ("mean", False, 1441),
                ("random", False, 1441),
                ("mean", True, 0),
                ("random", True, 0),
            ]
        for how, mask, trend in options:
            calc = [compute(o, h, mask=mask, fill_mode=how, trend=trend) for o in ts]
            hybrid = early + calc[4:]
            raw = fixed(ts, calc, h)
            both = fixed(ts, hybrid, h)
            other = fixed(ts, hybrid, h, PRIOR_EPOCH, PRIOR_PERIOD)
            observed = score(*fixed(ts[:4], early, h))
            late = score(*fixed(ts[4:], calc[4:], h))
            modeled_w = [
                (c, n, (o.official["DEWEIGHTS"] * (w > 0)) if o.official else w)
                for o, (c, n, w) in zip(ts, calc)
            ]
            main = score(*both)
            orig_w = score(*fixed(ts, modeled_w, h))
            rows.append(
                [
                    h,
                    how,
                    mask,
                    trend,
                    observed,
                    late,
                    main,
                    score(*other),
                    score(*raw),
                    orig_w,
                    measured(both)[1],
                ]
            )
            if h == 1.5 and how in ("random", "mean") and mask and trend:
                per_event(ts, hybrid, how)
                timing_grid(ts, hybrid, how)
                for o, st, cs in zip(ts, hybrid, calc):
                    ev = events(o, h, st)
                    _, cnt, scr, *_ = measured(ev)
                    estimate = score(*events(o, h, cs))
                    bysector.append(
                        [
                            o.sector,
                            how,
                            "archived residual" if o.official else "reconstructed",
                            ev.shape[1],
                            cnt,
                            scr,
                            estimate,
                        ]
                    )
                print("Reference settings", rows[-1])
                if how == "random":
                    initial = [
                        (c, n, estimated_weights(o.valid, 720, 144) * (w > 0))
                        for o, (c, n, w) in zip(ts, calc)
                    ]
                    print("Earlier gap-taper experiment", score(*fixed(ts, initial, h)))
    write(
        "sensitivity",
        [
            "hours",
            "fill",
            "mask_other_signal_in_reconstruction",
            "trend_samples",
            "archived_early",
            "reconstructed_late",
            "combined_full_timing",
            "combined_pre_110_timing",
            "reconstructed_all",
            "reconstructed_all_with_early_published_weights",
            "used_centers",
        ],
        rows,
    )
    write(
        "per_sector",
        [
            "sector",
            "fill",
            "source_for_combined_result",
            "possible_centers",
            "used_centers",
            "score_for_combined_result",
            "reconstructed_score",
        ],
        bysector,
    )


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True, parents=True)
    target_results(target())
    validate_controls()
    target_controls()
