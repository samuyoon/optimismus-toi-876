"""Offline numerical checks of the follow-up evidence with Python 3.10+."""

from datetime import datetime, timedelta
import csv
import gzip
import itertools
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "checks"
OUT = SRC / "followup"


def check(test, detail):
    if not test:
        raise ValueError(detail)


def equal(x, y, epsilon=1.0e-6):
    check(
        math.isclose(float(x), float(y), rel_tol=1.0e-10, abs_tol=epsilon), f"Expected {y}, got {x}"
    )


def read(name, root=OUT):
    path = root / name
    with (
        gzip.open(path, "rt", newline="") if str(path).endswith(".gz") else path.open(newline="")
    ) as f:
        return list(csv.DictReader(f))


def one(rows, **criteria):
    r = [r for r in rows if all(str(r[k]) == str(v) for k, v in criteria.items())]
    check(len(r) == 1, f"Expected one row for {criteria}, got {len(r)}")
    return r[0]


def mean(rows, label="depth", err="se", floor=True):
    y = [float(r[label]) for r in rows]
    w = [float(r[err]) ** -2 for r in rows]
    z = math.fsum(v * a for v, a in zip(y, w)) / math.fsum(w)
    ratio = math.sqrt(math.fsum(a * (v - z) ** 2 for v, a in zip(y, w)) / (len(y) - 1))
    return z, max(1.0 if floor else 0.0, ratio) / math.sqrt(math.fsum(w)), sum(v > 0 for v in y)


def depths():
    rows = read("windows.csv", SRC)
    x = mean(rows)
    check((len(rows), x[2]) == (90, 73), "original timing windows")
    s = one(read("subsets.csv", SRC), subset="all")
    equal(x[0], s["depth_ppm"])
    equal(x[1], s["scaled_error_ppm"])
    photometry = read("photometry.csv", SRC)
    check(len(photometry) == 22754, "retained photometry cadence count")
    epoch_groups = defaultdict(list)
    for r in photometry:
        epoch_groups[(r["sector"], r["cycle"])].append(r)
    # windows.n_obs counts eligible samples before residual clipping. photometry.csv
    # contains only retained samples. Rebuild all event depths and propagated errors.
    duration = json.loads((ROOT / "predictions/32497972.json").read_text())["duration_h"]
    omitted = []
    for r in rows:
        key = (r["sector"], r["cycle"])
        group = epoch_groups[key]
        missing = int(r["n_obs"]) - len(group)
        if missing:
            omitted.append((key, missing))
        support = []
        values = []
        times = []
        ref = []
        for datum in group:
            t = float(datum["delta_hr"])
            if int(datum["baseline"]):
                ref.append(t)
            dt = float(datum["exposure_seconds"]) / 3600
            shape = (
                math.fsum(
                    min(
                        1,
                        max(
                            0, (0.5 * duration - abs(t + dt * (j - 4.5) / 10)) / (0.105 * duration)
                        ),
                    )
                    for j in range(10)
                )
                / 10
            )
            times.append(t)
            support.append(shape)
            values.append(float(datum["flux_ppm"]))
        norm = math.fsum(k * k for k in support)
        check(sum(k > 0 for k in support) == int(r["in_count"]), "in-window exposure count")
        dep = -math.fsum(k * y for k, y in zip(support, values)) / norm
        equal(dep, r["depth"], 0.00001)
        tm = statistics.mean(ref)
        baseline = math.fsum(support) ** 2 / len(ref) + math.fsum(
            k * (t - tm) for k, t in zip(support, times)
        ) ** 2 / math.fsum((t - tm) ** 2 for t in ref)
        err = float(r["rms"]) * math.sqrt(norm + baseline) / norm
        equal(err, r["se"], 0.00001)
    check(omitted == [(("110", "998"), 1)], "clipping inventory")
    print("Reconstructed all 90 event depths and errors from 22,754 retained measurements.")
    print(f"Nine sectors, 73/90 windows dimmer. Weighted depth {x[0]:.2f} +/- {x[1]:.2f} ppm.")
    fore = read("sector110_events.csv", SRC)
    flips = read("sector110_sign_flips.csv", SRC)
    w = [float(e["error_ppm"]) ** -2 for e in fore]
    terms = [float(e["depth_ppm"]) * v / sum(w) for e, v in zip(fore, w)]
    hits = 0
    for signs, r in zip(itertools.product([1, -1], repeat=len(fore)), flips, strict=True):
        check(signs == tuple(int(r["factor_cycle_" + e["cycle"]]) for e in fore), "sign ordering")
        val = sum(k * v for k, v in zip(signs, terms))
        equal(val, r["weighted_depth_ppm"])
        hit = int(val >= sum(terms) - 1.0e-9)
        check(hit == int(r["reaches_observed"]), "sign count")
        hits += hit
    check((len(fore), len(flips), hits) == (9, 512, 54), "Sector 110")
    print(
        f"Forecast for sector 110 alone, {sum(terms):.2f} +/- {sum(w) ** -0.5:.2f} ppm. {hits}/512 sign patterns match or exceed this depth."
    )
    r = [
        r for r in read("pixel_events.csv") if float(r["radius"]) == 1.8 and float(r["offset"]) == 0
    ]
    px = mean(r, "depth", "error")
    z = one(read("pixel_depths.csv"), radius="1.8", selection="all", offset="0.0")
    equal(px[0], z["depth_ppm"])
    equal(px[1], z["scaled_ppm"])
    check((len(r), px[2]) == (76, 60), "pixel window totals")
    peaks = read("pixel_peaks.csv")
    star = one(peaks, search="full", rank=1)
    equal(star["period_days"], 2.142776417707643, 1.0e-9)
    equal(one(peaks, search="omit108", rank=1)["period_days"], star["period_days"])
    check(
        int(star["numperiods"]) == 1035161
        and 29.48 < float(one(peaks, search="unmasked", rank=1)["period_days"]) < 29.49,
        "periodogram controls",
    )
    print(
        f"Pixel extraction, 60/76 windows dimmer. Weighted depth {px[0]:.2f} +/- {px[1]:.2f} ppm. Top period {float(star['period_days']):.8f} d."
    )
    pred = read("pixel_predictions.csv")
    evts = read("pixel_predicted_events.csv")
    check(len(pred) == 11 and len([r for r in pred if r["match"] == "True"]) == 10, "omissions")
    for v in pred:
        ev = [r for r in evts if r["omitted"] == v["omitted"]]
        check(len(ev) == int(v["windows"]), "omission window count")
        dep, err, _ = mean(ev, "depth", "error")
        equal(dep, v["depth_ppm"])
        equal(err, v["scaled_ppm"])
        check(
            (float(v["full_drift_minutes"]) < 49 and float(v["max_omitted_time_diff_minutes"]) < 49)
            == (v["match"] == "True"),
            "prediction criterion",
        )
    check(
        sum(r["match"] == "True" and r["train_sectors"] == "7" for r in pred) == 8,
        "single omissions",
    )
    inj = read("injection_recovery.csv")
    for row in read("injection_summary.csv"):
        ok = [float(k["transfer"]) for k in inj if k["injected_ppm"] == row["injected_ppm"]]
        check(len(ok) == 20, "injection count")
        equal(statistics.median(ok), row["median"])
    print("Eleven predictions and 40 signed injection checks verified.")


def spatial():
    """Recompute the motion-corrected spatial fits and check injected flux conservation."""
    group = defaultdict(list)
    fields = ("radius", "signal", "phase", "mode", "channel")
    for e in read("moment_events.csv.gz"):
        key = tuple(e[k] for k in fields)
        group[key, "all"].append(e)
        if e["sector"] != "108":
            group[key, "omit108"].append(e)
    results = read("moment_summary.csv")
    keys = {(tuple(r[k] for k in fields), r["sample"]) for r in results}
    check(
        keys == {k for k, rows in group.items() if len(rows) >= 2} and len(keys) == len(results),
        "moment coverage",
    )
    for r in results:
        events = group[tuple(r[k] for k in fields), r["sample"]]
        check(len(events) == int(r["events"]), "spatial event count")
        errors = [float(x["error_ppm"]) for x in events]
        floor = 0.75 * statistics.median(errors)
        weights = [1 / max(v, floor) ** 2 for v in errors]
        depths = [float(x["depth_ppm"]) for x in events]
        base = math.fsum(weights)
        avg = math.fsum(d * w for d, w in zip(depths, weights)) / base
        q = math.fsum(w * (d - avg) ** 2 for d, w in zip(depths, weights)) / (len(weights) - 1)
        equal(avg, r["ppm"])
        equal(base**-0.5, r["formal"])
        equal(q, r["q"])
        equal(math.sqrt(max(1, q) / base), r["scatter_scaled"])
    tests = read("moment_calibration.csv")
    check(len(tests) == 24, "aperture calibrations")
    for row in tests:
        for source in ("A", "B"):
            equal(float(row[source + "_to_A"]) + float(row[source + "_to_B"]), 400)
    print(f"Verified {len(results)} spatial fits and {len(tests)} aperture calibrations.")


def omissions(table, events, by, name, channel):
    """Drop each comparison star and remeasure the median at every event."""
    for row in table:
        if row["channel"] != channel:
            continue
        sub = []
        for event in events:
            stars = by[(channel, event["sector"], event["cycle"])]
            ref = statistics.median(
                depth for tic, depth in stars.items() if tic != row["omitted_tic"]
            )
            sub.append(
                dict(control=ref, difference=float(event["depth"]) - ref, scale=event["scale"])
            )
        check(int(row["n"]) == len(sub), name + " omission window count")
        for k in ("control", "difference"):
            val, err, n = mean(sub, k, "scale", False)
            equal(val, row[k])
            equal(err, row[k + "_se"])
            equal(n, row[k + "_positive"])


def controls():
    local = {r["tic"] for r in read("local_stars.csv")}
    wider = {r["tic"] for r in read("detector_stars.csv")}
    check(
        len(local | wider) == 130 and "32497972" not in (local | wider), "distinct comparison stars"
    )
    for name, nstar, npairs in [("detector", 69, 145), ("local", 61, 131)]:
        stars = read(name + "_stars.csv")
        check(
            len(set(r["tic"] for r in stars)) == nstar and len(stars) == npairs, name + " products"
        )
        raw = read(name + "_references.csv")
        by = defaultdict(dict)
        for q in raw:
            e = by[(q["channel"], q["sector"], q["cycle"])]
            check(q["control_tic"] not in e, "duplicate comparison")
            e[q["control_tic"]] = float(q["depth"])
        omitted = read(name + "_omitted.csv")
        expected = {(x["tic"], ch) for x in stars for ch in ("PDCSAP_FLUX", "SAP_FLUX")}
        check(
            {(v["omitted_tic"], v["channel"]) for v in omitted} == expected
            and len(omitted) == len(expected),
            "comparison omission coverage",
        )
        epochs = read(name + "_events.csv.gz")
        results = read(name + "_summary.csv")
        for ch in ["PDCSAP_FLUX", "SAP_FLUX"]:
            r = [k for k in epochs if k["channel"] == ch and float(k["phase"]) == 0]
            check(len(r) == 82, "matched exposures")
            for x in r:
                med = statistics.median(by[(ch, x["sector"], x["cycle"])].values())
                equal(med, x["control"])
                equal(float(x["depth"]) - med, x["difference"])
            for sample, z in [("all", r), ("without108", [x for x in r if x["sector"] != "108"])]:
                target = one(results, sample=sample, channel=ch, phase="0.0")
                for key in ("depth", "control", "difference"):
                    val, err, k = mean(z, key, "scale", False)
                    equal(val, target[key])
                    equal(err, target[key + "_se"])
                    check(k == int(float(target[key + "_positive"])), "sign")
                if sample == "all" and ch == "PDCSAP_FLUX":
                    print(
                        f"{nstar} {name} comparison stars in {npairs} products. Difference {val:.2f} +/- {err:.2f} ppm."
                    )
            omissions(omitted, r, by, name, ch)
    check(
        len(read("local_products.csv")) == 131
        and all(v["available"] == "True" for v in read("local_products.csv")),
        "local inventory",
    )


def external():
    check(
        len(read("sky_times.csv")) == 62
        and not any(r["nominal"] == "True" for r in read("sky_times.csv")),
        "SkyMapper coverage",
    )
    b = [
        v
        for v in read("ps1_comparison.csv")
        if v["match"] == "B" and v["nominal"] == "True" and v["cut"] == "full"
    ]
    refs = read("ps1_field_controls.csv")
    check(len(b) == 6, "Pan-STARRS coverage")
    for v in b:
        t = [float(k["ratio"]) for k in refs if k["imageID"] == v["image"]]
        check(len(t) == int(v["comparisons"]), "comparison counts")
        field = statistics.median(t)
        equal(field, v["median_ratio"])
        equal(100 * (1 - field), v["field_loss_pct"])
        equal(100 * (1 - (1 - float(v["raw_loss_pct"]) / 100) / field), v["relative_loss_pct"])
    check(int(one(b, image="83770775")["comparisons"]) == 82, "field baseline")
    stamps = read("ztf_forced.csv")
    alive = [k for k in stamps if k["inside"] == "True" and k["passes"] == "True"]
    check(
        (
            len(stamps),
            sum(k["inside"] == "True" for k in stamps),
            len(alive),
            len(set(k["cycle"] for k in alive)),
        )
        == (228, 11, 6, 4),
        "ZTF",
    )
    stable = one(read("gaia_stable.csv"), tic="32497970", band="g")
    equal(stable["loss_pct"], -0.71486865)
    for r in read("archive_overlap.csv"):
        check(int(r["samples"]) == 49248, "model draws")
        equal(int(r["overlap_draws"]) / 49248, r["inside_fraction"])
        equal(int(r["flat_draws"]) / 49248, r["flat_fraction"])
    cone = read("cone_matches.csv")
    check(len(cone) == 2 and all(v["identifier"] == "876.01" for v in cone), "catalog survey")
    windows = [r for r in read("observing_windows.csv", SRC) if r["best"] == "1"]
    forecasts = read("transit_predictions.csv", SRC)
    times = read("observing_times.csv")
    check(len(times) == len(windows) == 5, "observing nights")
    for w in windows:
        night = one(times, site=w["site"], cycle=w["cycle"])
        pred = one(forecasts, cycle=w["cycle"])
        equal(float(night["bjd_tdb"]) - float(pred["center_bjd_tdb"]), 0, 1e-8)

        def utc(key):
            return datetime.fromisoformat(night[key].replace("Z", "+00:00"))

        mid = utc("mid_utc")
        check(mid - utc("start_utc") == utc("end_utc") - mid == timedelta(minutes=135), "duration")
        check(
            utc("start_utc") == utc("start_local") and utc("end_utc") == utc("end_local"),
            "local time",
        )
        check(
            utc("first_utc") < utc("low_mid_utc") < mid < utc("high_mid_utc") < utc("last_utc"),
            "midpoint bounds",
        )
        for col, original in (
            ("first_utc", "ingress_utc"),
            ("mid_utc", "center_utc"),
            ("last_utc", "egress_utc"),
        ):
            baseline = datetime.fromisoformat(w[original] + "+00:00")
            check(abs((utc(col) - baseline).total_seconds()) <= 1, col)
        for method in ("pixel", "corrected"):
            shift = (utc(method + "_mid_utc") - mid).total_seconds()
            equal(shift, 60 * float(night[method + "_offset_min"]), 1.31)
        check(
            float(night["min_alt_deg"]) >= 30 and float(night["max_sun_deg"]) <= -18, "visibility"
        )
    print("Verified five observing windows, site times and alternative midpoints.")
    print(
        "Verified archived coverage, six Pan-STARRS field corrections, Gaia, ZTF, and the duplicate-catalog summary."
    )


def survey():
    report = json.loads((OUT / "survey_summary.json").read_text())
    paired = read("survey_controls.csv")
    tab = read("positive_replay.csv")
    inv = read("inverted_replay.csv")
    check(
        len(tab) == 779 and len(inv) == 346 and all(r["match"] == "True" for r in tab + inv),
        "replay",
    )
    check(
        len(paired) == 1558 and len({(e["tic"], e["polarity"]) for e in paired}) == 1558,
        "matched stars",
    )
    primary = read("top_peaks.csv", ROOT / "survey")
    old = [r for r in read("paired_inversions.csv", SRC) if r["kind"] == "invert"]
    checks = {(r["tic"], r["polarity"]): r for r in paired}
    check(len(primary) == 785 and len(old) == 346, "original cohort sizes")
    check({r["tic"] for r in primary} == {r["tic"] for r in tab}, "search targets")
    check({r["tic"] for r in old} == {r["tic"] for r in inv}, "inverted subset")
    for r in primary + tab:
        replay = checks[(r["tic"], "1")]
        equal(replay["P"], r["P"], 1e-10)
        equal(replay["bls"], r["bls"], 1e-7)
    for r in old + inv:
        replay = checks[(r["tic"], "-1")]
        equal(replay["P"], r["p"], 1e-10)
        equal(replay["bls"], r["peak"], 1e-7)
    products = read("survey_products.csv", ROOT / "sources")
    cohort = {r["tic"] for r in tab}
    check(len(cohort) == report["tics"] == 779, "unique survey TICs")
    check(
        len({(r["tic"], r["sector"]) for r in products if r["tic"] in cohort})
        == report["product_count"]
        == 4314,
        "cohort products",
    )
    ref = one(paired, tic="32497972", polarity="1")
    check(int(ref["ties"]) == 1, "target has tied score")
    selected = []
    for side, label in [("1", "dips"), ("-1", "brightenings")]:
        a = [r for r in paired if r["polarity"] == side]
        check({r["tic"] for r in a} == {r["tic"] for r in tab}, "TICs")
        check(
            sum(int(r["nperiods"]) for r in a) == report["periods_per_direction"] == 399745531,
            "period counts",
        )
        at = [r for r in a if float(r["bls"]) >= float(ref["bls"]) - 1.0e-8]

        def vet(row):
            def v(k):
                return float(row[k] or "nan")

            return (
                v("signal") >= 7
                and v("js") > 2.6
                and abs(v("oddz")) < 3.5
                and v("ne") >= 3
                and v("resid") < 3.9
                and v("side") > -0.43 * v("depth")
                and abs(v("secondary")) < 4.5
            )

        check(all(vet(r) == (r["gate"] == "True") for r in a), label + " vetting")
        vetted = [r for r in at if vet(r)]
        final = [
            r
            for r in vetted
            if all(
                r[k] and float(r[k]) >= float(ref[k]) - 1.0e-5 for k in ("local_sap", "local_pdc")
            )
        ]
        kept = {v["tic"] for v in final}
        check(
            kept == {v["tic"] for v in a if v["pass_previous"] == "True"},
            label + " final selection",
        )
        selected.append(kept)
        side_report = report["directions"][label]
        check(sum(int(r["ties"]) > 1 for r in a) == side_report["tied_peaks"], label + " ties")
        check(
            sum(float(r["first_tied_period"]) != float(r["P"]) for r in a)
            == side_report["first_tie_difference"],
            label + " first tie",
        )
        check(
            len(kept & {v["tic"] for v in old}) == side_report["overlap_toi_hosts"],
            label + " host overlap",
        )
        counts = [len(at), len(vetted), len(final)]
        check(
            counts
            == [report["directions"][label][k] for k in ("at_threshold", "initial", "both_checks")],
            label,
        )
        print(label.capitalize(), *counts, "after search, shape and local-flux checks.")
    check(len(selected[0] & selected[1]) == 2, "targets passing both signs")
    print("Matched the saved replay to 779 original peaks and 346 earlier inversions.")


def signs():
    rows = read("gap_sensitivity.csv")
    for k in rows:
        b = int(k["blocks"])
        hits = int(k["passing"])
        check(1 << b == int(k["possible"]), "denominator")
        equal(hits / 2**b, k["one_star"], 1.0e-15)
        equal(min(1.0, 779 * hits / 2**b), k["adjusted"], 1.0e-15)
    for g, d in [("original", OUT), ("refined", OUT / "refined")]:
        cut = [k for k in rows if k["grid"] == g]
        check(
            len(cut) == 18
            and sum(
                round(100 * (float(q["max_gap_days"]) - float(q["min_gap_days"]))) + 1 for q in cut
            )
            == 561,
            "cutoffs",
        )
        report = json.loads((d / "sign_summary.json").read_text())
        cross = json.loads((d / "sign_crosscheck.json").read_text())
        check(
            report["tests"][0]["unique_signs"] == cross["configurations_matched"],
            "36-block cross-check",
        )
        check(all(m["n_absdiff_gt_0p001"] == 0 for m in report["grid_checks"]), "grid difference")
        for r in read("gap_direct_check.csv"):
            if r["grid"] == g:
                m = one(cut, blocks=r["n"])
                check(
                    r["tested"] == m["possible"] and r["passing"] == m["passing"],
                    "full enumeration",
                )
        print(
            g,
            *[
                f"{v} blocks, adjusted p = {float(one(cut, blocks=v)['adjusted']):.7g}"
                for v in (36, 20, 16, 8)
            ],
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use Python without optimization.")
    depths()
    spatial()
    controls()
    external()
    survey()
    signs()
    print("PASS. Numerical consistency checks do not validate the source or establish priority.")
