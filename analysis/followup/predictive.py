"""Refit after dropping whole sectors, including all global peak failures. No holdout claim."""

from pixelchecks import combine
from pixels import OUT, SEC, np, pd, scan

P = 2.142776217232898
T = 2221.6023473582213


def probe(z, p, epoch, width_h):
    H = width_h / 48.0
    rows = []
    for s, part in z.groupby("sector"):
        t = part.time.values
        y = part.ppm.values
        e = part.sigma.values
        cycle = np.rint((t - epoch) / p).astype(int)
        extent = min(4.0 / 24.0, 0.45 * p)
        for k in np.unique(cycle):
            x = t - (epoch + k * p)
            take = abs(x) < extent
            a = x[take]
            if (abs(a) < H).sum() < max(2, np.floor(6.0 * width_h * 0.6)):
                continue
            out = max(65 / 1440.0, 1.14 * H)
            if (a < -out).sum() < 6 or (a > out).sum() < 6:
                continue
            use = take & ((abs(x) < H) | (abs(x) > out))
            m = np.c_[np.ones(use.sum()), x[use] / extent, -(abs(x[use]) < H).astype(float)]
            g = m / e[use, None]
            coef = np.linalg.lstsq(g, y[use] / e[use], rcond=None)[0]
            error = np.sqrt(np.linalg.inv(g.T @ g)[-1, -1])
            rows.append(dict(sector=s, cycle=k, center=epoch + k * p, depth=coef[-1], error=error))
    if len(rows) < 2:
        return dict(windows=len(rows)), rows
    return combine(pd.DataFrame(rows)), rows


def main():
    d = pd.read_csv(OUT / "pixel_photometry.csv.gz").query('version=="masked"')
    y0, y1 = d.time.min(), d.time.max()
    picks = [[i] for i in SEC] + [[5, 6], [32, 33], [98, 107, 108, 109]]
    out = []
    calls = []
    for which in picks:
        label = " ".join(map(str, which))
        held = d[d.sector.isin(which)]
        train = d[~d.sector.isin(which)]
        if which == [108]:
            peaks = pd.read_csv(OUT / "pixel_peaks.csv").query('search=="omit108"')
            alt = pd.read_csv(OUT / "pixel_near.csv").query('search=="omit108"').iloc[0]
        else:
            peaks, alt = scan((train, "omit " + label, 1))
        win = peaks.iloc[0]
        p, epoch = win.period_days, win.epoch_btjd
        z = T + np.arange(np.floor((y0 - T) / P), np.ceil((y1 - T) / P) + 1) * P
        z = z[(z >= held.time.min()) & (z <= held.time.max())]
        rate = abs(p / P - 1) * (y1 - y0) * 1440.0
        separation = abs((z - epoch + 0.5 * p) % p - 0.5 * p) * 1440.0
        success = (rate < 49) and (max(separation) < 49)
        stats, individual = probe(held, p, epoch, win.width_h)
        out.append(
            dict(
                omitted=label,
                train_sectors=train.sector.nunique(),
                first_period=p,
                first_epoch_btjd=epoch,
                width_hr=win.width_h,
                score=win.statistic,
                numperiods=win.numperiods,
                full_drift_minutes=rate,
                max_omitted_time_diff_minutes=max(separation),
                match=bool(success),
                near_period=alt["period_days"],
                bins_ahead_of_best_near=int(alt["higher_bins"]),
                **stats,
            )
        )
        calls.extend([dict(omitted=label, **a) for a in individual])
        print("Held", label, out[-1], flush=True)
    pd.DataFrame(out).to_csv(OUT / "pixel_predictions.csv", index=False)
    pd.DataFrame(calls).to_csv(OUT / "pixel_predicted_events.csv", index=False)


if __name__ == "__main__":
    main()
