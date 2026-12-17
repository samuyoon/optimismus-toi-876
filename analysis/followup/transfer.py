"""Measure depth transfer through the alternate baseline and event measurements.
Simulate a dimming and a brightening before filtering at matched, off-event phases.
"""

import sys
from pathlib import Path

from pixelchecks import combine, fit
from pixels import OUT, SEC, base, np, pd, rawpix


def run(input_dir):
    manifest = pd.read_csv(OUT.parents[1] / "sources/target_products.csv")
    inputs = {s: rawpix(input_dir, manifest, s, 1.8) for s in SEC}
    period = 2.142776217232898
    epoch = 2221.6023473582213
    orig = pd.read_csv(OUT / "pixel_photometry.csv.gz").query('version=="masked"')
    rows = []
    for phase in np.linspace(0.12, 0.88, 20):
        no, _ = fit(orig, phase)
        comparison = combine(no)
        for depth in (400.0, -400.0):
            blocks = []
            for s, (t, f) in inputs.items():
                delta = (
                    (t - epoch - period * phase + period * 0.5) % period - period * 0.5
                ) * 1440.0
                u = np.abs(delta[:, None] + np.linspace(-0.95, 0.95, 20))
                profile = np.clip((0.5 * 97.94 - u) / (0.105 * 97.94), 0.0, 1.0).mean(axis=1)
                y = f * (1.0 - depth * profile * 1.0e-6)
                x, flux, sigma, _ = base(t, y)
                blocks.append(pd.DataFrame(dict(sector=s, time=x, ppm=flux, sigma=sigma)))
            on, _ = fit(pd.concat(blocks), phase)
            result = combine(on)
            z = no.merge(
                on, on=["cycle", "sector"], suffixes=("_off", "_on"), validate="one_to_one"
            )
            weights = 1.0 / z.error_off**2
            diff = np.average(z.depth_on - z.depth_off, weights=weights)
            out = dict(
                phase=round(phase, 4),
                injected_ppm=depth,
                before=comparison["depth_ppm"],
                after=result["depth_ppm"],
                before_n=len(no),
                after_n=len(on),
                matched=len(z),
                paired_difference_ppm=diff,
                transfer=diff / depth,
                total_difference_ppm=result["depth_ppm"] - comparison["depth_ppm"],
            )
            rows.append(out)
        print(phase, rows[-2]["transfer"], rows[-1]["transfer"], flush=True)
    r = pd.DataFrame(rows)
    r.to_csv(OUT / "injection_recovery.csv", index=False)
    s = r.groupby("injected_ppm").transfer.agg(["size", "min", "median", "max", "std"])
    print(s.to_string())
    print("matched", r.matched.min(), r.matched.max())
    s.to_csv(OUT / "injection_summary.csv")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
