"""Plot measured values only. No generated sky imagery. Needs a downloaded public ZTF stamp for the finder."""

import hashlib
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS
from matplotlib.colors import AsinhNorm
from matplotlib.patches import Circle

R = Path(__file__).resolve().parents[2]
data = R / "checks/followup"
figs = data / "figures"
figs.mkdir(exist_ok=True)
ink = "#14191d"
mid = "#505b62"
pale = "#dce2e5"
accent = "#255171"
matplotlib.rcParams.update(
    {
        "font.family": "DejaVu Sans",
        "font.size": 8.4,
        "axes.labelcolor": ink,
        "axes.edgecolor": ink,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.linewidth": 0.6,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "axes.labelpad": 3,
        "text.color": ink,
        "xtick.color": ink,
        "ytick.color": ink,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "mathtext.fontset": "dejavusans",
        "savefig.facecolor": "white",
    }
)


def save(fig, stem):
    fig.savefig(figs / (stem + ".png"), dpi=300)
    print(stem, flush=True)
    plt.close(fig)


def depth():
    pts = pd.read_csv(data / "pixel_fold.csv")
    sec = pd.read_csv(data / "pixel_sectors.csv")
    d = (
        pd.read_csv(data / "pixel_depths.csv")
        .query('radius==1.8 & selection=="all" & offset==0')
        .iloc[0]
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.64, 2.38), gridspec_kw={"width_ratios": [1.48, 1]})
    fig.subplots_adjust(left=0.117, right=0.985, bottom=0.20, top=0.873, wspace=0.39)
    a.axvspan(-49, 49, color="#eef2f5")
    a.axhline(0, color=mid, lw=0.65, ls="--")
    a.errorbar(
        pts.minute,
        pts.flux_ppm,
        pts.scatter_error_ppm,
        fmt="o",
        markersize=2.55,
        elinewidth=0.8,
        ecolor=mid,
        color=ink,
        capsize=0,
    )
    a.set(
        xlabel="Minutes from predicted center",
        ylabel="Relative flux (ppm)",
        xlim=(-189, 189),
        ylim=(-800, 610),
        xticks=np.arange(-180, 190, 60),
        yticks=np.arange(-800, 610, 200),
    )
    a.set_title("a    Folded brightness", loc="left", fontsize=9.2)
    b.set_title("b    Depth by sector", loc="left", fontsize=9.2)
    k = np.arange(len(sec))
    b.axhline(0, color=mid, lw=0.65, ls="--")
    b.axhspan(d.depth_ppm - d.scaled_ppm, d.depth_ppm + d.scaled_ppm, color="#e7eef3")
    b.axhline(d.depth_ppm, color=accent, lw=0.9)
    b.errorbar(
        k,
        sec.depth_ppm,
        sec.scaled_ppm,
        fmt="o",
        markersize=3.55,
        elinewidth=0.8,
        capsize=2,
        ecolor=mid,
        color=ink,
    )
    b.set(
        xticks=k,
        xticklabels=sec.sector,
        xlabel="TESS sector",
        ylim=(-90, 1050),
        ylabel="Depth (ppm)",
        xlim=(-0.6, 7.6),
    )
    save(fig, "tess_reduction")


def spectrum():
    d = np.load(data / "pixel_spectrum.npz")
    x = d["period"]
    y = d["statistic"]
    # Preserve maxima in log-period intervals for legibility.
    ix = np.array_split(np.arange(len(x)), 1780)
    pts = np.array([i[np.argmax(y[i])] for i in ix])
    fig, a = plt.subplots(figsize=(6.64, 1.97))
    fig.subplots_adjust(left=0.081, right=0.968, bottom=0.244, top=0.947)
    a.semilogx(x[pts], y[pts], lw=0.43, color="#505a61")
    a.set(
        ylabel="Search score",
        xlabel="Trial period (days, log scale)",
        xlim=(0.42, 30),
        ylim=(3.0, 8.98),
        yticks=[3, 4, 5, 6, 7, 8],
    )
    a.set_xticks([0.5, 1, 2, 3, 5, 10, 20, 30], ["0.5", "1", "2", "3", "5", "10", "20", "30"])
    a.xaxis.set_minor_locator(plt.NullLocator())
    sel = pd.read_csv(data / "pixel_peaks.csv").query('search=="full" & rank<=2')
    for i, r in enumerate(sel.itertuples()):
        a.scatter([r.period_days], [r.statistic], s=13, color=ink, zorder=4)
        a.annotate(
            f"{r.period_days:.6f} d",
            xy=(r.period_days, r.statistic),
            xytext=([3.15, 8.14] if i == 0 else [0.465, 8.02]),
            ha="left",
            va="center",
            fontsize=8.6,
            arrowprops={"arrowstyle": "-", "lw": 0.7, "color": ink},
        )
    save(fig, "tess_search")


def field(repo, root):
    fnum = 20201028375116
    row = pd.read_csv(data / "stamp_manifest.csv").query("filefracday==@fnum").iloc[0]
    f = root / "stamps" / f"{fnum}.fits"
    assert hashlib.sha256(f.read_bytes()).hexdigest() == row.sha256
    image, h = fits.getdata(f, header=True)
    wcs = WCS(h)
    t = Time(h["OBSJD"] + h["EXPTIME"] / 172800.0, format="jd", scale="utc")
    assert t.isot[:10] == "2020-10-28"
    src = (
        pd.read_csv(repo / "gaia/dr4/dr4cone.csv")
        .set_index("source_id")
        .loc[[2963392606627366912, 2963392610925224832, 2963392606627502720]]
    )
    ra = src.ra + src.pmra * (t.jyear - 2017.5) / (3.6e6 * np.cos(np.deg2rad(src.dec)))
    de = src.dec + src.pmdec * (t.jyear - 2017.5) / 3.6e6
    coords = SkyCoord(ra.values, de.values, unit="deg")
    pixels = wcs.all_world2pix(np.c_[ra, de], 0)
    # Both axes have negative derivatives in this stamp. Use native pixel samples
    # and local linear WCS scales for the image. Crosshairs are at measured WCS positions.
    x0, y0 = pixels[0]
    M = wcs.pixel_scale_matrix * 3600
    assert M[0, 0] < 0 and M[1, 1] < 0 and max(abs(M[0, 1]), abs(M[1, 0])) < 0.01
    dx, dy = -M[0, 0], -M[1, 1]
    print(
        "ZTF",
        t.isot,
        "separation",
        coords[0].separation(coords[1]).arcsec,
        "pixel scale",
        dx,
        dy,
        flush=True,
    )
    pos = pd.read_csv(R / "followup/field_positions.csv").query("jyear == 2027.02").iloc[:3]
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.64, 3.01))
    fig.subplots_adjust(left=0.081, right=0.985, bottom=0.156, top=0.888, wspace=0.22)
    a.imshow(
        image,
        cmap="gray_r",
        origin="upper",
        extent=(
            (x0 + 0.5) * dx,
            -(image.shape[1] - 0.5 - x0) * dx,
            -(image.shape[0] - 0.5 - y0) * dy,
            (y0 + 0.5) * dy,
        ),
        interpolation="nearest",
        norm=AsinhNorm(linear_width=13, vmin=811, vmax=1750),
    )
    a.set_title("a    ZTF  r band  ·  28 Oct 2020", fontsize=9.2, loc="left", pad=6)
    b.set_title("b    Gaia positions  ·  Jan 2027", fontsize=9.2, loc="left", pad=6)
    for ax in [a, b]:
        ax.set(
            xlim=(33, -27),
            ylim=(-29, 31),
            xlabel="East offset (arcsec)",
            xticks=[30, 20, 10, 0, -10, -20],
            yticks=[-20, -10, 0, 10, 20, 30],
        )
        ax.set_aspect("equal")
        ax.spines["top"].set_visible(True)
        ax.spines["right"].set_visible(True)
    a.set_ylabel("North offset (arcsec)")
    for j, (x, y) in enumerate(pixels[:2]):
        px, py = (x0 - x) * dx, (y0 - y) * dy
        r = [6.3, 3.7][j]
        a.add_patch(Circle((px, py), r, fill=False, lw=1.0, color=accent))
        lx, ly = [(-15, 13), (20, -19)][j]
        a.annotate(
            ["A", "B"][j],
            (px, py),
            xytext=(lx, ly),
            color=ink,
            fontweight="bold",
            ha="center",
            va="center",
            bbox={"boxstyle": "round,pad=.1", "fc": "white", "ec": "none", "alpha": 0.84},
            arrowprops={"arrowstyle": "-", "color": ink, "lw": 0.8, "shrinkB": r * 2.72},
        )
    b.grid(lw=0.42, color=pale)
    b.set_axisbelow(True)
    for i, v in enumerate(pos.itertuples()):
        x, y = v.east_as, v.north_as
        b.plot(x, y, marker=["o", "o", "o"][i], color=ink, ms=[5.8, 3.4, 2.7][i])
        tx, ty = [(-9.0, 11.0), (16.8, -16.8), (18.0, 17.8)][i]
        b.annotate(
            f"{'ABC'[i]}   {v.TIC}\nG = {v.G:.2f}",
            xy=(x, y),
            xytext=(tx, ty),
            ha="center",
            va="center",
            fontsize=7.65,
            bbox={"boxstyle": "square,pad=.15", "fc": "white", "ec": "none", "alpha": 0.95},
            arrowprops={"arrowstyle": "-", "color": mid, "lw": 0.65, "shrinkB": 3},
        )
    b.plot(pos.east_as.iloc[:2], pos.north_as.iloc[:2], color=accent, lw=0.85, ls=":", zorder=0)
    b.text(4, -6.9, "13.74″", ha="center", va="center", fontsize=8.0, color=accent)
    save(fig, "field")


def timing():
    d = pd.read_csv(data / "observing_times.csv").query("cycle==1023").iloc[0]
    t0 = pd.Timestamp(d.mid_utc).floor("D")

    def hour(st):
        return (pd.Timestamp(st) - t0).total_seconds() / 3600.0

    h1, h2 = hour(d.first_utc), hour(d.last_utc)
    fig, a = plt.subplots(figsize=(6.64, 1.40))
    fig.subplots_adjust(left=0.225, right=0.974, bottom=0.375, top=0.92)
    a.axvspan(hour(d.start_utc), hour(d.end_utc), color="#edf1f3", lw=0)
    for j, s in enumerate([d.mid_utc, d.pixel_mid_utc, d.corrected_mid_utc]):
        x = hour(s)
        shift = x - hour(d.mid_utc)
        a.plot(
            [h1 + shift, h2 + shift], [2 - j, 2 - j], lw=5.2, color=accent, solid_capstyle="butt"
        )
        a.scatter([x], [2 - j], s=10, c="white", zorder=3)
        a.text(
            h2 + shift + 0.09,
            2 - j,
            pd.Timestamp(s).round("min").strftime("%H:%M"),
            va="center",
            fontsize=8.2,
        )
    a.set_yticks([2, 1, 0], ["Adopted fit", "Pixel search", "Corrected flux"])
    a.set(ylim=(-0.5, 2.5), xlim=(1.4, 6.18), xlabel="8 January 2027 at Cerro Tololo (UTC)")
    a.tick_params(axis="y", length=0)
    a.set_xticks(
        np.arange(1.5, 6.1, 0.5), [f"{i // 2:02d}:{(i % 2) * 30:02d}" for i in range(3, 13)]
    )
    a.grid(axis="x", lw=0.4, color="#bcc5cb")
    a.set_axisbelow(True)
    a.spines["left"].set_visible(False)
    save(fig, "timing")


if __name__ == "__main__":
    depth()
    spectrum()
    timing()
    if len(sys.argv) > 2:
        field(Path(sys.argv[1]), Path(sys.argv[2]))
