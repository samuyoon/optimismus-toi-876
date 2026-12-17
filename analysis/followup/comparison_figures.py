"""Scientific figures for the detector and resolved-neighbor checks."""

from figures import R, ink, mid, np, pd, plt, save

TR = R / "checks/followup"


def panstarrs():
    q = pd.read_csv(TR / "ps1_comparison.csv")
    obj = q[(q["match"] == "B") & (q.cut == "full") & q.nominal].sort_values("utc")
    refs = pd.read_csv(TR / "ps1_field_controls.csv")
    fig, ax = plt.subplots(1, 2, figsize=(6.64, 2.33), gridspec_kw=dict(width_ratios=[1.55, 1]))
    fig.subplots_adjust(left=0.094, right=0.979, bottom=0.238, top=0.837, wspace=0.33)
    for i, v in enumerate(obj.itertuples()):
        g = refs[refs.imageID == v.image].sort_values("ratio")
        assert len(g) == v.comparisons
        offset = np.random.default_rng(int(v.image)).uniform(-0.18, 0.18, len(g))
        ax[0].scatter(i + offset, g.ratio, s=6, alpha=0.47, color="#84939e", linewidths=0, zorder=1)
        ax[0].plot([i - 0.265, i + 0.265], [v.median_ratio] * 2, color=ink, lw=1.15, zorder=3)
    ax[0].axhline(1, color=mid, lw=0.5, ls=":", zorder=0)
    ax[0].axvline(3.5, color="#bac1c5", lw=0.6)
    ax[0].set_title("a    Flux relative to other nights", loc="left", fontsize=9.1)
    ax[0].set(
        xticks=range(6),
        xticklabels=["g", "g", "r", "r", "r", "r"],
        xlabel="",
        xlim=(-0.5, 5.5),
        ylabel="Relative flux",
        ylim=(0.03, 2.03),
        yticks=[0, 0.5, 1, 1.5, 2],
    )
    ax[0].errorbar(
        np.arange(6) + 0.02,
        1 - obj.raw_loss_pct.values / 100,
        yerr=obj.formal_pct_of_baseline * obj.median_ratio / 100,
        fmt="o",
        color="#8b3d26",
        ms=4.0,
        mec="white",
        mew=0.6,
        lw=1,
        capsize=2,
        zorder=4,
    )
    ax[0].text(
        0.045,
        0.048,
        "●   Neighbor",
        color="#8b3d26",
        ha="left",
        va="bottom",
        fontsize=8,
        transform=ax[0].transAxes,
    )
    ax[1].axhline(0, color=mid, lw=0.7, ls="--")
    ax[1].axvline(3.5, color="#bac1c5", lw=0.6)
    ax[1].errorbar(
        range(6),
        obj.relative_loss_pct,
        yerr=obj.formal_pct_of_baseline,
        fmt="o",
        color=ink,
        markersize=3.3,
        elinewidth=0.9,
        capsize=2,
    )
    ax[1].set(
        xticks=range(6),
        xticklabels=["g", "g", "r", "r", "r", "r"],
        xlabel="",
        ylabel="Loss (%)",
        ylim=(-27, 40),
        yticks=[-20, 0, 20, 40],
        xlim=(-0.5, 5.5),
    )
    ax[1].set_title("b    After field correction", loc="left", fontsize=9.1)
    for a in ax:
        for x, year in [(1.5, "2011"), (4.5, "2014")]:
            a.text(
                x,
                -0.195,
                year,
                ha="center",
                va="top",
                fontsize=8.2,
                transform=a.get_xaxis_transform(),
            )
    save(fig, "ps1_field")


def detector():
    q = pd.read_csv(TR / "local_summary.csv")
    q = q[
        (q.channel == "PDCSAP_FLUX") & ~q["sample"].isin(["all", "without108"]) & (q.phase == 0)
    ].copy()
    q["sector"] = q["sample"].astype(int)
    q = q.sort_values("sector")
    k = np.arange(len(q))
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.64, 2.44), gridspec_kw={"width_ratios": [1.40, 1]})
    fig.subplots_adjust(left=0.10, right=0.975, bottom=0.195, top=0.83, wspace=0.33)
    a.set_title("a    At the predicted times", loc="left", fontsize=9.2)
    a.axhline(0, color=mid, lw=0.65, ls="--")
    for var, j, style, col, label in [
        ("depth", -0.12, "o", ink, "TOI-876"),
        ("control", 0.12, "s", "#964928", "Local controls"),
    ]:
        a.errorbar(
            k + j,
            q[var].values,
            yerr=q[var + "_se"].values,
            fmt=style,
            markersize=3.4,
            elinewidth=0.85,
            capsize=1.85,
            color=col,
            label=label,
        )
    a.set(
        xticks=k,
        xticklabels=q.sector,
        xlabel="TESS sector",
        ylabel="Depth (ppm)",
        xlim=(-0.63, 7.63),
        ylim=(-410, 1100),
        yticks=[-250, 0, 250, 500, 750, 1000],
    )
    a.legend(
        frameon=False,
        loc="upper left",
        fontsize=7.8,
        handlelength=1.6,
        borderpad=0.1,
        handletextpad=0.3,
    )
    p = pd.read_csv(TR / "local_summary.csv")
    p = p[(p.channel == "PDCSAP_FLUX") & (p["sample"] == "all")]
    b.axhline(0, color=mid, lw=0.65, ls="--")
    for sig, z in p.groupby(p.phase == 0):
        b.errorbar(
            z.phase,
            z.difference,
            yerr=z.difference_se,
            fmt="o",
            markersize=4 if sig else 2.5,
            elinewidth=0.8,
            color=ink if sig else "#637789",
            capsize=2 if sig else 0,
        )
    b.set(
        xlabel="Fraction of one period",
        ylabel="Residual depth (ppm)",
        xticks=[0, 0.25, 0.5, 0.75, 1],
        xlim=(-0.065, 1.005),
        ylim=(-275, 500),
        yticks=[-200, 0, 200, 400],
    )
    b.set_title("b    After subtraction", loc="left", fontsize=9.2)
    save(fig, "tess_local")


if __name__ == "__main__":
    panstarrs()
    detector()
