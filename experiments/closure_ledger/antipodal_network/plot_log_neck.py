"""Plot the first peak and waist energy in the earlier-promotion runs."""

import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from .log_neck import OUT


def main():
    summary = json.loads((OUT / "evolution.json").read_text())
    traces = np.loadtxt(OUT / "peaks.csv", delimiter=",", skiprows=1)
    colors = ["#97631b", "#157d79", "#363598"]
    fig, axes = plt.subplots(2, 2, figsize=(10, 6.8), sharey="row")
    fig.subplots_adjust(
        left=0.095, right=0.97, top=0.795, bottom=0.13, hspace=0.48, wspace=0.1
    )
    fig.text(
        0.036,
        0.946,
        "Energy localization with live angular reconstruction",
        weight="bold",
        size=17,
        color="#15273d",
    )
    fig.text(
        0.036,
        0.897,
        "Excess energy as a share of delivered work   /   Earlier angular refinement   /   Five harmonics per field",
        size=10,
        color="#40546e",
    )
    for col, sector in enumerate(["N", "D"]):
        top, bottom = axes[:, col]
        for n, c in zip([64, 128, 256], colors):
            a = traces[(traces[:, 0] == n) & (traces[:, 1] == col)]
            early = next(
                t["early"]
                for t in summary
                if t["n"] == n
                and t["sector"] == sector
                and t["promotion"] == 0.6
                and t["refine"] == 1
            )
            top.plot(a[:, 2], a[:, 4] / a[:, -1], color=c, label=f"{n} panels", lw=1.7)
            bottom.plot(
                range(4), early["mean_waist"], color=c, marker="o", ms=5, lw=1.8
            )
        top.set_title(
            ["N    Free scalar at waist", "D    Fixed scalar at waist"][col],
            loc="left",
            size=12,
            weight="bold",
            color="#15273d",
            pad=9,
        )
        top.set_xlim(4, 5.3)
        top.set_xlabel("Time")
        bottom.set_xticks(range(4), ["h/8", "h/16", "h/32", "h/64"])
        bottom.set_xlim(-0.25, 3.25)
        bottom.set_xlabel("Interval length from waist")
        for ax in (top, bottom):
            ax.spines[:].set_visible(False)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#dce2e9")
            ax.tick_params(length=0, pad=6, labelsize=9, colors="#40546e")
            ax.set_ylim(-0.005, 0.25 if ax is top else 0.12)
            ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    axes[0, 0].set_ylabel("Largest single node")
    axes[1, 0].set_ylabel("Waist interval, time mean")
    fig.legend(
        *axes[0, 0].get_legend_handles_labels(),
        loc="lower center",
        ncol=3,
        frameon=False,
    )
    fig.savefig(OUT / "localization.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
