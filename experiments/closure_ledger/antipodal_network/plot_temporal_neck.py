"""Plot time and switch sensitivity from the archived running maxima."""

import numpy as np
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

from .temporal_neck import OUT


def main():
    data = np.loadtxt(OUT / "history.csv", delimiter=",", skiprows=1)
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.2), sharey=True, sharex="row")
    fig.subplots_adjust(
        left=0.095, right=0.965, bottom=0.15, top=0.78, wspace=0.1, hspace=0.41
    )
    color = "#253957"
    fig.text(
        0.04,
        0.94,
        "When do the radial impulse histories separate?",
        weight="bold",
        size=18,
        color=color,
    )
    fig.text(
        0.04,
        0.889,
        "Maximum difference so far as a share of the reference peak over each full panel. Dotted line marks 1%.",
        size=10.5,
        color=color,
    )
    curves = [
        (3, "#9b6021", "Coarse to medium", "-"),
        (5, "#2d4397", "Medium to fine", "-"),
        (7, "#008172", "Tighter switch timing", "-"),
        (9, "#bf4874", "Immediate to localized", "--"),
    ]
    for row, n in enumerate([128, 64]):
        for col, sector in enumerate(["N    Free scalar", "D    Fixed scalar"]):
            ax = axes[row, col]
            a = data[(data[:, 0] == n) & (data[:, 1] == col)]
            for j, c, label, style in curves:
                ax.plot(
                    a[:, 2],
                    np.where(a[:, j] > 0, 100 * a[:, j], np.nan),
                    color=c,
                    lw=2,
                    linestyle=style,
                )
            ax.set_yscale("log")
            ax.set_xlim(0, a[-1, 2])
            ax.set_ylim(1e-5, 100)
            ax.set_yticks([1e-4, 1e-2, 1, 100])
            ax.yaxis.set_major_formatter(FuncFormatter(lambda x, _: f"{x:g}%"))
            ax.set_title(
                f"{sector}    /    {n} panels",
                loc="left",
                fontsize=11.5,
                weight="bold",
                pad=9,
                color=color,
            )
            ax.set_xlabel("Time", color=color)
            ax.set_axisbelow(True)
            ax.grid(axis="y", color="#d9e1ea")
            ax.axhline(1, ls=":", lw=1.3, color=color)
            ax.spines[:].set_visible(False)
            ax.tick_params(
                axis="both", which="both", colors=color, length=0, pad=5, labelsize=9
            )
    handles = [
        Line2D([], [], color=c, label=label, ls=style, lw=2)
        for j, c, label, style in curves
    ]
    fig.legend(
        handles=handles,
        loc="lower center",
        bbox_to_anchor=(0.5, 0.022),
        ncol=4,
        frameon=False,
        fontsize=10,
    )
    fig.savefig(OUT / "temporal.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    main()
