"""Plot only the committed primary observations. No dynamics in this module."""

import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from .reciprocal_storage import OUT


def run():
    h = np.genfromtxt(OUT / "history.csv", delimiter=",", names=True)
    run = json.loads((OUT / "returns.json").read_text())["0.802"]["runs"][-1]
    t = h["eta"]
    end = run["reunion"]["eta"]
    navy, green, coral = "#152c49", "#007361", "#aa4725"
    plt.rcParams.update(
        {
            "font.size": 11,
            "text.color": navy,
            "axes.labelcolor": navy,
            "xtick.color": navy,
            "ytick.color": navy,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
        }
    )
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(11, 7.5), sharex=True)
    fig.subplots_adjust(left=0.095, right=0.96, top=0.81, bottom=0.11, hspace=0.45)
    fig.text(
        0.095,
        0.943,
        "A second receiver mode retains the return",
        fontsize=21,
        weight="bold",
    )
    fig.text(
        0.095,
        0.902,
        "Coupled angular model   /   v = 0.802   /   First reunion at η = %.5f   /   Dotted region shows the dwell check"
        % end,
        fontsize=11,
    )
    names = ["source", "hard", "backward", "forward", "bright", "internal"]
    labels = ["B source", "Hard field", "Soft −", "Soft +", "B bright", "B internal"]
    colors = ["#b4c8e0", "#5277a4", "#e29b63", "#b8512b", "#6bc2b2", green]
    top.stackplot(t, *[h[k] for k in names], labels=labels, colors=colors)
    top.set_ylabel("Initial action")
    top.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.01),
        ncol=6,
        frameon=False,
        columnspacing=1.3,
        handlelength=1.2,
        handletextpad=0.45,
        borderaxespad=0,
    )
    bottom.axhspan(0.95, 1.05, color="#c5cfdf", alpha=0.4)
    bottom.axhline(0.9, ls="--", color=green, lw=1.2)
    bottom.plot(t, h["A_ratio"], color=navy, lw=2, label="A impulse / target")
    bottom.plot(t, h["stored"], color=green, lw=4.5, label="B storage")
    bottom.plot(
        t,
        h["catch_ratio"],
        color=coral,
        lw=1.6,
        ls=(0, (4, 3)),
        label="B catch impulse / target",
    )
    bottom.text(4.11, 0.79, "90% storage threshold", fontsize=10, color=green)
    bottom.legend(
        loc="lower left",
        bbox_to_anchor=(0, 1.015),
        ncol=3,
        frameon=False,
        borderaxespad=0,
    )
    bottom.set_xlabel("Conformal time η  ·  detail of the contraction")
    bottom.set_ylabel("Fraction")
    for ax in [top, bottom]:
        ax.set_xlim(4.1, t[-1])
        ax.set_ylim(0, 1.06)
        ax.axvline(end, lw=1.1, color=navy)
        ax.axvspan(
            end, t[-1], facecolor="none", hatch="...", edgecolor=navy, alpha=0.38, lw=0
        )
        ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        ax.grid(axis="y", color=navy, alpha=0.12)
        ax.tick_params(length=0, pad=7)
        ax.spines["bottom"].set_color("#bac3cf")
    fig.text(
        0.095,
        0.019,
        "Bands are deliberately narrow. Overlap of the two lower traces reflects momentum transfer into a narrow soft band.",
        fontsize=10,
    )
    fig.savefig(OUT / "transfer.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
