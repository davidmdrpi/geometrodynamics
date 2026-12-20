"""Plot the analytic speeds and the two sampled canonical failure branches."""

import json

import matplotlib.pyplot as plt
import numpy as np

from .stress_limit import OUT


def main():
    ink, blue, orange, red = "#17334b", "#007880", "#ba5808", "#ae3040"
    plt.rcParams.update(
        {
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#9cacba",
            "axes.labelcolor": ink,
            "text.color": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "font.size": 11,
        }
    )
    fig = plt.figure(figsize=(10, 6.6), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=(1.05, 1), hspace=0.12, wspace=0.06)
    ax = fig.add_subplot(grid[0, :])
    fig.suptitle(
        "The original neck loses a restoring force at either sign of X",
        fontsize=16,
        weight="bold",
    )
    ax.set_title("Slowest normal wave in the gradient frame", loc="left", fontsize=12)
    ax.set(
        xlim=(-3, 3),
        ylim=(-0.28, 1.09),
        ylabel="Squared speed",
        xlabel="Scalar gradient invariant X",
    )
    x = np.linspace(-3, 3, 1201)
    c = (2 - abs(x)) / (2 + abs(x))
    ax.axhline(0, color=ink, lw=0.9)
    ax.fill_between(x, c, 0, where=c < 0, color=red, alpha=0.16)
    ax.plot(x, c, color=ink, lw=2.5, label="Original law")
    z = x[x > -1]
    ax.plot(
        z,
        np.where(z < 0, 1 + z, 1 / (1 + np.maximum(z, 0))),
        color=blue,
        lw=2.3,
        ls="--",
        label="Shared cone",
    )
    ax.plot([-2, 2], [0, 0], "o", color=red)
    ax.text(-2.92, 0.5, "Timelike gradient", color=blue)
    ax.text(2.92, 0.5, "Spacelike gradient", ha="right", color=orange)
    ax.legend(frameon=False, loc="upper left", ncol=2, fontsize=10)
    rows = json.loads((OUT / "stress.json").read_text())["registered"]
    for i, (key, title) in enumerate(
        [("N", "Free scalar at waist"), ("D", "Fixed scalar at waist")]
    ):
        ax = fig.add_subplot(grid[1, i])
        row = next(
            r
            for r in rows
            if r["n"] == 128
            and r["modes"] == 5
            and r["sector"] == key
            and r["law"] == "canonical"
            and r["level"] == 1
        )
        hit = row["rejected"]
        trace = np.loadtxt(OUT / f"{key}_canonical_1.csv", delimiter=",")
        t = trace[:, 0]
        ax.axvspan(0, 8 * np.pi / 13.322797, color=ink, alpha=0.05)
        ax.plot(t, trace[:, 4], color=blue, lw=2, label="Min so far")
        ax.plot(t, trace[:, 5], color=orange, lw=2, label="Max so far")
        for y in (-2, 2):
            ax.axhline(y, color=red, lw=1, ls=":")
        ax.plot(
            hit["time"],
            hit["X"],
            marker="x",
            mew=2.4,
            ms=9,
            color=red,
            label="Rejected",
        )
        ax.set(xlim=(0, 8.2), ylim=(-2.35, 2.35), xlabel="Time", ylabel="Sampled X")
        ax.set_title(f"{key}    {title}", loc="left", weight="bold", fontsize=12)
        ax.legend(
            loc="center right",
            ncol=3,
            frameon=False,
            handlelength=1.1,
            handletextpad=0.35,
            columnspacing=0.9,
            fontsize=8.5,
        )
    fig.savefig(OUT / "stress.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
