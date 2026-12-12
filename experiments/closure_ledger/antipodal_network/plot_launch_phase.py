"""Current-action fractions from the launch-phase archives."""

import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from .launch_phase import OUT


def read(name):
    return json.loads((OUT / (name + ".json")).read_text())


def run():
    navy, teal, blue, orange = "#172f49", "#007360", "#4768a7", "#b14b20"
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
            "axes.edgecolor": "#b3c2d1",
        }
    )
    fig, (a, b) = plt.subplots(
        2, 1, figsize=(10, 8.4), gridspec_kw={"height_ratios": [0.76, 1]}
    )
    fig.subplots_adjust(left=0.185, right=0.955, top=0.787, bottom=0.10, hspace=0.64)
    fig.text(
        0.045,
        0.94,
        "The expanding wave leaves the hard mode underfilled",
        fontsize=19,
        weight="bold",
    )
    fig.text(
        0.045,
        0.898,
        "Encounter speed 0.802   /   All shares use total action at the time of measurement",
        size=12,
    )
    a.set_title(
        "Distribution of action at turnaround", loc="left", pad=13, weight="bold"
    )
    a.set_xlim(0, 1)
    a.set_xticks([])
    a.spines["bottom"].set_visible(False)
    a.set_yticks(range(4), ["Real, 0", "Mixed, 0", "Real, π/2", "Mixed, π/2"])
    a.invert_yaxis()
    for i, row in enumerate(read("expansion")):
        v = row["runs"][-1]
        parts = np.array([v["hard"], v["soft"], v["field"]])
        left = 0
        for share, color, key in zip(
            parts / parts.sum(),
            [teal, blue, navy],
            ["Hard", "Soft", "Field"],
            strict=True,
        ):
            a.barh(i, share, left=left, color=color, height=0.84)
            a.text(
                left + share / 2,
                i,
                f"{key} {share:.1%}",
                ha="center",
                va="center",
                color="white",
                fontsize=10,
            )
            left += share
    a.tick_params(length=0, pad=7)
    a.set_xlabel(
        "Contact model and birth phase at left   /   Required hard share 100%",
        labelpad=6,
    )
    data = read("impulse")
    x = np.arange(8) * np.pi / 8
    b.set_title(
        "Minimum receiver share through the dwell interval",
        loc="left",
        pad=14,
        weight="bold",
    )
    b.set_ylim(0.20, 1.02)
    b.set_xlim(-0.06, 2.82)
    b.set_yticks(np.arange(0.2, 1.01, 0.2))
    b.yaxis.set_major_formatter(PercentFormatter(1, 0))
    b.set_xticks(x, ["0", "π/8", "π/4", "3π/8", "π/2", "5π/8", "3π/4", "7π/8"])
    b.tick_params(length=0, pad=7)
    b.set_axisbelow(True)
    b.grid(axis="y", color="#e6ebf1")
    b.axhline(0.9, color="#7e8a99", ls="--")
    b.text(2.79, 0.915, "90% threshold", ha="right", color="#56687c")
    phi = data[0]["transport"]["source_phase"]
    b.axvline(phi, color=navy, ls=":", lw=1.2)
    b.text(phi + 0.045, 0.55, "Transported phase\n1.915 rad", weight="bold")
    for row, name, color, label in [
        (data[1], "rescore", blue, "Mixed"),
        (data[0], "real_scan", orange, "Real"),
    ]:
        y = [q["minimum"] for q in read(name)]
        b.plot(x, y, "o-", color=color, lw=2)
        b.scatter(
            [phi],
            [row["runs"][-1]["minimum"]],
            marker="D",
            s=85,
            color=color,
            edgecolor="white",
            zorder=3,
        )
        b.text(
            0.04,
            y[0] - 0.08 if name == "rescore" else y[0] + 0.095,
            label,
            color=color,
            weight="bold",
        )
    b.set_xlabel("B’s launch phase at turnaround", labelpad=10)
    fig.savefig(OUT / "launch_phase.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
