"""Plot the committed cutoff series and phase controls, without re-solving."""

import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from .rim_force import OUT


def run():
    cutoff = json.loads((OUT / "primary.json").read_text())
    phases = json.loads((OUT / "phases.json").read_text())
    ink, teal, orange, blue = "#152e48", "#007264", "#b44919", "#455da0"
    plt.rcParams.update(
        {
            "font.size": 11,
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.edgecolor": "#bcc5cd",
        }
    )
    fig, (a, b) = plt.subplots(2, 1, figsize=(10, 8.6))
    fig.subplots_adjust(left=0.1, right=0.949, top=0.815, hspace=0.63, bottom=0.105)
    fig.text(
        0.1,
        0.94,
        "A rim force makes the launch phase matter",
        fontsize=20,
        weight="bold",
    )
    fig.text(
        0.1,
        0.894,
        "Scalar displacement coupling    /    Speed 0.802    /    Fixed force coefficient",
        fontsize=12,
    )
    for ax in (a, b):
        ax.tick_params(length=0, pad=8)
        ax.grid(axis="y", color="#e1e7eb")
        ax.set_axisbelow(True)
        ax.yaxis.set_major_formatter(PercentFormatter(1.0, 0))
    a.set_title("Exchange only", loc="left", fontsize=14, weight="bold", pad=16)
    rows = cutoff[:7] + [cutoff[-1]]
    x = np.arange(len(rows))
    for y, color, label in [
        ([q["reunion"]["stored"] for q in rows], teal, "Stored at reunion"),
        ([q["dwell"] for q in rows], blue, "Dwell minimum"),
    ]:
        a.plot(x, y, "o-", color=color, lw=2)
        a.text(
            7.22,
            y[-1],
            f"{label}   {y[-1]:.2%}",
            color=color,
            weight="bold",
            va="center",
        )
    a.set(
        xticks=x,
        xticklabels=[q["count"] for q in rows],
        xlabel="Radial modes per sector",
        xlim=(-0.15, 10.8),
        ylim=(0.898, 0.951),
    )
    a.axhline(0.90, color="#8b9aaa", ls="--")
    b.set_title("Real force at the rim", loc="left", fontsize=14, weight="bold", pad=32)
    b.axhspan(0.95, 1.05, color="#e6f5f0", zorder=-2)
    for name, label, color, mark in [
        ("action", "Total action", blue, "D"),
        ("stored", "Stored action", teal, "o"),
        ("catch_ratio", "B recoil / target", orange, "s"),
    ]:
        b.plot(
            x,
            [q["reunion"][name] for q in phases],
            marker=mark,
            color=color,
            label=label,
            lw=2,
        )
    b.legend(loc="lower left", bbox_to_anchor=(-0.014, 0.992), frameon=False, ncol=3)
    b.text(7.35, 1, "B tolerance\n95–105%", va="center", weight="bold", color=teal)
    b.set(
        xticks=x,
        xticklabels=["0", "π/8", "π/4", "3π/8", "π/2", "5π/8", "3π/4", "7π/8"],
        xlim=(-0.16, 8.6),
        ylim=(0.76, 1.24),
        yticks=[0.8, 0.9, 1.0, 1.1, 1.2],
        xlabel="Source phase at turnaround",
    )
    fig.savefig(OUT / "rim_force.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run()
