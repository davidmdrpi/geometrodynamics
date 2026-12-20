"""Compare the phase projections on the expanding history."""

import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from .reverse_preparation import OUT


def read(name):
    return json.loads((OUT / (name + ".json")).read_text())


def draw():
    ink = "#132f46"
    colors = ["#08796e", "#335bb5", "#c96925", "#863d74", "#a5afbe"]
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.4))
    fig.subplots_adjust(
        left=0.076, right=0.967, top=0.805, bottom=0.10, hspace=0.52, wspace=0.34
    )
    fig.text(
        0.05,
        0.938,
        "Two birth phases change how much reaches the hard mode",
        size=19,
        weight="bold",
        color=ink,
    )
    fig.text(
        0.05,
        0.889,
        "Action shares use the evolving total. Both preparations start with the same mass and no exterior field.",
        size=11,
        color=ink,
    )
    keys = ["hard_bank", "bank", "soft_plus", "hard_field", "auxiliary"]
    for a in ax.flat:
        a.spines[["top", "left", "right"]].set_visible(False)
        a.spines["bottom"].set_color("#b6c0ce")
        a.grid(axis="y", color="#e5ebf2")
        a.set_axisbelow(True)
        a.tick_params(length=0, pad=6, labelcolor=ink)
    for a, case, label in zip(
        ax[0],
        ["primary_control", "primary_pair"],
        ["Equal real phases", "Separate phases from the reversed state"],
        strict=True,
    ):
        t = np.genfromtxt(OUT / (case + ".csv"), delimiter=",", names=True)
        x = t["time"]
        values = np.array([t[k] / t["total"] for k in keys])
        values[2] += t["soft_minus"] / t["total"]
        a.stackplot(
            x,
            values,
            colors=colors,
            labels=[
                "Hard mode",
                "Soft pair and overtones",
                "Soft field",
                "Hard field",
                "Converter mass",
            ],
        )
        a.set(xlim=(x[0], x[-1]), ylim=(0, 1), xlabel="Conformal time on expansion")
        a.set_xticks([np.pi / 3, 1.5, 2, 2.5, np.pi], ["π/3", "1.5", "2", "2.5", "π"])
        a.yaxis.set_major_formatter(PercentFormatter(1))
        a.set_title(label, loc="left", fontsize=12, weight="bold", color=ink, pad=10)
        a.text(
            0.97,
            values[0, -1] / 2,
            f"{values[0, -1]:.1%}",
            ha="right",
            va="center",
            transform=a.transAxes,
            color="white",
            weight="bold",
        )
    fig.legend(
        *ax[0, 0].get_legend_handles_labels(),
        loc="upper center",
        bbox_to_anchor=(0.5, 0.885),
        ncol=5,
        frameon=False,
    )
    a, b = ax[1]
    s = read("survey")
    a.scatter(
        [x["phase"] / np.pi for x in s],
        [x["omitted"] for x in s],
        s=36,
        color=colors[3],
    )
    a.set(
        ylim=(0, 0.315),
        xlabel="Target phase / π",
        ylabel="Action outside the two lines",
    )
    a.set_title(
        "What a clean turnaround requires at birth",
        loc="left",
        fontsize=12,
        weight="bold",
        color=ink,
        pad=10,
    )
    a.annotate(
        "Smallest sample at 3π/8",
        (0.375, 0.0956),
        xytext=(0.45, 0.035),
        ha="center",
        color=ink,
        arrowprops={"arrowstyle": "->", "color": ink},
    )
    b.set_title(
        "Hard-mode share at turnaround",
        loc="left",
        fontsize=12,
        weight="bold",
        color=ink,
        pad=10,
    )
    values = [
        read(k)["runs"][-1]["share"]
        for k in (
            "primary_control",
            "primary_common",
            "primary_pair",
            "comparison_pair",
        )
    ]
    r = read("fixed_tight")["forward"]
    values.append(r["hard"] / sum(r[k] for k in ("hard", "soft", "field", "auxiliary")))
    pos = np.arange(5)
    bars = b.barh(
        pos,
        values,
        color=[colors[1], colors[1], colors[0], colors[0], colors[3]],
        height=0.62,
    )
    b.bar_label(bars, labels=[f"{x:.1%}" for x in values], padding=4, color=ink)
    b.set_yticks(
        pos, ["Equal real", "Common¹", "Separate¹", "Separate²", "Phase fixed"]
    )
    b.invert_yaxis()
    b.set_xlim(0, 1.03)
    b.xaxis.set_major_formatter(PercentFormatter(1))
    b.grid(False)
    b.set_xlabel("¹ Target 1.9152 rad      ² Target 3π/8")
    fig.savefig(OUT / "reverse_preparation.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    draw()
