"""Plot the archived balanced pair and the backward field's spatial support."""

import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from .handle_receiver import OUT


def plot():
    data = np.genfromtxt(OUT / "balanced.csv", delimiter=",", names=True)
    case = json.loads((OUT / "balanced.json").read_text())["speeds"]["0.802"]
    end = case["runs"][-1]["reunion"]["eta"]
    ref = json.loads((OUT / "balanced_reference.json").read_text())
    t = data["eta"]
    ink, teal, blue, orange = "#142E47", "#007668", "#4C69B0", "#BD4A15"
    plt.rcParams.update(
        {
            "font.size": 11,
            "text.color": ink,
            "axes.labelcolor": ink,
            "xtick.color": ink,
            "ytick.color": ink,
            "axes.spines.top": False,
            "axes.spines.left": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#b8c4d2",
        }
    )
    fig, (top, bot) = plt.subplots(2, 1, figsize=(10, 7.7), sharex=True)
    fig.subplots_adjust(left=0.09, right=0.968, top=0.803, bottom=0.10, hspace=0.35)
    fig.text(0.09, 0.935, "Two resonances share the return", size=21, weight="bold")
    fig.text(
        0.09,
        0.885,
        "Action relative to the initial source  /  Encounter speed 0.802  /  Fixed spatial ports",
        size=12,
    )
    for ax in (top, bot):
        ax.set_xlim(4.35, t[-1])
        ax.set_ylim(0, 1.045)
        ax.set_yticks(np.arange(0, 1.01, 0.25))
        ax.yaxis.set_major_formatter(PercentFormatter(1, 0))
        ax.tick_params(length=0, pad=7)
        ax.set_axisbelow(True)
        ax.grid(axis="y", color="#e4eaf0")
        ax.axvspan(end, t[-1], color="#e8ecf2")
        ax.axvline(end, color=ink, ls=":", lw=1.5)
    top.stackplot(t, data["lower"], data["upper"], colors=[teal, blue], alpha=0.94)
    top.plot(t, data["stored"], color=ink, lw=2)
    top.plot(t, data["source"], color=orange, lw=2.5)
    top.text(4.36, 0.80, "Source", weight="bold", color=orange)
    top.text(end - 0.009, 1.065, "First reunion", ha="right", weight="bold")
    for name, y, val in zip(
        ("Lower", "Upper"), (0.21, 0.66), ref["normal_action"], strict=True
    ):
        top.text(
            end - 0.02,
            y,
            f"{name}  {val:.2%}",
            color="white",
            weight="bold",
            ha="right",
        )
    top.set_title("Receiver action", loc="left", weight="bold", pad=12)
    bot.set_title("Backward field action", loc="left", weight="bold", pad=12)
    bot.plot(t, data["backward"], color=ink, lw=2.5, label="Entire backward band")
    bot.plot(t, data["near_B"], color=blue, lw=2.3, ls="--", label="Within ±0.08 of B")
    bot.fill_between(t, 0, data["outside"], color=orange, alpha=0.18)
    bot.plot(t, data["outside"], color=orange, lw=2.4, label="Outside both ports")
    i = np.argmax(data["outside"])
    bot.annotate(
        f"{data['outside'][i]:.2%} maximum",
        xy=(t[i], data["outside"][i]),
        xytext=(4.72, 0.235),
        arrowprops={"arrowstyle": "->", "color": orange},
        color=orange,
        weight="bold",
    )
    bot.legend(loc="upper right", frameon=False, bbox_to_anchor=(0.94, 1))
    bot.set_xlabel("Conformal time η", labelpad=12)
    fig.savefig(OUT / "balanced.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    plot()
