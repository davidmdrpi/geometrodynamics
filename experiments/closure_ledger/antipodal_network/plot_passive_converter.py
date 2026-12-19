"""Plot the archived passive converter tests."""

import json

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from .passive_converter import OUT


def read(name):
    return json.loads((OUT / (name + ".json")).read_text())


def draw():
    ink, blue, green, red = "#142e46", "#295fba", "#007e75", "#ba4823"
    spectrum, sweep = read("spectrum"), read("sweep")
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 7.9))
    fig.subplots_adjust(
        left=0.075, right=0.97, top=0.82, bottom=0.14, wspace=0.23, hspace=0.51
    )
    fig.text(
        0.055,
        0.94,
        "A passive converter removes the growing mode",
        color=ink,
        size=21,
        weight="bold",
    )
    fig.text(
        0.055,
        0.898,
        "The receiver still falls short at the phase transported from the ideal expanding arm.",
        color=ink,
        size=12,
    )
    titles = [
        "Frozen energy at the old reunion speed",
        "Response along the negative eigenvector",
        "Receiver share of current action",
        "Sensitivity to the internal frequency",
    ]
    for ax, title in zip(axes.flat, titles, strict=True):
        ax.spines[["top", "left", "right"]].set_visible(False)
        ax.spines["bottom"].set_color("#aebfc9")
        ax.grid(axis="y", color="#e2e8ee")
        ax.set_axisbelow(True)
        ax.tick_params(colors=ink, length=0, pad=6)
        ax.set_title(title, loc="left", weight="bold", pad=12, color=ink, fontsize=12)
    a, b, c, d = axes.flat
    rows = [spectrum[k]["spectra"][2] for k in ("original", "spring", "static")]
    a.axvline(0, color=ink, lw=1)
    vals = [r["energy_floor"] for r in rows]
    bars = a.barh([2, 1, 0], vals, height=0.59, color=[red, blue, green])
    a.bar_label(bars, fmt="%+.2f", padding=5, color=ink)
    a.set(
        yticks=[2, 1, 0],
        yticklabels=["Old", "Spring", "Static"],
        xlim=(-17, 6),
        xlabel="Lowest eigenvalue of the energy matrix     ·     v = 0.954082",
    )
    w = np.linspace(0.5, 1.24, 240)
    b.axhline(-1, color=red, lw=1.6, ls="--", label="Old")
    for ratio, color, label in [(np.sqrt(2), blue, "√2×"), (4, green, "4×")]:
        b.plot(
            w,
            (ratio**2 - 1) * w**2 / (w**2 - ratio**2),
            color=color,
            lw=2.4,
            label=label,
        )
    b.scatter(1, -1, s=44, color=ink, zorder=5)
    b.set(xlabel="Frequency / design carrier", ylabel="Response / b", ylim=(-4, 0.1))
    b.legend(frameon=False, ncol=3, loc="lower left")
    c.axhline(0.9, color=red, lw=1.5, ls="--")
    for i, color, label in [(1, blue, "√2×"), (4, green, "4×")]:
        t = np.genfromtxt(OUT / f"trace_{i}.csv", names=True, delimiter=",")
        c.plot(t["eta"], t["stored"] / t["action"], color=color, lw=2.2, label=label)
    c.axvspan(sweep[0]["runs"][-1]["reunion"]["eta"], 5.286, color=ink, alpha=0.10)
    c.set(
        xlim=(4.48, 5.29),
        ylim=(0, 1.04),
        xlabel="Conformal time    ·    shading marks dwell",
    )
    c.legend(loc="upper left", frameon=False, ncol=2, bbox_to_anchor=(0, 0.87))
    x = np.arange(4)
    runs = [s["runs"][-1] for s in sweep]
    for offset, values, color, label, floor in [
        (-0.19, [r["minimum"] for r in runs], blue, "Dwell minimum", 0.9),
        (0.19, [r["reunion"]["catch_ratio"] for r in runs], green, "B recoil", 0.95),
    ]:
        bars = d.bar(x + offset, values, width=0.36, color=color, label=label)
        d.bar_label(
            bars,
            labels=[f"{100 * y:.1f}" for y in values],
            color="white",
            padding=-14,
            fontsize=9,
        )
        d.axhline(floor, color=color, ls="--", lw=1.25)
    d.set(
        xticks=x,
        xticklabels=["√2×", "2×", "3×", "4×"],
        ylim=(0, 1.02),
        xlabel="Internal frequency / carrier    ·    dashed lines mark floors",
    )
    d.legend(
        frameon=True,
        edgecolor="none",
        ncol=2,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.46),
        facecolor="white",
        framealpha=0.96,
    )
    for ax in (c, d):
        ax.yaxis.set_major_formatter(PercentFormatter(1))
    fig.savefig(OUT / "passive_converter.png", dpi=155)
    plt.close(fig)


if __name__ == "__main__":
    draw()
