"""Plot the exploratory full exchange and the two near-threshold controls."""

from pathlib import Path
import json

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).parent
DATA = ROOT/"runs/20261226_vortex_packet_probe"


def plot():
    data = json.loads((DATA/"probe.json").read_text())
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "detector",
                         "font.size": 10, "text.color": "#26394d", "axes.labelcolor": "#26394d",
                         "xtick.color": "#405365", "ytick.color": "#405365"})
    fig, (left, right) = plt.subplots(1, 2, figsize=(11, 4.6))
    fig.subplots_adjust(left=.078, right=.975, wspace=.26, top=.81, bottom=.31)
    for axis, title in zip((left, right), ("Circle motion by packet size", "Detector response at J/b³ = 0.01")):
        axis.set_title(title, loc="left", weight="bold", pad=12)
        axis.set(xlim=(0, 1), xlabel="Fraction of static transfer time")
        axis.spines[:].set_visible(False)
        axis.grid(axis="y", color="#dce3ea")
    left.set(ylabel="Absolute log-circle change", yscale="log", ylim=(.0002, .2))
    left.axhline(.00512, color="#9e4933", lw=1.4, ls=":", label="#434 reference")
    right.set(ylabel="Detector action / initial action", ylim=(0, 1.1))
    styles = {0.01: ("#344975", "0.01"), 1.8e-5: ("#088578", "0.000018"),
              2e-5: ("#bd6729", "0.000020")}
    for r in data["extensions"]:
        if r["n"] not in (60, 108):
            continue
        series = np.loadtxt(DATA/r["file"], delimiter=",", skiprows=1)
        t = series[:, 0]/data["static"]["time"]
        if not r["quadrature"] and r["sign"] == 1:
            color, label = styles[r["size"]]
            left.plot(t[1:], abs(series[1:, 1]), color=color, label=label, lw=1.8)
        if r["size"] == .01:
            name, color = ("π/2", "#874887") if r["quadrature"] else ("0", "#006c77")
            direction, style = ("positive", "-") if r["sign"] == 1 else ("negative", "--")
            right.plot(t, series[:, 4], style, lw=1.6, color=color, label=f"{name}, {direction}")
    left.legend(title="J/b³  ·  phase 0, positive velocity", loc="upper center",
                bbox_to_anchor=(.5, -.28), ncol=2, frameon=False)
    right.legend(title="Phase and circle velocity", loc="upper center",
                 bbox_to_anchor=(.5, -.28), ncol=2, frameon=False)
    target = ROOT.parents[1]/"docs/vortex_packet.svg"
    fig.savefig(target, metadata={"Date": None})
    target.write_text("\n".join(line.rstrip() for line in target.read_text().splitlines())+"\n")
    plt.close(fig)


if __name__ == "__main__":
    plot()
