"""Compare the measured transverse slope with the reduced prediction."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT = Path(__file__).parent
DATA = ROOT/"runs/20261226_vortex_focus_probe"


def plot():
    data = json.loads((DATA/"probe.json").read_text())
    ink, gray = "#122f43", "#556a7b"
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "focus",
                         "font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": gray, "ytick.color": gray})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.6, 4.9))
    fig.subplots_adjust(left=.085, right=.97, wspace=.27, bottom=.24, top=.84)
    for panel, title in [(ax, "Transverse reversal"), (bx, "Sphere keeps contracting")]:
        panel.set_title(title, loc="left", weight="bold", pad=14)
        panel.spines[:].set_visible(False)
        panel.grid(axis="y", color="#dee6ec")
        panel.set_axisbelow(True)
        panel.set(xlim=(4, 22.5), xticks=[4, 7, 10, 13, 16, 19, 22],
                  xlabel="Radius halvings since R = b")
    ax.set(ylabel="Transverse / sphere log rate", ylim=(-.63, 1.68))
    ax.axhline(0, color=gray, lw=1)
    ax.text(4.3, .06, "contracting", color=gray)
    ax.text(4.3, -.18, "expanding", color=gray)
    bx.set(ylabel="Inward rate  |dR/dτ|", ylim=(1e5, 1e20), yscale="log")
    handles = []
    for variant, n, color, label in [("fine_extra", 96, "#006d73", "Phase 0"),
                                      ("fine", 128, "#bf5228", "Phase π/2")]:
        row = next(r for r in data["runs"] if r["variant"] == variant and r["n"] == n)
        x = np.genfromtxt(DATA/row["file"], delimiter=",", names=True)
        halvings = -np.log2(x["radius"])
        ax.plot(halvings, x["a"], color=color, lw=2)
        bx.plot(halvings, -x["speed"], color=color, lw=2)
        ax.plot(-np.log2(row["events"][-1]["reversal"]), 0, "o", ms=5, color=color)
        marks = row["reduced"]["crossings"]
        ax.plot([-np.log2(m["radius"]) for m in marks], [m["a"] for m in marks],
                "o", color=color, ms=4.5, markerfacecolor="white")
        handles.append(Line2D([], [], color=color, lw=2, label=label))
    handles.append(Line2D([], [], marker="o", color=ink, ls="", markerfacecolor="white",
                          label="Electric model prediction"))
    fig.legend(handles=handles, loc="lower center", ncol=3, frameon=False)
    out = ROOT.parents[1]/"docs/vortex_focus.svg"
    fig.savefig(out, metadata={"Date": None})
    out.write_text("\n".join(line.rstrip() for line in out.read_text().splitlines())+"\n")
    plt.close(fig)


if __name__ == "__main__":
    plot()
