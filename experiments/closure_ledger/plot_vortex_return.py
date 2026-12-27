"""Plot the measured energy return and the tip radius up to the trustworthy cutoff."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).parent
DATA = ROOT/"runs/20261226_vortex_return_probe"


def plot():
    data = json.loads((DATA/"probe.json").read_text())
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "return",
                         "font.size": 10, "text.color": "#26394d", "axes.labelcolor": "#26394d",
                         "xtick.color": "#405365", "ytick.color": "#405365"})
    fig, axes = plt.subplots(2, 2, figsize=(10.6, 6.35), sharex=True, sharey="row")
    fig.subplots_adjust(left=.095, right=.97, wspace=.09, hspace=.17, top=.88, bottom=.19)
    for col, sign in enumerate((1, -1)):
        upper, lower = axes[:, col]
        upper.set_title(["Circle initially expands", "Circle initially contracts"][col],
                        weight="bold", loc="left", pad=11)
        for ax in (upper, lower):
            ax.spines[:].set_visible(False)
            ax.set(xlim=(0, 2.25), xticks=[0, .5, 1, 1.5, 2, 2.25])
            ax.axvspan(1.75, 2.25, color="#ecf0f5")
            ax.axvline(1, color="#9eabb8", lw=1, ls=":")
            ax.axvline(2, color="#9eabb8", lw=1, ls=":")
            ax.grid(axis="y", color="#e0e6eb")
        upper.set(ylim=(-.035, 1.035), yticks=[0, .25, .5, .75, 1])
        lower.set(ylim=(.86, 2.08), yticks=[1, 1.25, 1.5, 1.75, 2],
                  xlabel="Time / static transfer time")
        for phase, color, style, label in [(0, "#006b72", "-", "Phase 0"),
                                           (1, "#ac4c3e", "--", "Phase π/2")]:
            row = max((r for r in data["runs"] if r["phase"] == phase and r["sign"] == sign
                       and r["size"] == .01), key=lambda r: r["n"])
            x = np.loadtxt(DATA/row["file"], delimiter=",", skiprows=1)
            t, energy, tip = x[:, 0], x[:, 12], np.exp(x[:, 4])
            if row["stopped"]:
                refine = next(r for r in data["exploratory_tip"] if r["n"] == row["n"])
                y = np.loadtxt(DATA/refine["file"], delimiter=",", skiprows=1)
                j = refine["start"]
                t, energy, tip = (np.r_[a[:j], y[:, k]] for a, k in [(t, 0), (energy, 6), (tip, 1)])
            for ax, values in ((upper, energy), (lower, tip)):
                ax.plot(t, values, style, color=color, lw=1.7, label=label)
                if sign < 0:
                    ax.plot(t[-1], values[-1], "o", ms=4, color=color)
    axes[0, 0].set_ylabel("Wave sector / packet energy")
    axes[1, 0].set_ylabel("Tip radius / initial radius")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    handles.append(plt.Rectangle((0, 0), 1, 1, color="#ecf0f5"))
    fig.legend(handles, labels+["Registered return window"], loc="lower center",
               ncol=3, frameon=False, bbox_to_anchor=(.5, .025))
    out = ROOT.parents[1]/"docs/vortex_return.svg"
    fig.savefig(out, metadata={"Date": None})
    out.write_text("\n".join(line.rstrip() for line in out.read_text().splitlines())+"\n")
    plt.close(fig)


if __name__ == "__main__":
    plot()
