"""Plot stored PDE traces, without recomputing or smoothing the amplitudes."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).parent
DATA = ROOT / "runs/20261226_two_flux_evolution_probe"


def plot():
    runs = json.loads((DATA / "probe.json").read_text())["runs"]
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "opposite",
                         "font.size": 10, "text.color": "#24344b", "axes.labelcolor": "#24344b",
                         "xtick.color": "#475c72", "ytick.color": "#475c72"})
    fig, axes = plt.subplots(1, 2, figsize=(10.8, 4.65), sharey=True)
    fig.subplots_adjust(left=0.085, right=0.97, wspace=0.12, top=0.76, bottom=0.24)
    fig.text(0.055, 0.905, "At resonance, reversing the initial velocities switches growth to decay",
             weight="bold", size=14)
    for i, ax in enumerate(axes):
        amp = (1e-6, 5e-7)[i]
        ax.set_title(["Launch amplitude  10⁻⁶", "Half amplitude  ·  twice the time"][i],
                     loc="left", size=11, color="#24344b", weight="bold", pad=10)
        ax.set_xlim(0, (3800, 7600)[i])
        ax.set_ylim(0.5, 2.12)
        ax.set_xticks(np.arange(4) * (1000 if not i else 2000))
        ax.set_xlabel("Time in equatorial units")
        ax.grid(axis="y", color="#e0e6eb")
        ax.tick_params(length=0, pad=6)
        ax.spines[:].set_visible(False)
        ax.axhline(1, lw=1, color="#9dabba")
        for j, row in enumerate(runs):
            if row.get("extension") or row["max_dt"] != 2 or row["A"] != amp:
                continue
            t, gain = np.loadtxt(DATA/f"run_{j:02d}.csv", delimiter=",", skiprows=1, usecols=(0, 1)).T
            s = row["sign"]
            if row["Q"] == 0.5455:
                ax.plot(t, gain, color="#748596", lw=1.25, label="Detuned controls" if s > 0 else None)
                continue
            label, color = ("Forward", "#b6461d") if s > 0 else ("Reversed", "#087f83")
            ax.plot(t, gain, label=label, color=color, lw=2)
            ax.plot(t, 1/(1-s*t/(2*t[-1])), color="#24344b", ls=(0, (4, 3)), lw=1.25,
                    label="Cubic prediction" if s > 0 else None)
    axes[0].set_ylabel("Slow amplitude / initial amplitude")
    handles, labels = axes[0].get_legend_handles_labels()
    order = [0, 2, 3, 1]
    fig.legend([handles[i] for i in order], [labels[i] for i in order], ncol=4, loc="lower center",
               bbox_to_anchor=(0.5, 0.015), frameon=False)
    path = ROOT.parents[1]/"docs/two_flux_evolution.svg"
    fig.savefig(path, metadata={"Date": None})
    path.write_text("".join(line.rstrip()+"\n" for line in path.read_text().splitlines()))
    return fig


if __name__ == "__main__":
    plot()
