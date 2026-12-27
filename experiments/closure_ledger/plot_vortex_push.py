"""Plot the fine-grid gains directly from the archived samples."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).parent
DATA = ROOT/"runs/20261226_vortex_push_probe"


def plot():
    rows = json.loads((DATA/"probe.json").read_text())["runs"]
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "vortex",
                         "font.size": 10, "text.color": "#26394d", "axes.labelcolor": "#26394d",
                         "xtick.color": "#405365", "ytick.color": "#405365"})
    fig, axes = plt.subplots(1, 2, figsize=(10.5, 4.3), sharey=True)
    fig.subplots_adjust(left=.08, right=.967, wspace=.10, top=.81, bottom=.24)
    for ax, d, title in zip(axes, [.0016, .00512],
                            ["2:1 resonance  ·  0.160% push", "Detuned  ·  0.513% push"]):
        ax.set_title(title, loc="left", weight="bold", pad=12)
        ax.set(xlim=(0, 8), ylim=(.5, 2.08), xlabel="Slow periods")
        ax.set_yticks([.5, 1, 1.5, 2])
        ax.spines[:].set_visible(False)
        ax.grid(axis="y", color="#dce3ea")
        ax.axhline(2, ls=":", color="#9e4933")
        for row in rows:
            if row["n"] != 56 or not np.isclose(row["d"], d):
                continue
            t, slow, fast, _, _ = np.loadtxt(DATA/row["file"], skiprows=1, delimiter=",").T
            forward = row["sign"] == 1
            for curve, style, label in [(slow, "-", "Slow"), (fast, "--", "Fast")]:
                ax.plot(t, curve, style, lw=1.6, color="#006c77" if forward else "#8a4889",
                        label=label+(" forward" if forward else " reversed"))
    axes[0].set_ylabel("Amplitude / launch amplitude")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=4, frameon=False)
    target = ROOT.parents[1]/"docs/vortex_push.svg"
    fig.savefig(target, metadata={"Date": None})
    target.write_text("\n".join(line.rstrip() for line in target.read_text().splitlines())+"\n")
    plt.close(fig)


if __name__ == "__main__":
    plot()
