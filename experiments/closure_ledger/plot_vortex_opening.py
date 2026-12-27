"""Fine-grid replays clipped to the last common verified event."""

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).parent
DATA = ROOT/"runs/20261226_vortex_opening_probe"


def plot():
    data = json.loads((DATA/"probe.json").read_text())
    verified = min((p["verified"] for p in data["pairs"] if p["replay"]), key=len)
    if "back14" not in verified:
        raise ValueError("turnover unresolved")
    ink, muted = "#17344b", "#50697c"
    plt.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "opening",
                         "font.size": 10, "text.color": ink, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": muted})
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.4, 4.7))
    fig.subplots_adjust(left=.075, right=.97, wspace=.28, bottom=.24, top=.84)
    for panel, title in [(ax, "Neck radius in local time"), (bx, "Curvature at the same radius")]:
        panel.set_title(title, loc="left", pad=15, weight="bold")
        panel.spines[:].set_visible(False)
        panel.grid(axis="y", color="#e3e9ee")
        panel.set_axisbelow(True)
    for phase, color, style, label in [(0, "#006d73", "-", "Phase 0"),
                                       (1, "#e57432", "--", "Phase π/2")]:
        r = max((r for r in data["runs"] if r["phase"] == phase and r["replay"]),
                key=lambda r: r["n"])
        x = np.loadtxt(DATA/r["file"], delimiter=",", skiprows=1)
        events = {e["name"]: e for e in r["events"]}
        first, last = events[2], events[verified[-1]]
        y = np.vstack([first["cross"][:6], x[first["index"]:last["index"], [0, 1, 2, 3, 4, 13]],
                       last["cross"][:6]])
        ax.plot(y[:, 1]-y[0, 1], y[:, 2], style, color=color, lw=2, label=label)
        bx.semilogy(y[:, 2], y[:, 5], style, color=color, lw=2)
        for panel, i, j in [(ax, 1, 2), (bx, 2, 5)]:
            panel.scatter(y[-1, i]-(y[0, 1] if i == 1 else 0), y[-1, j], s=20,
                          color=color, zorder=4)
    ax.set(xlim=(-.08, 5.2), ylim=(0, 16), xlabel="Proper time since doubling / b",
           ylabel="Tip radius / b", yticks=np.arange(0, 17, 4))
    bx.set(xlim=(1.5, 15.6), xlabel="Tip radius / b", ylabel="Kretschmann scalar × b⁴",
           xticks=[2, 4, 6, 8, 10, 12, 14])
    bx.text(5, 200, "Opening  →", color=muted)
    bx.text(6.7, 8e13, "←  Contraction", color=muted)
    ax.annotate("Peak near 14.7 b", (4.84, 14.7), (1.35, 14.2),
                arrowprops=dict(arrowstyle="->", color=muted), color=muted)
    fig.legend(*ax.get_legend_handles_labels(), loc="lower center", ncol=2, frameon=False)
    out = ROOT.parents[1]/"docs/vortex_opening.svg"
    fig.savefig(out, metadata={"Date": None})
    out.write_text("\n".join(line.rstrip() for line in out.read_text().splitlines())+"\n")
    plt.close(fig)


if __name__ == "__main__":
    plot()
