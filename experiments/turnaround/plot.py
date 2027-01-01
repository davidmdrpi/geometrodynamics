"""Recreate the transport and receiver figure from the archive."""
from io import StringIO
import json

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .score import HERE, CUTS, score


def render(data):
    score(data)
    ink, faint = "#142e43", "#d4dfe5"
    colors = ("#00657a", "#be4916")
    fig = plt.figure(figsize=(10, 7.6))
    fig.text(.095, .94, "What gets out when the tip turns?", color=ink, size=19, weight="bold")
    axes = [fig.add_axes(box) for box in ((.095, .56, .36, .255),
                                          (.585, .56, .36, .255), (.095, .12, .85, .29))]
    labels = ("Packet energy  (% of turn energy)", "All matter  (× 10⁻³)", "Emission time − turn time")
    titles = ("Two packet fields", "All matter, including the packet", "First arrivals at one-millionth orbit area")
    for j, ax in enumerate(axes):
        ax.set_title(titles[j], loc="left", color=ink, size=12, pad=12, weight="bold")
        ax.set_ylabel(labels[j], color=ink, size=10)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors=ink, pad=6)
        ax.grid(axis="y", color=faint)
        ax.axhline(0, color=ink, linewidth=.9)
        ax.set_axisbelow(True)
        ax.set_xlabel("Distance from the tip", color=ink, labelpad=6)
        if j < 2:
            ax.set_xticks(CUTS)
    for phase, name in enumerate(("Phase 0", "Phase π/2")):
        i = 1+phase*2
        net = [100*r["net"] for r in data["transport"][i]["measures"][1]["windows"][1]]
        total = 1000*np.array(data["currents"][i]["measures"][1]["windows"][1]["canonical"]).sum(0)
        for ax, values in zip(axes[:2], (net, total)):
            ax.bar(np.array(CUTS)+(.5-phase)*-.016, values, width=.014, color=colors[phase], label=name)
        rows = data["map"][1+3*phase]["rows"][-10:]
        axes[2].plot([r["x"] for r in rows], [r["lag"] for r in rows],
                     color=colors[phase], marker=("o", "x")[phase], ls=("-", "--")[phase],
                     markerfacecolor="white", linewidth=1.4, markersize=6, markeredgewidth=1.5)
    ax = axes[2]
    ax.axvspan(.5, .55, facecolor="#f2d9a4", alpha=.65)
    ax.text(.57, .28, "After reversal", color=ink)
    ax.text(.12, -.52, "Before reversal", color=ink)
    ax.set_xticks([.05, .20, .40, .55, .75, 1., 1.748466],
                  labels=["0.05", "0.20", "0.40", "0.55", "0.75", "1.00", "Equator"])
    ax.set_xlim(0, 1.82)
    ax.set_ylim(-1.3, .62)
    axes[0].set_ylim(-.83, .05)
    axes[1].set_ylim(-.25, 4.25)
    fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, loc="upper right",
               bbox_to_anchor=(.965, .987), ncol=2)
    return fig


if __name__ == "__main__":
    with mpl.rc_context({"svg.hashsalt": "turn", "svg.fonttype": "none"}):
        buf = StringIO()
        render(json.loads((HERE/"results.json").read_text())).savefig(
            buf, format="svg", metadata={"Date": None})
        (HERE/"turn.svg").write_text("\n".join(x.rstrip() for x in buf.getvalue().splitlines())+"\n")
