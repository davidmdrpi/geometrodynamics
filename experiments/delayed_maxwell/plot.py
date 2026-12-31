"""Plot the verified archive. Lines connect samples without smoothing."""
from io import StringIO
import json

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .score import HERE, port_score


def render():
    data = json.loads((HERE/"ports.json").read_text())
    score = port_score(data)
    time = np.array(data["starts"])
    panel = score["deadline"]
    phase = 100*np.asarray(panel["phase"])
    model = panel["models"][1]["with_clock"]
    prediction = phase[1::2]-100*np.asarray(model["residual"])
    fig, axes = plt.subplots(2, 1, sharex=True, figsize=(9, 6))
    fig.subplots_adjust(left=.13, bottom=.115, top=.895, right=.97, hspace=.37)
    blue, red, ink = "#006c83", "#b84516", "#173049"
    for ax, title in zip(axes, ("Change in far detector energy by t = 8",
                               "Prediction at the 12 starts omitted from the fit")):
        ax.set_title(title, loc="left", weight="bold", color=ink, pad=10)
        ax.set(xlim=(-.04, 2.44), ylim=(-.31, .32), yticks=[-.2, -.1, 0, .1, .2])
        ax.tick_params(length=0, pad=6, colors=ink)
        ax.grid(axis="y", color="#deeaed", lw=.8)
        ax.axhline(0, color="#8393a4", lw=1)
        ax.spines[:].set_visible(False)
        ax.set_ylabel("Percentage points", color=ink, labelpad=9)
    axes[0].plot(time, phase, "o-", color=blue, label="Reverse driver phase", ms=4)
    axes[0].plot(time, 100*np.asarray(panel["energy"]), "s--", color=red,
                 label="Raise driver energy 1%", ms=3)
    axes[1].plot(time[1::2], phase[1::2], "o-", color=blue, label="Phase response")
    axes[1].plot(time[1::2], prediction, "s--", ms=4, color=red,
                 label="Offset + energy + timing")
    for ax in axes:
        ax.legend(loc="lower right", fontsize=9, frameon=False)
    axes[1].set_xticks(time[::2])
    axes[1].set_xlabel("Pulse start time", color=ink, labelpad=7)
    return fig


if __name__ == "__main__":
    with mpl.rc_context({"svg.hashsalt": "arrival", "svg.fonttype": "none"}):
        svg = StringIO()
        render().savefig(svg, format="svg", metadata={"Date": None})
        (HERE/"arrival.svg").write_text("\n".join(s.rstrip() for s in svg.getvalue().splitlines())+"\n")
