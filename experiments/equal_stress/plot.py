"""Render the independent trajectories from the two archives."""
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).parent


def plot():
    result = json.loads((HERE/"results.json").read_text())
    extra = json.loads((HERE/"access.json").read_text())
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.65), layout="constrained", sharey=True)
    for ax, title, tracks in zip(axes,
            ("Both cross   ·   q = 0.97456", "Only plus crosses   ·   q = 0.99906"),
            (result["paths"], [z["path"] for z in extra["checks"]])):
        ax.set_title(title, loc="left", weight="bold", pad=12)
        ax.axhline(0, color="#7c8d9a", lw=1)
        for y in (-.30, .30):
            ax.axhline(y, color="#acbeca", lw=1, ls=":")
        for track, color, phase, style in zip(tracks, ("#0967aa", "#bb431e"),
                                               ("Plus", "Minus"), ("-", "--")):
            t, x = np.array(track).T
            ax.plot(t, x, color=color, label=phase, lw=2.5, ls=style)
            ax.scatter(t[-1], x[-1], color=color, s=30, zorder=4)
            ax.text(t[-1]-.28, x[-1]+(.045 if x[-1] < 0 else -.045),
                    f"{phase}  {t[-1]:.3f}", color=color, ha="right", va="center")
        ax.set(xlim=(0, 4.75), ylim=(-.335, .335), xlabel="Conformal time t",
               yticks=[-.30, -.15, 0, .15, .30])
    axes[0].set_ylabel("Signed meridian x")
    return fig


if __name__ == "__main__":
    with mpl.rc_context({"svg.hashsalt": "paired", "font.size": 10, "text.color": "#162f40",
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#a1b4c0", "axes.labelcolor": "#162f40"}):
        path = HERE/"exits.svg"
        plot().savefig(path, metadata={"Date": None})
        path.write_text("".join(s.rstrip()+"\n" for s in path.read_text().splitlines()))
