"""Plot the nominated comparison in area and synchronized proper time."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .run import Placement, evolve


def draw():
    fig, axes = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    a, b = axes
    z = np.linspace(0, 1, 1501)
    for near, color, label in [(True, "#00726d", "Near"), (False, "#b44721", "Late")]:
        launch = Placement(1.7, near)
        a.plot(z, launch.profile(z)**2/2, lw=2.4, color=color, label=label)
        _, trace = evolve(launch, 768, end=.51)
        b.plot(trace["tau"], trace["theta"], lw=2.4, color=color)
    a.axvspan(0, .04, color="#34485d", alpha=.13)
    a.set(xlim=(0, 1), ylim=(-.08, 1.9), xlabel="Area coordinate from equator to pole",
          ylabel="Initial scalar kinetic density")
    a.legend(loc="upper center", frameon=False, ncol=2)
    a.set_title("Identical central band")
    b.axvspan(0, .02840228, color="#34485d", alpha=.13)
    b.axhline(0, color="#364050", lw=1)
    b.scatter([.121716], [0], color="#b44721", zorder=4)
    b.text(.135, .009, "First zero", color="#973d1e")
    b.set(xlim=(0, .35), ylim=(-.06, .235), xlabel="Equatorial proper time in 3D Einstein frame",
          ylabel="Six-dimensional null expansion")
    b.set_title("Same start, different pressure history")
    for ax in axes:
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=.25)
    with plt.rc_context({"svg.fonttype": "none", "svg.hashsalt": "release"}):
        fig.savefig(Path(__file__).with_name("release.svg"), metadata={"Date": None})
    return fig


if __name__ == "__main__":
    draw()
