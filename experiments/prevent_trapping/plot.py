"""Recompute the second matched pair. Stop the equatorial launch at the registered event."""
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .run import Launch, evolve


def draw():
    fig, (left, right) = plt.subplots(1, 2, figsize=(10, 3.7), layout="constrained")
    for ax in (left, right):
        ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="y", alpha=.24)
    z = np.linspace(0, 1, 257)
    for d, color, label in ((.95, "#b44721", "Equatorial peak"), (-.95, "#00726d", "Polar peaks")):
        launch = Launch(.8, d)
        data = evolve(launch, 512)
        left.plot(z, launch.velocity(z)**2/2, lw=2.5, c=color, label=label)
        right.plot(data["time"], data["equator"], lw=2.5, c=color)
    left.set(xlabel="Fraction of hemisphere area from equator", ylabel="Initial scalar kinetic density",
             xlim=(0, 1), ylim=(0, 1.65))
    left.set_title("Same distribution, different location", loc="left")
    left.legend(loc="upper center", frameon=False)
    right.set(xlabel="Conformal time", ylabel="Each equatorial null expansion",
              xlim=(0, 1.65), ylim=(-.11, 1.03))
    right.set_title("First trapping versus continued expansion", loc="left")
    right.axhline(0, color=".3", lw=.8)
    right.axvline(np.pi/2, color=".35", ls=":", lw=1)
    right.text(1.535, .12, "Polar light arrival", rotation=90, ha="right", color=".3")
    right.annotate("Zero at 0.1831", (.1831, 0), (.37, .10), color="#983718",
                   arrowprops=dict(arrowstyle="->", color="#983718"))
    with plt.rc_context({"svg.fonttype": "none", "svg.hashsalt": "polar"}):
        fig.savefig(Path(__file__).with_name("placement.svg"), metadata={"Date": None})
    return fig


if __name__ == "__main__":
    draw()
