"""Render pulse response and an independent prediction of the weak beat."""

import matplotlib.pyplot as plt
import numpy as np

from .nonlinear_waist import BARRIER, OUT, A, carrier


def plot():
    colors = ["#00736e", "#bb4b14"]
    ink = "#1b3448"
    fig, ax = plt.subplots(2, 2, figsize=(11.8, 6.5), layout="constrained")
    for pane in ax.flat:
        pane.spines[["top", "right"]].set_visible(False)
        pane.set(xlim=(0, 25), xlabel="Proper time / ℓ")
        pane.axvspan(0, 8 * np.pi / carrier(), color="#e9eff4")
        pane.grid(axis="y", color="#e3e9ee")
        pane.set_axisbelow(True)
    ax[0, 0].axhline(0, color=ink, linewidth=0.7)
    for key, color in zip(("N", "D"), colors, strict=True):
        rows = np.loadtxt(OUT / f"{key}_1.csv", delimiter=",")
        t = rows[:, 0]
        ax[0, 0].plot(t, 100 * (rows[:, 1] / A - 1), color=color, label=key, lw=1.4)
        ax[0, 1].plot(t, 100 * rows[:, 4] / BARRIER, color=color, label=key, lw=1.4)
    for pane in ax[0]:
        pane.legend(
            loc="lower left" if pane is ax[0, 0] else "upper left", ncol=2, fontsize=9
        )
    ax[0, 0].set_ylabel("Waist change (%)")
    ax[0, 0].set_title(
        "The waist narrows and rebounds", color=ink, loc="left", weight="bold"
    )
    ax[0, 1].set_ylabel("Surface energy / barrier (%)")
    ax[0, 1].set_title(
        "Energy cycles back into the wave", color=ink, loc="left", weight="bold"
    )
    n = np.loadtxt(OUT / "N_1.csv", delimiter=",")
    zoom = ax[1, 0]
    zoom.set_xlim(16, 25)
    zoom.plot(n[:, 0], n[:, -1], color="#657989", ls="--", label="Fixed neck", lw=1.4)
    zoom.plot(n[:, 0], n[:, 3], color=colors[0], label="Moving neck", lw=1.5)
    zoom.set_title(
        "Late scalar signal at the rim, N", color=ink, loc="left", weight="bold"
    )
    zoom.set_ylabel("Scalar amplitude")
    zoom.set_ylim(-0.073, 0.095)
    zoom.legend(ncol=2, fontsize=9, loc="upper left")
    trace = np.loadtxt(OUT / "beats_N.csv", delimiter=",")
    pane = ax[1, 1]
    pane.plot(t, trace[:, 0], color=ink, label="Mode prediction", lw=1.6)
    pane.scatter(
        t[::5],
        trace[::5, -1],
        s=14,
        edgecolors=colors[1],
        facecolors="white",
        lw=0.9,
        label="Nonlinear evolution",
        zorder=3,
    )
    pane.set_title(
        "Weak pulse excites a growing beat, N", color=ink, loc="left", weight="bold"
    )
    pane.set_ylabel("Fundamental shift / drive²")
    pane.set_ylim(-0.105, 0.135)
    pane.legend(ncol=2, fontsize=9, loc="upper left")
    fig.savefig(OUT / "nonlinear_waist.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    plot()
