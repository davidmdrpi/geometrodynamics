"""Separate local compression from the mean radius and circular control."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LinearSegmentedColormap

from .quadrupole import OUT, waist


def plot():
    ink, blue, red = "#20354a", "#00726d", "#b74315"
    cmap = LinearSegmentedColormap.from_list("offset", [red, "#fff9f0", blue])
    fig, ax = plt.subplots(
        2,
        2,
        figsize=(11.5, 6.1),
        height_ratios=[1.3, 1],
        sharex=True,
        sharey="row",
        layout="constrained",
    )
    angles = np.linspace(0, 180, 181)
    for col, key in enumerate("ND"):
        rows = np.loadtxt(OUT / f"{key}_5.csv", delimiter=",")
        t = rows[:, 0]
        pane = ax[0, col]
        pane.axhline(0, color="#bcc4cd", linewidth=1)
        pane.axvspan(0, 8 * np.pi / waist.carrier(), color="#eff2f5")
        for index, color, label, style in [
            (4, red, "Narrowest", "-"),
            (5, blue, "Angular mean", "-"),
            (-1, ink, "Circular control", "--"),
        ]:
            pane.plot(
                t,
                100 * (rows[:, index] / waist.A - 1),
                style,
                color=color,
                lw=1.4,
                label=label,
            )
        pane.set_title(key + " sector", loc="left", color=ink, fontweight="bold")
        pane.set(xlim=(0, 25), ylim=(-5, 2.8))
        pane.spines[["top", "right"]].set_visible(False)
        pane.legend(loc="upper right", ncol=3, fontsize=8.5, frameon=False)
        pane = ax[1, col]
        data = np.loadtxt(OUT / f"{key}_2.csv", delimiter=",")
        shift = 100 * np.cos(np.deg2rad(2 * angles))[:, None] * data[:, 6] / waist.A
        im = pane.pcolormesh(
            t,
            angles,
            shift,
            cmap=cmap,
            vmin=-1.6,
            vmax=1.6,
            shading="nearest",
            rasterized=True,
        )
        pane.set(xlabel="Proper time / ℓ", ylim=(0, 180), yticks=[0, 45, 90, 135, 180])
    ax[0, 0].set_ylabel("Waist change from rest (%)")
    ax[1, 0].set_ylabel("Angle from polarization (°)")
    fig.colorbar(
        im,
        ax=ax[1, :],
        location="bottom",
        shrink=0.69,
        aspect=47,
        pad=0.02,
        label="Quadrupole displacement from the mean (% of rest radius)",
    )
    fig.savefig(OUT / "quadrupole.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    plot()
