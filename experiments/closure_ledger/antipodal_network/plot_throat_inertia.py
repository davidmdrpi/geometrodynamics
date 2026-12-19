"""Compare how the same throat moves under two different spatial drives."""

import json

import matplotlib.pyplot as plt
import numpy as np
from scipy.linalg import solve_banded

from .throat_inertia import OUT, matrices, scalar


def plot():
    data = json.loads((OUT / "response.json").read_text())
    design = data["exploratory_distributed"][-1]
    x, n, c = data["x"], design["panels"], design["coupling"]
    m, r, edges, diagonal = matrices(n)

    def forced(shift, force):
        matrix = np.array([np.r_[0, -edges], diagonal + shift * m, np.r_[-edges, 0]])
        return solve_banded((1, 1), matrix, force)

    line = -m / m.sum()
    line[n] += 1
    rim = forced(-x, line)
    p = r - (m @ r) / m.sum()
    body = forced(c - x, c * m * p)
    t = np.linspace(0, 2, 2 * n + 1)
    teal, amber, ink = "#007767", "#bc4d16", "#20344c"
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(11, 4.1), layout="constrained")
    for panel in (ax, bx):
        panel.spines[["top", "right"]].set_visible(False)
        panel.grid(axis="y", color="#e3e9ee")
        panel.set_axisbelow(True)
        panel.axhline(0, color=ink, lw=0.8)
    ax.axvline(1, color=ink, ls=":", lw=1)
    ax.plot(t, rim / max(abs(rim)), color=amber, lw=2, label="Rim force")
    ax.plot(t, body / max(abs(body)), color=teal, lw=2.5, label="Distributed springs")
    ax.set(
        xticks=[0, 1, 2],
        xticklabels=["Equator", "Rim", "Waist"],
        xlim=(0, 2),
        ylim=(-1.52, 1.14),
        ylabel="Shift / peak absolute shift",
        xlabel="Meridional position",
    )
    ax.legend(frameon=False, loc="lower left", fontsize=9)
    ax.set_title(
        "Internal motion at the carrier", loc="left", color=ink, fontweight="bold"
    )
    ratio = np.linspace(0, 3.6, 181)
    y = ratio**2
    target = (scalar.RATIO**2 - 1) * y / (scalar.RATIO**2 - y)
    result = [
        design["gain"] * c * ((m * p) @ (forced(c - x * v, c * m * p) - p)) / data["b"]
        for v in y
    ]
    bx.plot(ratio, target, lw=2, ls="--", color=ink, label="Fitted single spring")
    bx.plot(ratio, result, lw=2.5, color=teal, label="Distributed springs")
    bx.plot(1, 1, "o", color=amber)
    bx.set(
        xlabel="Frequency / carrier",
        ylabel="Attractive load  −F / b",
        xlim=(0, 3.6),
        ylim=(-1, 36),
    )
    bx.annotate(
        "Carrier match",
        (1, 1),
        xytext=(0.25, 9),
        arrowprops={"arrowstyle": "->", "color": ink},
    )
    bx.legend(frameon=False, loc="upper left", fontsize=9)
    bx.set_title(
        "The two loads separate above the carrier",
        loc="left",
        color=ink,
        fontweight="bold",
    )
    fig.savefig(OUT / "throat_inertia.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    plot()
