"""Display local acceleration and the displacement after wave propagation."""

import json

import matplotlib.pyplot as plt
import numpy as np

from .distributed_traction import OUT, driven, parts


def plot():
    data = json.loads((OUT / "response.json").read_text())
    n = data["grids"][-1]["n"]
    m, r, _, _, _, _ = parts(n)
    v, u = driven(n, data["z"], 0.5, False, profiles=True)
    p = r - m @ r / m.sum()
    t = np.linspace(0, 2, len(m))
    f = 2 * v[: n + 1] / r[: n + 1]
    ink, orange, blue = "#20344c", "#b74615", "#00736e"
    fig, (ax, bx) = plt.subplots(
        1, 2, figsize=(11, 4), layout="constrained", sharey=True
    )
    for pane in (ax, bx):
        pane.axvspan(1, 2, color="#eef3f8")
        pane.axvline(1, color="#7b8c9e", lw=1, ls=":")
        pane.axhline(0, color="#7b8c9e", lw=0.8)
        pane.set(
            xlim=(0, 2),
            ylim=(-1.12, 1.38),
            xticks=[0, 1, 2],
            xticklabels=["Equator", "Rim", "Waist"],
            xlabel="Meridional position",
        )
        pane.spines[["top", "right"]].set_visible(False)
        pane.text(0.5, 1.16, "Spherical band", ha="center", color=ink)
        pane.text(1.5, 1.16, "Catenoid", ha="center", color=ink)
    ax.set_ylabel("Signed amplitude / peak magnitude")
    ax.plot(t[: n + 1], f / max(abs(f)), color=orange, lw=2.5)
    ax.plot(t[n:], 0 * t[n:], color=orange, lw=2.5)
    ax.annotate(
        "Zero local drive",
        (1.5, 0),
        xytext=(1.5, 0.55),
        ha="center",
        arrowprops={"arrowstyle": "->", "color": ink},
    )
    ax.set_title(
        "Acceleration from scalar stress", loc="left", color=ink, fontweight="bold"
    )
    bx.plot(t, p / max(abs(p)), color=ink, ls="--", lw=1.8, label="Radius profile")
    bx.plot(t, u / max(abs(u)), color=blue, lw=2.2, label="Driven shift")
    bx.legend(loc="center right", bbox_to_anchor=(1, 0.76), framealpha=0.93, fontsize=9)
    bx.set_title(
        "Motion extends into the neck", loc="left", color=ink, fontweight="bold"
    )
    fig.savefig(OUT / "distributed_traction.png", dpi=160)
    plt.close(fig)


if __name__ == "__main__":
    plot()
