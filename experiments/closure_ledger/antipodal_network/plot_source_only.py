"""Local pole continuation and the current-action ledger."""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import PercentFormatter

from .source_only import OUT, RATIO, load


def plot():
    curve = np.loadtxt(OUT / "continuation.csv", delimiter=",").T
    x = curve[:, -3]
    shift = (curve[:, -1] - RATIO) * 1e6
    guide = np.polynomial.Polynomial.fit(x, shift, len(x) - 1)
    grid = np.linspace(1.004, 1.021, 250)
    ink, blue, gold, teal = "#172e43", "#2261a8", "#b84e21", "#007971"
    with plt.rc_context(
        {
            "font.size": 10,
            "text.color": ink,
            "axes.labelcolor": ink,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.spines.left": False,
            "axes.spines.bottom": False,
        }
    ):
        fig, (a, b) = plt.subplots(
            1,
            2,
            figsize=(11, 4.2),
            layout="constrained",
            gridspec_kw={"width_ratios": [1, 1.25]},
        )
        for ax in (a, b):
            ax.tick_params(length=0, colors=ink, pad=6)
            ax.grid(axis="y", color="#e1e8ef")
            ax.set_axisbelow(True)
        a.set_title(
            "Two phase pairs at one pole ratio", loc="left", weight="bold", pad=16
        )
        a.plot(grid, guide(grid), color=blue, lw=2)
        a.scatter(x, shift, color=blue, s=26)
        a.axhline(0, color=ink, ls="--", lw=1)
        for label, state in zip(["L", "R"], load()[:2]):
            a.scatter(state[-2], 0, color=gold, s=65, zorder=4, ec="white")
            a.annotate(
                label,
                (state[-2], 0),
                xytext=(0, 11),
                textcoords="offset points",
                ha="center",
                weight="bold",
                color=gold,
            )
        a.set(
            xlim=(grid[0], grid[-1]),
            ylim=(-1.55, 0.92),
            xlabel="First birth phase (rad)",
            ylabel="(Pole ratio − 4.002632) × 10⁶",
        )
        a.set_xticks([1.005, 1.010, 1.015, 1.020])
        b.set_title(
            "Where the action sits in history L", loc="left", weight="bold", pad=16
        )
        t, *shares = np.loadtxt(OUT / "shares.csv", delimiter=",").T
        b.axvline(1, color=ink, ls="--", lw=1)
        for s, label, color in zip(
            shares,
            ["Hard", "Soft", "Exterior", "Auxiliary"],
            [blue, teal, gold, "#79659c"],
            strict=True,
        ):
            b.plot(t / np.pi, s, lw=1.8, color=color, label=label)
        b.set(
            xlim=(1 / 3, 5 / 3),
            ylim=(-0.02, 1.02),
            xlabel="Conformal time",
            ylabel="Share of current action",
        )
        b.yaxis.set_major_formatter(PercentFormatter(1))
        b.set_xticks(
            [1 / 3, 2 / 3, 1, 4 / 3, 5 / 3], ["π/3", "2π/3", "π", "4π/3", "5π/3"]
        )
        b.legend(ncol=4, frameon=False, loc="upper center", fontsize=9, columnspacing=1)
        fig.savefig(OUT / "source_only.png", dpi=155)
        plt.close(fig)


if __name__ == "__main__":
    plot()
