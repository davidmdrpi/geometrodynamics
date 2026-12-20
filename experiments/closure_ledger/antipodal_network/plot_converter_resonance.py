"""Interior spectrum and carrier response for the same Alice handle."""

import json

import matplotlib.pyplot as plt
import numpy as np

from .converter_resonance import OUT, RATIO, response, rim_force


def plot():
    data = json.loads((OUT / "response.json").read_text())
    z = data["proper"]["z"]
    # Match each example at the carrier with the most favorable static subtraction.
    x = np.linspace(0.98, 1.02, 101)
    A = np.array([response(z * np.sqrt(t))[0] for t in x])
    loads = (A - 1 / rim_force.green()) / np.array(data["proper"]["delta"])
    spring = (RATIO**2 - 1) * x / (x - RATIO**2)
    ink, blue, orange = "#172e43", "#1769a5", "#b24c1c"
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
        fig, (a, b) = plt.subplots(1, 2, figsize=(11, 4.1), layout="constrained")
        for ax in (a, b):
            ax.tick_params(length=0, colors=ink, pad=6)
            ax.grid(axis="y", color="#e1e8ef")
            ax.set_axisbelow(True)
        a.set_title("Which modes the rim excites", loc="left", weight="bold", pad=12)
        for waist, color, label in [("N", blue, "Neumann"), ("D", orange, "Dirichlet")]:
            rows = [r for r in data["lines"] if r["waist"] == waist]
            f = np.array([r["nu"] / z for r in rows])
            y = 100 * np.array([r["static_share"] for r in rows])
            a.vlines(f, 1e-5, y, color=color, alpha=0.52)
            a.scatter(f, y, color=color, label=label, s=18)
        a.axvline(RATIO, color=ink, ls="--", lw=1.3, label="Fitted pole")
        a.set(
            yscale="log",
            ylim=(1e-5, 140),
            xlim=(0, 4.6),
            xlabel="Natural frequency / carrier",
            ylabel="Share of static rim compliance (%)",
        )
        a.legend(frameon=False, ncol=1, loc="upper center")
        b.set_title(
            "Same carrier value, different slopes", loc="left", weight="bold", pad=12
        )
        b.axvline(0, color="#abb5c0", lw=1)
        offset = 100 * (np.sqrt(x) - 1)
        b.plot(offset, loads[:, 0], color=blue, label="Neumann waist", lw=2)
        b.plot(offset, loads[:, 1], color=orange, label="Dirichlet waist", lw=2)
        b.plot(offset, spring, color=ink, label="Fitted spring", lw=2, ls="--")
        b.set(
            xlabel="Frequency offset from carrier (%)",
            ylabel="Load / magnitude of carrier load",
            xlim=(-1.02, 1.02),
        )
        b.legend(frameon=False, loc="lower left")
        fig.savefig(OUT / "converter_resonance.png", dpi=145)
        plt.close(fig)


if __name__ == "__main__":
    plot()
