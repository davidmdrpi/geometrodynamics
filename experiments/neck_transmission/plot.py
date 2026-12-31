"""Plot direct velocity trajectories, angular receivers and radial conjugate points."""
import json
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .probe import HERE

BLUE, RED, INK = "#1565a0", "#be4a22", "#142f45"


def passage(data):
    late = data["extended"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(11, 3.55), layout="constrained",
                               gridspec_kw={"width_ratios": [1.8, 1]})
    a.set_title(f"The same incident ray   ·   q = {late['q']:.5f}", loc="left", weight="bold")
    a.axhline(0, lw=1, color="#8a9aab")
    a.axvline(2.4, ls=":", lw=1.5, color="#7e8c9a")
    a.text(2.32, .245, "First cutoff", ha="right", color="#516579")
    for track, col, label in zip(late["paths"], [BLUE, RED], ["Plus returns", "Minus goes through"]):
        t, x = np.array(track).T
        for ax in (a, b):
            ax.plot(t, x, color=col, lw=2.5, label=label, ls="--" if col == BLUE else "-")
        a.scatter(t[-1], x[-1], color=col, s=38)
        a.text(t[-1]-.09, x[-1], f"t = {t[-1]:.3f}", ha="right", va="center", color=col)
    a.set(xlim=(0., 4.85), ylim=(-.34, .34), xlabel="Conformal time t", ylabel="Signed meridian x",
          yticks=[-.30, -.15, 0, .15, .30])
    a.legend(frameon=False, loc="lower left")
    b.set_title("Where the rays separate", loc="left", weight="bold")
    b.axhline(-.156907, color="#758699", lw=1, ls=":")
    b.text(1.74, -.155, "Static barrier", color="#516579")
    b.set(xlim=(1.70, 2.8), ylim=(-.184, -.125), xlabel="Conformal time t", ylabel="Signed meridian x")
    return fig


def receivers(data):
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(12, 3.6), layout="constrained")
    for ax, title, name, center, half in (
            (a, "Strong pair", "strong", .97316, .00042),
            (b, "Equal initial stress", "matched", .97170, .00028)):
        row = data[name+"_receiver"]
        z = np.array(row["samples"])
        ax.set_title(title, loc="left", weight="bold")
        ax.axhline(0, color="#657989", linewidth=1)
        for col, color, label in [(1, BLUE, "Plus"), (2, RED, "Minus")]:
            ax.plot(z[:, 0], np.cos(z[:, col]), "o-", markersize=3, color=color, label=label)
        for g in row["groups"]:
            ax.axvspan(g["start"], g["end"], color="#cae8df", alpha=.65, zorder=-1)
        ax.set(xlim=(center-half, center+half), xlabel="Incident q")
        ax.ticklabel_format(useOffset=False)
        ax.locator_params(axis="x", nbins=4)
    a.set_ylabel("Signed receiver position  cos φ")
    a.legend(loc="upper left", frameon=False)
    root = data["circle"]
    series = np.array(root["roots"])[:, 1, :, :, 0]
    gaps = series[:, 1]-series[:, 0]
    c.set_title("First circle caustic", loc="left", weight="bold")
    c.plot(root["times"], gaps[0]*1000, color=INK, lw=2.4, label="Strong")
    c.plot(root["times"], gaps[1]*175000, color=RED, ls="--", lw=1.8, label="175 × weak")
    c.set(xlabel="Axis crossing time u", ylabel="Minus − plus in λ/b  (× 10⁻³)")
    c.legend(loc="upper left", frameon=False)
    return fig


if __name__ == "__main__":
    data = json.loads((HERE/"results.json").read_text())
    for render in (passage, receivers):
        path = HERE/f"{render.__name__}.svg"
        with mpl.rc_context({"svg.hashsalt": render.__name__, "font.size": 10, "text.color": INK,
                             "axes.spines.top": False, "axes.spines.right": False,
                             "axes.edgecolor": "#a1b4c0", "axes.labelcolor": INK}):
            render(data).savefig(path, metadata={"Date": None})
        path.write_text("".join(s.rstrip()+"\n" for s in path.read_text().splitlines()))
