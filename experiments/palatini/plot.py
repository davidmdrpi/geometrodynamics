"""Reintegrate one positive core and compare the two geometries around the turn."""
from io import StringIO

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from .run import HERE, Palatini, cases, opening
from .score import read, score


def render():
    data = read()
    score(data)
    record = data[1]["fine"]
    entry, eps = list(cases())[1]
    p, _ = opening.setup()
    m, y = Palatini.project(p, entry, eps)
    turn, area = [t["clock"] for t in record["turns"]]
    end = record["stops"][-1]["clock"]
    time = np.sort(np.r_[np.linspace(turn-.9, end, 280), turn, area])
    sol = solve_ivp(m.rhs, (0, end), y, method="DOP853", t_eval=time,
                    rtol=2e-11, atol=1e-33, max_step=.025)
    if not sol.success:
        raise ValueError(sol.message)
    i = np.searchsorted(time, turn)
    metrics = [m.diagnostics(z) for z in sol.y.T]
    if abs(metrics[i]["rates"][1]) > 1e-6:
        raise ValueError("turn replay")
    w, r = sol.y[:2]
    physical = np.exp(w+3*r)
    ratios = np.array([m.map(z)[2] for z in sol.y.T])
    aux = physical*np.sqrt(ratios[:, 1]*ratios[:, 2]**3)
    x = time-turn
    teal, rust, ink, grid = "#006d71", "#ba4318", "#162f44", "#d4e0e7"
    fig = plt.figure(figsize=(10, 6.1))
    fig.text(.09, .925, "A sphere minimum inside a contracting gravity metric",
             color=ink, size=17, weight="bold")
    fig.text(.09, .875, "Core 96    /    positive coupling 0.0001    /    zero marks the physical sphere minimum",
             color=ink, size=10)
    axes = [fig.add_axes([.09+.49*(j % 2), .54-.38*(j//2), .37, .24]) for j in range(4)]
    for j, (ax, title) in enumerate(zip(axes, ["Physical radius  /  entry radius",
                                               "Transverse area  /  value at turn",
                                               "Speed  /  physical light speed",
                                               "Curvature   ε²K"])):
        ax.set_title(title, loc="left", weight="bold", color=ink, fontsize=11)
        ax.spines[:].set_visible(False)
        ax.grid(axis="y", color=grid, lw=.8)
        ax.tick_params(length=0, pad=5, colors=ink, labelsize=9)
        ax.axvline(0, color=ink, lw=.9, ls=":")
        ax.set_xlim(x[0], x[-1])
        if j < 2:
            ax.set_xticklabels([])
    axes[0].plot(x, np.exp(r), lw=2.6, color=teal)
    axes[0].scatter([0], [np.exp(r[i])], color=teal, s=30, zorder=3)
    axes[0].text(.22, .476, "0.46694", fontsize=10, color=teal)
    axes[1].plot(x, physical/physical[i], lw=2.6, color=teal, label="Physical")
    axes[1].plot(x, aux/aux[i], lw=2.2, color=rust, ls="--", label="Auxiliary")
    axes[1].legend(frameon=False, fontsize=9, loc="upper right")
    axes[2].plot(x, [e["gravity"][0] for e in metrics], lw=2.4, color=rust, label="Gravity")
    axes[2].plot(x, [e["waves"][4] for e in metrics], lw=2, ls="--", color=teal, label="Slow matter mode")
    axes[2].legend(frameon=False, fontsize=9)
    for key, style, color in (("curvature", "-", teal), ("auxiliary", "--", rust)):
        axes[3].semilogy(x, [eps**2*e[key] for e in metrics], lw=2.3, ls=style, color=color)
    axes[3].set_yticks([1e-4, 1, 1e4, 1e8])
    fig.text(.51, .047, "Decrease in log auxiliary five-volume since the turn", color=ink,
             fontsize=10, ha="center")
    return fig


if __name__ == "__main__":
    mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "palatini-core"})
    out = StringIO()
    render().savefig(out, format="svg", metadata={"Date": None})
    (HERE/"bounce.svg").write_text("\n".join(line.rstrip() for line in out.getvalue().splitlines())+"\n")
