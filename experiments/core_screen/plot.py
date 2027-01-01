"""Plot the positive-coupling approach to the first principal zero and sigma controls."""
from io import StringIO

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from .gravity import HERE, Core, cases, opening
from .score import read, score


def render():
    data = read()
    score(data)
    p, _ = opening.setup()
    ink, teal, red = "#163348", "#007677", "#bc471a"
    fig = plt.figure(figsize=(10, 6.1))
    fig.text(.085, .93, "Which wave stops first?", weight="bold", color=ink, size=18)
    fig.text(.085, .877, "Projected cores   /   positive coupling of 10⁻⁶ in each core’s entry units",
             color=ink, size=11)
    for i, (entry, alpha) in enumerate((r for r in cases() if r[1] == 1e-6)):
        grid = entry["grid"]
        z = next(r["fine"] for r in data["boundary"] if r["grid"] == grid and r["alpha"] == alpha)
        m, start = Core.project(p, entry, alpha)
        t = np.linspace(0., z["clock"], 401)
        sol = solve_ivp(m.rhs, (0., t[-1]), start, method="DOP853", t_eval=t,
                        rtol=1e-11, atol=1e-24, max_step=.02)
        if not sol.success or abs(np.exp(sol.y[1, -1])-z["radius"]) > 1e-7:
            raise ValueError("boundary replay")
        points = []
        for state in sol.y.T:
            f, curve, _, _, u, v = m.geometry(state)
            sphere = (1+4*alpha*(2*u+m.planes(state)[0]))/f[2]
            points.append((alpha*np.sqrt(curve), f[6]/f[3], sphere))
        x, radial, angular = np.transpose(points)
        ax = fig.add_axes([.085+.485*i, .414, .388, .34])
        ax.set_title(["Core 96   /   radial scalar", "Core 128   /   angular tensor"][i],
                     pad=10, loc="left", color=ink, weight="bold", size=12)
        ax.plot(x, radial, color=teal, lw=2.5, label="Radial scalar")
        ax.plot(x, angular, color=red, lw=2.2, ls="--", label="Angular tensor")
        ax.scatter(x[-1], 0, s=42, color=[teal, red][i], zorder=3)
        ax.set(xlim=(0, .75), ylim=(-.05, 1.05), xlabel="Coupling × √K", ylabel="Squared speed")
        ax.set_xticks([0, .2, .4, .6])
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, colors=ink)
        ax.axhline(0, color=ink, lw=.8)
        ax.grid(axis="y", color="#dae4e6")
        if i == 0:
            ax.legend(frameon=False, loc="lower left", fontsize=9)
    fig.text(.085, .25, "How much outward sigma flow remains?", weight="bold", color=ink, size=14)
    fig.text(.085, .205, "Original phase 0   /   distance 0.20   /   first 0.25 retarded units", color=ink)
    long = data["sigma"][3]["rows"][-1]
    ax = fig.add_axes([.26, .042, .64, .135])
    for j, label in enumerate(["Tangent control", "Frozen control"]):
        retained = 1-long["excess"][j]/long["actual"]
        ax.barh(1-j, 1, color="#e2e9ec", height=.7)
        ax.barh(1-j, retained, color=ink, height=.7)
        ax.text(-.02, 1-j, label, ha="right", va="center", color=ink)
        ax.text(retained-.02, 1-j, f"{retained:.1%}", ha="right", va="center", color="white")
    ax.axis("off")
    return fig


if __name__ == "__main__":
    mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "core-screen"})
    output = StringIO()
    render().savefig(output, format="svg", metadata={"Date": None})
    svg = "\n".join(line.rstrip() for line in output.getvalue().splitlines())
    (HERE/"screen.svg").write_text(svg+"\n")
