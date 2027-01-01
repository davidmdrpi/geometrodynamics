"""Reintegrate core 96 beyond the original safety stops."""
from io import StringIO

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import solve_ivp

from .run import Fold, Palatini, cases, HERE, opening, read
from .score import archive, score


def render():
    rows = archive()
    score(rows)
    p, _ = opening.setup()
    controls = read()
    fig = plt.figure(figsize=(10, 5.1))
    ink, teal, rust = "#142e43", "#006c72", "#b33d10"
    fig.text(.09, .9, "Both reopened spheres turn back", weight="bold", color=ink, size=18)
    fig.text(.09, .84, "Core 96    /    solid to the original safety stop, dashed to the velocity fold",
             color=ink, size=11)
    for panel, row in enumerate(rows[1:3]):
        i = row["index"]
        m, y = Palatini.project(p, *list(cases())[i])
        f = Fold(m)
        start = np.r_[y[:10], np.log1p(m.eps*(m.matter.stress(y[:10])[2]*-1)), np.zeros(8)]

        def stop(t, z):
            return f.evaluate(z, "slope")

        stop.terminal = True
        sol = solve_ivp(lambda t, z: f.evaluate(z), (0, 80), start, method="DOP853",
                        events=stop, max_step=.04, rtol=1e-10, atol=1e-33)
        e = row["fine"]
        if sol.status != 1 or abs(np.exp(sol.y[1, -1])-e["end"]["radius"]) > 1e-6:
            raise ValueError("fold replay")
        first, second = e["turns"]
        x = sol.y[14]-first["clock"]
        r = np.exp(sol.y[1])
        z = controls[i]["fine"]["stops"][-1]["clock"]-first["clock"]
        j = np.searchsorted(x, z)
        ax = fig.add_axes([.09+.475*panel, .21, .375, .52])
        ax.set_title(["Coupling 10⁻⁴", "Coupling 10⁻⁶"][panel], loc="left", weight="bold",
                     color=ink, fontsize=12)
        ax.spines[:].set_visible(False)
        ax.grid(axis="y", color="#d4dfe5")
        ax.tick_params(length=0, colors=ink)
        ax.plot(x[:j+1], r[:j+1], color=teal, lw=2.4)
        ax.plot(x[j:], r[j:], color=rust, lw=2.4, ls="--")
        ax.set(xlim=(-.7, 13), ylim=[(.447, .6), (.30, .42)][panel])
        for point, pos, color in [(first, (4, -16), teal), (second, (-30, 10), rust),
                                  (e["end"], (-39, -14), rust)]:
            px, py = point["clock"]-first["clock"], point["radius"]
            ax.scatter(px, py, color=color, s=32, zorder=3)
            ax.annotate(f"{py:.4f}", (px, py), xytext=pos, textcoords="offset points", color=color)
        if not panel:
            ax.set_ylabel("Sphere radius / entry radius", color=ink)
    fig.text(.52, .076, "Decrease in log auxiliary five-volume since the first turn",
             color=ink, ha="center")
    return fig


if __name__ == "__main__":
    mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "second-turn"})
    out = StringIO()
    render().savefig(out, format="svg", metadata={"Date": None})
    (HERE/"second_turn.svg").write_text("\n".join(line.rstrip() for line in out.getvalue().splitlines())+"\n")
