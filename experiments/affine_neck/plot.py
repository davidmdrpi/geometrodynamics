"""Draw the registered scan and the central beams."""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .probe import HERE, read

BLUE, ORANGE = "#18558a", "#c05221"


def areas(record):
    s, r, w = np.array(record["history"]).T[:3]
    return s, r*r, r**3*w


def draw():
    data = read()
    main = [x for x in data["beams"] if x["n"] == 512 and x["shift"] == 0.]
    plus, minus = [areas(next(x for x in main if x["sign"] == j)) for j in (1, -1)]
    quiet = areas(data["quiet"])
    with mpl.rc_context({"svg.hashsalt": "affine", "axes.spines.top": False,
                         "axes.spines.right": False, "axes.edgecolor": "#9aacbc",
                         "text.color": "#213849", "font.size": 10}):
        fig, (a, b, c) = plt.subplots(1, 3, figsize=(12, 3.65), layout="constrained")
        a.set_title("1   Local curvature", loc="left", weight="bold")
        for sign, color in ((1, BLUE), (-1, ORANGE)):
            points = sorted((q["X"], q["peak"]) for q in data["pulses"]
                            if q["sign"] == sign and q["n"] == 512)
            a.plot(*zip(*points), "o-", color=color, label="Plus" if sign == 1 else "Minus")
        a.axhline(0, lw=1, color="#8494a1")
        a.set(xticks=[172, 174, 175, 176, 178], xlabel="Energy / weak energy", ylabel="Maximum C")
        a.legend(frameon=False, loc="upper left")
        b.set_title("2   Beam area at 175×", loc="left", weight="bold")
        c.set_title("3   Which phase gives more area?", loc="left", weight="bold")
        for j, label, color in ((1, "4D section", BLUE), (2, "6D bulk", ORANGE)):
            b.plot(quiet[0], quiet[j], ":", color="#75818c", lw=2)
            b.plot(plus[0], plus[j], color=color, lw=2.2, label=label)
            b.plot(minus[0], minus[j], color=color, lw=1)
            c.plot(plus[0], 100*(minus[j]/plus[j]-1), color=color, lw=2.2)
        b.plot([], [], ":", color="#75818c", lw=2, label="No packet")
        b.set(ylabel="Area / entrance area", ylim=(.25, 1.48))
        b.legend(loc="lower left", frameon=False)
        c.set(ylabel="Minus relative to plus (%)", ylim=(-.24, 1.36))
        c.axhline(0, lw=.8, color="#8494a1")
        for j, dim, height, color in ((2, 6, 1.22, ORANGE), (1, 4, -.19, BLUE)):
            gain = 100*(minus[j][-1]/plus[j][-1]-1)
            label = f"{dim}D   {gain:+.2f}%".replace("-", "−")
            c.text(.44, height, label, ha="right", color=color, weight="bold")
        for ax in (b, c):
            ax.axvline(0, ls="--", lw=.9, color="#9aacbc")
            ax.set(xlim=(-.5, .5), xticks=[-.5, -.25, 0, .25, .5], xlabel="Affine distance λ/b  (axis at 0)")
        path = HERE/"beam.svg"
        fig.savefig(path, metadata={"Date": None})
        path.write_text("".join(t.rstrip()+"\n" for t in path.read_text().splitlines()))
        return fig


if __name__ == "__main__":
    draw()
