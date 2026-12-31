"""Render the phase contrast and energy-matched controls from the archive."""
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np


def draw(folder):
    data = [json.loads(x) for x in (folder/"traces.jsonl").read_text().splitlines()]
    rows = {x["name"]: x for x in data if x["n"] == 192}
    t = np.arange(161)*.005

    def difference(key):
        return 1e4*np.subtract(rows["pair+"][key], rows["pair-"][key])

    with mpl.rc_context({"svg.hashsalt": "null", "font.size": 10,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "axes.edgecolor": "#9ca8b1", "text.color": "#203852"}):
        fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.35), width_ratios=(1.5, 1),
                                   layout="constrained")
        a.set_title("Change on reversing the electric phase", loc="left", weight="bold")
        a.axhline(0, color="#b0bbc4", lw=.8)
        a.plot(t, difference("C"), color="#184478", lw=2.5, label="Total")
        a.plot(t, -2*difference("E")/3, color="#cd6024", ls="--", lw=1.8, label="Weyl term")
        a.plot(t, difference("H")/2, color="#00897c", ls="-.", label="Bulk Ricci term")
        a.set(xlim=(.15, .8), xlabel="Axis proper time / initial lapse", ylabel="Difference in C  (× 10⁻⁴)")
        a.legend(frameon=False, loc="lower left", fontsize=9)
        b.set_title("Peak change at equal energy", loc="left", weight="bold")
        peaks = []
        for name in ("electric", "pair-", "pair+", "scalar"):
            y = np.array(rows[name]["C"])
            peaks.append(1e3*max(abs(y[30:]-y[0])))
        bars = b.barh(["Electric", "Pair −", "Pair +", "Scalar"], peaks, height=.58,
                      color=["#00897c", "#537dae", "#184478", "#00897c"])
        b.bar_label(bars, fmt="%.3f", padding=4)
        b.set(xlim=(0, 5.55), xlabel="Peak |C − C(0)|  (× 10⁻³)")
        dest = folder/"phase.svg"
        fig.savefig(dest, metadata={"Date": None})
        dest.write_text("".join(line.rstrip()+"\n" for line in dest.read_text().splitlines()))
        return fig


if __name__ == "__main__":
    draw(Path(__file__).parent)
