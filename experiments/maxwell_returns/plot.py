"""Visualize sampled fine-grid fluxes. Always use the full grid for decisions."""
import argparse
from io import StringIO
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .score import HERE, MAIN, observations, quantities, summarize


def timeline(root, result):
    # Include the exact decision times even when off the 0.025 plotting mesh.
    end = result["times"][-1]
    at = np.union1d(np.arange(0, end+1, 25), result["times"])
    rec = [np.load(root/f"flux_{name}_512.npy")[at].transpose(1, 0, 2)
           for name in ("plus", "minus")]
    p, m = map(quantities, rec)
    delta = observations(m)-observations(p)
    incoming = .5*(p[..., 6:8]+m[..., 6:8]).sum(axis=-1)
    return dict(ms=at.tolist(), phase=delta.round(10).tolist(),
                mean_inward=incoming.round(10).tolist())


def render(data, result):
    t = .001*np.array(data["ms"])
    y = 100*np.asarray(data["phase"])
    at = np.searchsorted(data["ms"], result["times"])
    np.testing.assert_allclose(y[:, at], 100*np.array([r["shifts"] for r in result["results"]]),
                               atol=6e-9, rtol=0)
    inward = np.array(data["mean_inward"])
    colors = ("#005f79", "#c44515")
    ink = "#1c3347"
    fig, axes = plt.subplots(3, 1, figsize=(10, 8), sharex=True,
                             gridspec_kw={"height_ratios": [1, 1, .62]})
    fig.subplots_adjust(left=.11, right=.97, top=.89, bottom=.09, hspace=.38)
    titles = ("Net energy across the far cut", "Conserved charge in the far half",
              "Cumulative energy returning through both cuts from t = 4")
    fig.text(.11, .953, "Phase effects over two returns",
             size=16, weight="bold", color=ink)
    for j, ax in enumerate(axes):
        ax.set_title(titles[j], loc="left", weight="bold", color=ink, pad=8, fontsize=11)
        ax.set_ylabel("Percentage points" if j < 2 else "% of launch", color=ink)
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6, colors=ink)
        ax.grid(axis="y", color="#dfe6ea")
        ax.axhline(0, lw=1, color="#8f9fab")
        for ms in MAIN:
            if ms <= data["ms"][-1]:
                ax.axvline(ms/1000, color="#82919e", lw=.9, ls="--")
        for k, center in enumerate((.50, .85)):
            if j == 2:
                first = np.searchsorted(t, 4.)
                u = 100*(inward[k]-inward[k, first])
                u[:first] = np.nan
            else:
                u = y[k, :, (0, 4)[j]]
            ax.plot(t, u, color=colors[k], lw=1.65, label=f"Center {center:.2f}")
            i = np.flatnonzero(np.isin(data["ms"], MAIN))
            ax.scatter(t[i], u[i], color=colors[k], edgecolors="white", s=44,
                       zorder=4, clip_on=False)
        ax.set_xlim(0, t[-1])
    axes[-1].set_xlabel("Conformal time", color=ink, labelpad=8)
    ticks = [0, 4, 8, 12, 15.067, 19]+([23, 26.134] if t[-1] > 26 else [])
    axes[-1].set_xticks(ticks, labels=[str(x) for x in ticks])
    axes[0].legend(loc="lower right", bbox_to_anchor=(1.02, 1.2), frameon=False, ncol=2)
    return fig


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--root", type=Path)
    args = parser.parse_args()
    where = args.root or HERE
    result = summarize(json.loads((where/"returns.json").read_text()))
    dest = where/"timeline.json"
    if args.root:
        dest.write_text(json.dumps(timeline(args.root, result), allow_nan=False)+"\n")
    with mpl.rc_context({"svg.hashsalt": "return", "svg.fonttype": "none"}):
        svg = StringIO()
        render(json.loads(dest.read_text()), result).savefig(svg, format="svg",
                                                            metadata={"Date": None})
        (where/"returns.svg").write_text("\n".join(s.rstrip() for s in svg.getvalue().splitlines())+"\n")
