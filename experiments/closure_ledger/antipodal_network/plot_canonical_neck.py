"""Compare angular sampling and fixed-momentum reconstruction at peak nodes."""

import json

import matplotlib.pyplot as plt
import numpy as np

from .canonical_neck import OUT


def main():
    layers = json.loads((OUT / "layers.json").read_text())
    results = json.loads((OUT / "momentum.json").read_text())
    ink, blue, rust = "#142e46", "#027379", "#b74c0a"
    plt.rcParams.update(
        {
            "font.size": 11,
            "text.color": ink,
            "axes.labelcolor": ink,
            "axes.edgecolor": "#a8b5c0",
            "axes.spines.right": False,
            "axes.spines.top": False,
            "xtick.color": ink,
            "ytick.color": ink,
        }
    )
    fig, axs = plt.subplots(2, 2, figsize=(10, 7.5), layout="constrained")
    fig.suptitle(
        "Sharp energy peaks persist when momentum is held fixed",
        weight="bold",
        fontsize=16,
    )
    for ax in axs.ravel():
        ax.grid(axis="y", color="#dae3e7", lw=0.7)
        ax.set_axisbelow(True)
    for j, (sector, label, color) in enumerate(
        [("N", "Free waist", blue), ("D", "Fixed waist", rust)]
    ):
        sub = sorted([r for r in layers if r["sector"] == sector], key=lambda r: r["n"])
        ax = axs[0, j]
        ax.set_title(f"{sector}    {label}", loc="left", weight="bold")
        for k, (key, name, shade) in enumerate(
            [
                ("discrete_excess", "Original rule", ink),
                ("reintegrated_excess", "Same velocity", "#b6c7ce"),
                ("reconstructed_excess", "Same momentum", color),
            ]
        ):
            ax.bar(
                np.arange(3) + (k - 1) * 0.25,
                [100 * r["solve"][key] / r["work"] for r in sub],
                width=0.235,
                color=shade,
                label=name,
            )
        ax.set_xticks(range(3), [r["n"] for r in sub])
        ax.set(
            xlabel="Axial panels per piece",
            ylabel="Peak node energy (% of work)",
            ylim=(0, 28),
        )
        ax.legend(
            loc="upper center",
            ncol=3,
            frameon=False,
            fontsize=8.4,
            columnspacing=0.8,
            handlelength=1.1,
        )
        runs = sorted(
            [
                r
                for r in results["primary"] + results["short_checks"]
                if r["sector"] == sector
                and r["n"] == 64
                and r["modes"] == 5
                and r["refine"] == 1
            ],
            key=lambda r: r["cap"],
        )
        axs[1, 0].plot(
            [r["cap"] for r in runs],
            [r["first_5_30"]["peak"] for r in runs],
            "o-",
            color=color,
            lw=2,
            label=sector,
        )
        axs[1, 1].plot(
            [r["n"] for r in sub],
            [-np.log10(r["solve"]["gap"]) for r in sub],
            "o-",
            color=color,
            lw=2,
            label=sector,
        )
    left, right = axs[1]
    left.set_title(
        "Sampled peak grows with angular cap", loc="left", weight="bold", fontsize=12
    )
    left.set(
        xlabel="Angular panels per quadrant",
        ylabel="Peak excess density",
        ylim=(0, None),
    )
    left.legend(frameon=False)
    right.set_title(
        "Reconstructed margin shrinks", loc="left", weight="bold", fontsize=12
    )
    right.set_xticks([64, 128, 256])
    right.set(
        xlabel="Axial panels per piece",
        ylabel="−log₁₀(Q/D) at the drive axis",
        ylim=(0, 100),
    )
    right.axhline(-np.log10(np.finfo(float).eps), color=ink, ls=":", lw=1)
    right.text(70, 8, "Binary64 precision near unity", fontsize=9)
    right.legend(frameon=False)
    fig.savefig(OUT / "canonical.png", dpi=145)
    plt.close(fig)


if __name__ == "__main__":
    main()
