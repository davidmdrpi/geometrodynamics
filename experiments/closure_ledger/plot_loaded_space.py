"""Print the tables of docs/loaded_space.md and draw its figure, from the archives of the probes

    python -m experiments.closure_ledger.plot_loaded_space
"""

import functools
import json
import math

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from experiments.closure_ledger import loaded_space_probe as first
from experiments.closure_ledger import loaded_space_vibrations_probe as second

INK, GRAY, GRID, BLUE, ORANGE, AQUA = "#191919", "#666666", "#e4e4e4", "#257de0", "#f47230", "#00b894"
UNTIL = 5.5                                   # later the space E is too far from rest to tell its vibrations apart
BETWEEN = (56, 85)                            # the largest S that survived both packets, and the smallest that did not


def run_of(name: str):
    """The registered runs are the first ones with their names. Of the exploratory ones the latest counts"""
    runs = sorted((first.HERE / "runs").glob(f"*_{name}_probe/probe.json"))
    return runs[-1] if name.endswith(("limits", "long", "action")) else runs[0]


@functools.lru_cache(None)
def archive(name: str) -> dict:
    return json.loads(run_of(name).read_text())["done"]


def cases() -> dict:
    """All matched packets: the numbers of the rule, the ends of the two runs, and whether the rule was tested"""
    one, two, more = map(archive, ("loaded_space", "loaded_space_vibrations", "loaded_space_limits"))
    out = {name: dict(x, registered=False) for name, x in more.items() if name.startswith("case")}
    for test, names in (("first", first.SPACES), ("second", second.SPACES)):
        for name in names:
            pair = one[f"run | {name} | matched"] if test == "first" else two[name]["packets"]
            out[f"{test} | {name}"] = dict(more[f"known | {test} | {name}"], registered=test == "second",
                                           end=[x["end"][-1] for x in pair])
    for x in out.values():
        x["stayed"] = sum(end == first.LONG for end in x["end"])
    return out


# ---- the tables ------------------------------------------------------------------------------------------------------

def up(x: float, digits: int) -> str:
    return f"{math.ceil(x * 10 ** digits - 1e-9) / 10 ** digits:.{digits}f}"


def down(x: float, digits: int) -> str:
    return f"{math.floor(x * 10 ** digits + 1e-9) / 10 ** digits:.{digits}f}"


def percent(x: float) -> str:
    return f"{100 * x:.1f}%"


def row(*cells) -> str:
    return "| " + " | ".join(cells) + " |"


def held(x: dict) -> bool:
    return x["why"] == ["held", "held"]


def largest(pair: list) -> float:
    """Largest change of the circle"""
    return max(max(x["circle"]) for x in pair)


def ends(pair: list, digits: int = 1) -> list:
    return [f"{x['end'][-1]:.{digits}f}" for x in pair]


def left(test: str, name: str) -> list:
    """How much of J0 is in the packet's two swings: the least within 100 T and that at 100 T, from both packets"""
    pair = archive("loaded_space_action")[f"{test} | {name} | 1"]["packets"]
    return [f"{min(x[key] for x in pair):.2f}" for key in ("least", "last")]


def first_table() -> str:
    record, names = archive("loaded_space"), list(first.SPACES)
    matched, offset = ({name: record[f"run | {name} | {which}"] for name in names} for which in ("matched", "offset"))
    lines = [row("", "Limit", *(name.capitalize() for name in names)), "|---|---|" + "---:|" * len(names)]

    def add(title, limit, cell, bold=lambda name: False):
        cells = [cell(name) for name in names]
        lines.append(row(title, limit, *(f"**{x}**" if bold(name) else x for name, x in zip(names, cells))))

    def lost(which, digits=1):
        def cell(name):
            pair = record.get(f"run | {name} | {which}", [])
            return "survived" if any(map(held, pair)) else ", ".join(ends(pair, digits)) + " T" if pair else "–"
        return cell

    def signs(payer):
        return lambda name: str(record.get(f"sign | {name} | {payer}", {"opposite": "–"})["opposite"])

    add("Action J₀, in b³", "", lambda name: f"{first.REST[name][2]:.3f}")
    add("Tolerance t", "", lambda name: f"{100 * first.REST[name][3] / first.REST[name][2]:.2f}%")
    add("**P1.** Largest change of the circle", "at most 5%",
        lambda name: percent(largest(matched[name])) if all(map(held, matched[name]))
        else "ran away after " + ", ".join(ends(matched[name])) + " T", lambda name: not all(map(held, matched[name])))
    add("— full detector, at least", "0.9", lambda name: down(min(x["full"] for x in matched[name]), 3)
        if all(map(held, matched[name])) else "–", lambda name: held(matched[name][0]) and min(
            x["full"] for x in matched[name]) < 0.9)
    add("— empty detector, at most", "0.1", lambda name: up(max(x["empty"] for x in matched[name]), 3)
        if all(map(held, matched[name])) else "–")
    for i, title in enumerate(("least within 100 T", "at 100 T")):
        add(f"— action in the packet, {title}, *exploratory*", "",
            lambda name, i=i: left("first", name)[i] if all(map(held, matched[name])) else "–")
    add("**P2.** Fluxes for 1.1 J_max, ran away after", "100 T", lost("over"),
        lambda name: held(record[f"run | {name} | over"][0]))
    add("— for J_min/2, ran away after", "100 T", lost("under"))
    add("— unchanged fluxes, ran away after", "1 T", lost("unchanged", 2))
    add("**P3.** Too much by 1.5 (J₁ − J₀), ran away after", "1.5 slow periods",
        lambda name: ", ".join(ends(offset[name][:2])) + " T")
    add("— too much or too little by 0.25 (J₁ − J₀), largest change of the circle", "survives",
        lambda name: percent(largest(offset[name][2:])) if all(map(held, offset[name][2:]))
        else "ran away after {} to {} T".format(*sorted(ends(offset[name][2:]), key=float)[::3]),
        lambda name: not all(map(held, offset[name][2:])))
    add("**P4.** Rate of the round change that grows without a packet", "only B, C, E",
        lambda name: "–" if name == "old" else ", ".join(
            f"{x[1]:.4f}" for x in record[f"shapes | {name} | 0 | 0 | 1"]["grow"]) or "none")
    add("**P5.** Opposite samples in a row, if the metric pays", "at least 5", signs("metric"))
    add("— if the magnetic field pays", "less than 5", signs("magnetic field"))
    return "\n".join(lines)


def second_table() -> str:
    record, more = archive("loaded_space_vibrations"), archive("loaded_space_limits")
    lines = [row("", "S", "x", "t", "Prediction", "What happened", "Circle, at most", "Full detector, at least",
                 "(1 − full)/x", "Action in the packet, least", "— at 100 T"),
             "|---|---:|---:|---:|---|---|---:|---:|---:|---:|---:|"]
    for name in second.SPACES:
        pair, numbers = record[name]["packets"], more[f"known | second | {name}"]
        x, t, s = (numbers[key] for key in ("takes", "tolerance", "ratio"))
        keeps, stayed = name not in second.LOSE, all(map(held, pair))
        full = min(y["full"] for y in pair)
        lines.append(row(
            name.replace(" ", ", ") + " wave" * (" " in name), f"{s:.{int(s < 10)}f}",
            f"{x:.4f}" if x < 0.1 else f"{x:.{2 * (x < 10)}f}", f"{100 * t:.2f}%",
            ("survives" + ", less in the detector" * (name in second.KEEP_IN_RESONANCE)) if keeps else "runs away",
            "survived" if stayed else "ran away after {} and {} T".format(*ends(pair)),
            percent(largest(pair)) if stayed else "–", down(full, 3) if stayed else "–",
            " and ".join(f"{(1 - y['full']) / x:.2f}" for y in pair) if name in second.KEEP else "–",
            *(left("second", name) if stayed else ("–", "–"))))
    return "\n".join(lines)


GROUPS = ((-math.inf, 1), (1, 1.5), (1.5, 1.9), (1.9, math.inf))


def third_table() -> str:
    """How many spaces survived both packets, one or none, by the lift"""
    lines = [row("Lift", "Cases", "Survived both packets", "Survived one", "Survived none"),
             "|---|---:|---:|---:|---:|"]
    for low, high in GROUPS:
        some = [x for x in cases().values() if low <= x["lift"] < high]
        lifts = sorted(x["lift"] for x in some)
        title = ("below 1" if low == -math.inf else f"{lifts[0]:.1f} and more" if high == math.inf else
                 " and ".join(f"{x:.2f}" for x in lifts))
        lines.append(row(title, str(len(some)), *(str(sum(x["stayed"] == n for x in some)) for n in (2, 1, 0))))
    return "\n".join(lines)


# ---- the figure ------------------------------------------------------------------------------------------------------

def clean(ax, title, across, height):
    ax.set_title(title, loc="left", size=11.5, weight="bold", color=INK, pad=30)
    ax.text(0, 1.025, height, transform=ax.transAxes, color=GRAY, size=10, va="bottom")
    ax.set_xlabel(across, color=GRAY, labelpad=6)
    ax.spines[:].set_visible(False)
    ax.tick_params(which="both", length=0, colors=GRAY, pad=5)
    ax.set_axisbelow(True)
    ax.grid(color=GRID, lw=1)


def plot(path):
    mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "loaded-space", "font.family": "DejaVu Sans",
                         "font.size": 10, "text.color": INK})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.8), width_ratios=(1, 1.3))
    fig.subplots_adjust(left=.05, right=.985, bottom=.10, top=.86, wspace=.16)

    trace, size = archive("loaded_space_limits")["trace | E"], 11     # the mean over one exchange time
    packet = np.pad(np.add(trace["first"], trace["second"]), size // 2, "edge")
    a.fill_between(np.arange(len(trace["detector"])) / 10, trace["detector"], color=BLUE, alpha=.16, lw=0,
                   label="Part in the detector")
    a.plot(np.arange(len(trace["first"])) / 10, np.convolve(packet, np.ones(size) / size, "valid"), color=BLUE, lw=2.4,
           label="Packet, wave and detector together")
    a.plot(.5 + np.arange(len(trace["vibration_from_0.5_T"])) / 10, trace["vibration_from_0.5_T"], color=ORANGE, lw=2.4,
           label="Taken by one vibration of the space")
    clean(a, "Space E loses its packet", "Time in exchange times T", "Action, as a share of the packet's")
    a.set(xlim=(0, UNTIL), ylim=(0, 1.36))
    a.set_yticks([0, .25, .5, .75, 1], ["0", "25%", "50%", "75%", "100%"])
    a.legend(loc="upper right", frameon=False, labelcolor=INK, borderaxespad=.2)

    x = np.geomspace(1e-3, 1e3, 400)
    low, high = (np.minimum(x, 1) / s for s in BETWEEN[::-1])
    b.fill_between(x, low, high, color="#d9d9d9", lw=0)
    everything, labels = cases(), {"K2": (0, -17, "center"), "L1": (0, -17, "center"), "L2 lighter": (0, 10, "center")}
    kinds = {2: (BLUE, "o", "Survived both packets for 100 T"), 0: (ORANGE, "X", "Survived neither"),
             1: (AQUA, "D", "Ran away once, after 91 T")}
    for stayed, (color, marker, text) in kinds.items():
        for registered, style in ((False, dict(ms=7, mec="white", mew=1, alpha=.7, label=text)),
                                  (True, dict(ms=11, mec=INK, mew=1.3))):
            some = [(z["takes"], z["tolerance"]) for z in everything.values()
                    if (z["stayed"], z["registered"]) == (stayed, registered)]
            if some:
                b.plot(*zip(*some), marker, color=color, zorder=3 + registered, **style)
    b.plot([], [], "o", ms=11, color="white", mec=INK, mew=1.3, label="Dark edge: second registered test")
    for name in second.SPACES:
        z = everything[f"second | {name}"]
        *shift, side = labels.get(name, (9, 5, "left"))
        b.annotate(name, (z["takes"], z["tolerance"]), shift, textcoords="offset points", ha=side, size=9, color=INK)
    b.set(xscale="log", yscale="log", xlim=(1.5e-3, 700), ylim=(1.2e-3, .5))
    clean(b, "What decides if a space survives its packet", "What its vibrations can take, x, as a share of the "
          "packet's action", "What the space tolerates, t")
    b.set_xticks([.01, .1, 1, 10, 100], ["1%", "10%", "100%", "10 times", "100 times"])
    b.set_yticks([.002, .005, .01, .02, .05, .1], ["0.2%", "0.5%", "1%", "2%", "5%", "10%"])
    b.minorticks_off()
    b.legend(loc="upper right", ncols=2, frameon=False, labelcolor=INK, borderaxespad=.2, columnspacing=1.4)
    fig.savefig(path, metadata={"Date": None})
    path.write_text("".join(line.rstrip() + "\n" for line in path.read_text().splitlines()))
    plt.close(fig)


if __name__ == "__main__":
    print("\n\n".join([first_table(), second_table(), third_table()]))
    plot(first.HERE.parents[1] / "docs" / "loaded_space.svg")
