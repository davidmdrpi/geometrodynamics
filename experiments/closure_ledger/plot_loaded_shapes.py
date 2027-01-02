"""Print the tables of docs/loaded_shapes.md and draw its figure, from the archives of the probes

    python -m experiments.closure_ledger.plot_loaded_shapes
"""

import functools
import json

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from experiments.closure_ledger import loaded_shapes_grid_probe as grid
from experiments.closure_ledger import loaded_shapes_probe as probe
from experiments.closure_ledger import loaded_shapes_turn_probe as turn
from experiments.closure_ledger.plot_loaded_space import BLUE, INK, ORANGE, clean, row, up

DOCS = probe.first.HERE.parents[1] / "docs"


@functools.lru_cache(None)
def archive(name: str = "") -> dict:
    """The registered run is the first one with its name. Of the exploratory ones the latest counts"""
    runs = sorted((probe.first.HERE / "runs").glob(f"*_loaded_shapes{name}_probe/probe.json"))
    return json.loads(runs[-1 if name else 0].read_text())


def most(name: str, part: str, key: str = "long") -> float:
    return max(max(x[part]) for x in archive()["done"][key][name].values())


def limit(name: str) -> float:
    """What no real change exceeds. Without waves around the circle the registered factor leaves out the partner part"""
    return max(a + b * (" m0 " in kind) for kind, x in archive()["done"]["long"][name].items()
               for a, b in zip(x["true"], x["partner"]))


def slowest(name: str) -> float:
    return min(x[0] for modes in archive()["done"]["rest"][name]["slow"].values() for x in modes
               if abs(x[1]) <= probe.LIMITS["growing"])


def offer(name: str) -> float:
    return 2 * max(archive()["done"]["rest"][name]["tones"])


def empty(name: str) -> int:
    """Kinds that have no vibration below the reach, so that nothing was followed"""
    return sum(not x["modes"] for x in archive()["done"]["long"][name].values())


def first_table() -> str:
    lines = [row("", "New?", "Factor", "Partner part", "Factor and partner part, at most", "Slowest bump",
                 "Two of them need", "The packet offers", "Kinds with something to follow"),
             "|---|---|" + "---:|" * 7]
    for name in probe.SPACES:
        slow = slowest(name)
        lines.append(row(name, "no" if name in probe.SEEN else "**yes**", up(most(name, "true"), 3),
                         up(most(name, "partner"), 3), up(limit(name), 3), f"{slow:.3f}", f"{2 * slow:.2f}",
                         f"{offer(name):.2f}", f"{10 - empty(name)} of 10"))
    return "\n".join(lines)


def second_table() -> str:
    lines = [row("", "Followed for", "Partner part", "Without the turn", "Full factor", "Without the turn"),
             "|---|" + "---:|" * 5]
    for name, x in archive("_turn")["done"].items():
        lines.append(row(name, f"{len(x['partner'])} T", *(up(max(x[key]), 3) for key in (
            "partner", "clean partner", "full", "clean full"))))
    return "\n".join(lines)


def fast() -> list:
    """Growing changes that all three grids have: the space, the kind, the frequency and the four rates"""
    return [(name, kind, *x) for name, grids in archive("_grid")["done"].items() for kind in grids[0]
            for x in grid.shared([g[kind] for g in grids]) if x[0] > 0]


def third_table() -> str:
    lines = [row("", "Kind", "Frequency", "Registered grid", "8 more points", "22 functions", "8 times the damping"),
             "|---|---|" + "---:|" * 5]
    for name, kind, omega, *rates in fast():
        lines.append(row(name, kind, f"{omega:.1f}", *(f"{x:.3f}" for x in rates)))
    return "\n".join(lines)


def plot(path=DOCS / "loaded_shapes.svg") -> None:
    mpl.rcParams.update({"svg.fonttype": "none", "svg.hashsalt": "loaded-shapes", "font.family": "DejaVu Sans",
                         "font.size": 10, "text.color": INK})
    fig, (a, b) = plt.subplots(1, 2, figsize=(12, 5.8))
    fig.subplots_adjust(left=.075, right=.985, bottom=.10, top=.86, wspace=.16)
    y = np.arange(len(probe.SPACES))[::-1]
    have, need = [offer(x) for x in probe.SPACES], [2 * slowest(x) for x in probe.SPACES]
    a.hlines(y, have, need, color="#c9c9c9", lw=2)
    a.plot(have, y, "o", ms=9, color=ORANGE, mec="white", label="The packet offers at most")
    a.plot(need, y, "D", ms=8, color=BLUE, mec="white", label="Two of the slowest bumps need")
    a.set(xlim=(2.7, 4.2), ylim=(-.7, len(y) + .9))
    clean(a, "The packet is too slow for the bumps", "Frequency", "")
    a.set_yticks(y, [name[0].upper() + name[1:] for name in probe.SPACES])
    a.legend(loc="upper left", ncols=2, frameon=False, labelcolor=INK, columnspacing=1.4, handletextpad=.3)

    done, calm = archive("_turn")["done"], "B, C and K4"
    for name in ("B", "C", "K4", "K5", "K5 again"):
        x = done[name]["clean partner"]
        color, label = (ORANGE, {"K5": "K5", "K5 again": "K5 again, calculated in another way"}[name]) if "K5" in name \
            else (BLUE, calm if name == "B" else None)
        style = dict(color=INK, lw=1, ls=(0, (3, 2))) if "again" in name else dict(color=color, lw=1.8)
        b.plot(np.arange(1, len(x) + 1), x, label=label, alpha=1 if "K5" in name else .8, **style)
    b.set(xlim=(0, turn.LONG), ylim=(0, .15))
    clean(b, "One slow growth is left, on K5", "Time in exchange times T",
          "Part with the opposite frequency, without the uniform turn")
    b.legend(loc="upper left", frameon=False, labelcolor=INK)
    fig.savefig(path, metadata={"Date": None})
    path.write_text("".join(line.rstrip() + "\n" for line in path.read_text().splitlines()))
    plt.close(fig)


if __name__ == "__main__":
    print("\n\n".join([first_table(), second_table(), third_table()]))
    plot()
