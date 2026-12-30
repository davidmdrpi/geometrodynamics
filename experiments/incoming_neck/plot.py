"""Show the compensation choice and the even return at 192 modes."""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .controls import return_pair, metric_pair
from .probe import FIRST, GRIDS, simulate


def plot(magnetic, metric, even):
    mpl.rcParams.update({'svg.fonttype': 'none', 'svg.hashsalt': 'incoming-shell',
                         'font.family': 'DejaVu Sans', 'text.color': '#192f44',
                         'xtick.color': '#456176', 'ytick.color': '#456176'})
    fig, axes = plt.subplots(2, 3, figsize=(12, 6), sharex=True, height_ratios=[1.6, 1])
    fig.subplots_adjust(left=.072, right=.967, bottom=.11, top=.755, hspace=.2, wspace=.21)
    fig.text(.036, .925, 'The launch changes the direction of neck motion', size=18, weight='bold')
    fig.text(.036, .864, 'Log radius change in millionths   /   Top scales differ   /   Shaded sign test', size=11)
    titles = ['Field adjustment', 'Metric adjustment', 'Field return, mean over ±k']
    green, red = '#007b72', '#c44220'
    for col, data in enumerate((magnetic, metric, even)):
        top, bottom = axes[:, col]
        top.set_title(titles[col], pad=10, weight='bold')
        for ax in (top, bottom):
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0, pad=5)
            ax.axvspan(.30, .75, color='#edf3f7')
            ax.grid(axis='y', color='#dae2e7')
            ax.axhline(0, color='#758b98', lw=1.)
            ax.set(xlim=(0., .8), xticks=np.arange(5)*.2)
        plus, minus = data*1e6
        top.plot(FIRST, minus, color=red, lw=2.8, label='− phase')
        top.plot(FIRST, plus, color=green, lw=2., ls='--', label='+ phase')
        bottom.plot(FIRST, plus-minus, color='#3a4788', lw=2.2)
        bottom.set(ylim=(-3.5, 1.), yticks=[-3, -2, -1, 0, 1])
        bottom.set_xlabel('Time t − 2X' if col == 2 else 'Time t', labelpad=8)
    axes[0, 0].set_ylabel('Change from launch', labelpad=10)
    axes[1, 0].set_ylabel('Difference (+ minus −)', labelpad=10)
    fig.legend(*axes[0, 0].get_legend_handles_labels(), loc='upper right',
               bbox_to_anchor=(.97, .918), ncol=2, frameon=False)
    path = Path(__file__).resolve().parents[2]/'docs'/'incoming_neck.svg'
    fig.savefig(path, metadata={'Date': None})
    path.write_text(''.join(line.rstrip()+'\n' for line in path.read_text().splitlines()))
    plt.close(fig)


if __name__ == '__main__':
    _, magnetic, even = return_pair(*GRIDS[-1], simulate)
    _, metric = metric_pair(.004, True, simulate)
    plot(magnetic, metric, even)
