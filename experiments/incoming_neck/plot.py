"""Recompute the two finely resolved, viscosity-stabilized traces."""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .probe import FIRST, Launch, simulate


def plot(z):
    mpl.rcParams.update({'svg.fonttype': 'none', 'svg.hashsalt': 'incoming-shell',
                         'font.family': 'DejaVu Sans', 'text.color': '#192f44',
                         'xtick.color': '#456176', 'ytick.color': '#456176'})
    fig, axes = plt.subplots(2, 2, figsize=(10, 5.8), sharex=True, sharey='row',
                             height_ratios=[1.5, 1])
    fig.subplots_adjust(left=.098, right=.965, bottom=.115, top=.76, hspace=.19, wspace=.09)
    fig.text(.042, .925, 'Both phases open the neck at first', size=18, weight='bold')
    fig.text(.042, .864, 'Log radius change from launch, in millionths', size=11)
    green, red = '#007b72', '#c44220'
    for col, data in enumerate((z[:, :161], z[:, -161:])):
        top, bottom = axes[:, col]
        top.set_title(['First encounter', 'One null circuit later'][col], pad=10, weight='bold')
        for ax in (top, bottom):
            ax.spines[:].set_visible(False)
            ax.tick_params(length=0, pad=5)
            ax.axvspan(.30, .75, color='#edf3f7')
            ax.grid(axis='y', color='#dae2e7')
            ax.axhline(0, color='#758b98', lw=1.)
            ax.set(xlim=(0., .8), xticks=np.arange(5)*.2)
        plus, minus = data[:, :, 1]*1e6
        top.plot(FIRST, minus, color=red, lw=2.8, label='− phase')
        top.plot(FIRST, plus, color=green, lw=2., ls='--', label='+ phase')
        bottom.plot(FIRST, plus-minus, color='#3a4788', lw=2.2)
        bottom.set_xlabel(['Conformal time t', 'Conformal time t − 2X'][col], labelpad=8)
    axes[0, 0].set_ylabel('Total change', labelpad=10)
    axes[1, 0].set_ylabel('Difference (+ minus −)', labelpad=10)
    axes[0, 0].legend(loc='lower left', ncol=2, frameon=False)
    fig.text(.639, .864, 'Shading marks the sign test', size=11, color='#456176')
    path = Path(__file__).resolve().parents[2]/'docs'/'incoming_neck.svg'
    fig.savefig(path, metadata={'Date': None})
    path.write_text(''.join(line.rstrip()+'\n' for line in path.read_text().splitlines()))
    plt.close(fig)


if __name__ == '__main__':
    plot(simulate(Launch(), 192, 8, 20, False, True))
