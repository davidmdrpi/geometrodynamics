"""Plot the initial split and the reversal in the explicit closed example."""
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .witness import PARAMS, background, closed_slice, evolve


def main():
    p = background()
    f = closed_slice(0., **PARAMS)['tip_fraction']
    t = np.linspace(0., .02, 321)
    motions = [evolve(p, 48, f, sign, t)['samples'] for sign in (-1, 1)]
    y = np.array([[s['log_tip'] for s in rows] for rows in motions])*1e6
    mpl.rcParams.update({'svg.fonttype': 'none', 'svg.hashsalt': 'closed-flux',
                         'font.family': 'DejaVu Sans', 'text.color': '#132d43',
                         'xtick.color': '#385268', 'ytick.color': '#385268'})
    fig, axes = plt.subplots(1, 2, figsize=(10, 4.25))
    fig.subplots_adjust(top=.74, left=.073, right=.97, bottom=.18, wspace=.23)
    fig.text(.032, .91, 'The same initial stress gives two directions of motion',
             weight='bold', size=16)
    fig.text(.033, .837, 'Change in log neck radius, in millionths     /     Explicit closed slice, 48 modes',
             color='#476277', size=11)
    green, red = '#007a72', '#b44120'
    for ax in axes:
        ax.spines[:].set_visible(False)
        ax.tick_params(length=0, pad=6)
        ax.grid(axis='y', color='#dce5ea')
        ax.axhline(0, color='#73879a', lw=1.1)
        ax.set_xlabel('Conformal time', color='#385268', labelpad=8)
    left, right = axes
    left.set(xlim=(0., .01), ylim=(-46, 20), xticks=[0., .0025, .005, .0075, .01])
    left.plot(t, y[0], lw=2.6, color=green)
    left.plot(t, y[1], lw=2.6, color=red)
    left.text(.0031, 10, 'Negative Π', color=green, weight='bold')
    left.text(.0031, -24, 'Positive Π', color=red, weight='bold')
    right.set(xlim=(0., .02), ylim=(-1, 25), xticks=[0., .005, .01, .015, .02])
    right.plot(t, y[0], lw=2.6, color=green)
    i = np.argmax(y[0])
    right.plot(t[i], y[0, i], 'o', color=green, ms=6)
    right.text(.0003, 22.5, 'The opening reverses', color=green, weight='bold')
    right.text(.002, 14, 'Negative Π', color=green)
    path = Path(__file__).resolve().parents[2]/'docs'/'flux_activation.svg'
    fig.savefig(path, metadata={'Date': None})
    path.write_text(''.join(line.rstrip()+'\n' for line in path.read_text().splitlines()))
    plt.close(fig)


if __name__ == '__main__':
    main()
