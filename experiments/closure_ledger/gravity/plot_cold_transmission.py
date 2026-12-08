"""Render the matched-cone scalar signals and their registered window slopes."""
import json

import numpy as np
from matplotlib import pyplot as plt

from .cold_transmitted_flux import OUT, WINDOWS
from .cold_transmission_traces import traces

FIELDS = ('sphere', 'ray', 'center')
LABELS = ('Fixed sphere', 'Extraction ray', 'Reflection center')
COLORS = ('#475569', '#b44c12', '#166d74')


def export_curves(path):
    columns = [np.arange(800., 1381., 2.)]
    header = ['v_R']
    for cells in (768, 1536, 3072):
        for field, trace in traces(path, cells).items():
            if columns[0][0] < trace[0, 0] or columns[0][-1] > trace[-1, 0]:
                raise ValueError('plot grid extends beyond computed trace')
            columns.append(np.interp(columns[0], trace[:, 0], trace[:, 1]))
            header.append(f'{field}_{cells}')
    np.savetxt(path/'display_curves.csv', np.column_stack(columns), fmt='%.15g',
               delimiter=',', header=','.join(header))


def plot(path):
    curves = np.genfromtxt(path/'display_curves.csv', names=True, delimiter=',')
    fig, (upper, lower) = plt.subplots(2, 1, figsize=(8.8, 6.5), sharex=True, layout='constrained')
    for cells, style in ((768, ':'), (1536, '--'), (3072, '-')):
        results = json.loads((path/f'summary_{cells}_0.005_1.json').read_text())
        for field, label, color in zip(FIELDS, LABELS, COLORS):
            upper.plot(curves['v_R'], np.abs(curves[f'{field}_{cells}']), style, color=color,
                       lw=1.6 if cells==3072 else 1., label=label if cells==3072 else None)
            for row, (left, right) in zip(results['rates'][field], WINDOWS):
                if row['status']=='ok':
                    lower.plot([left+2, right-2], [row['beta']]*2, style, color=color,
                               lw=2.1 if cells==3072 else 1.)
    marker = results['events'][-1]['v_R']
    for ax in (upper, lower):
        ax.grid(alpha=.22)
        ax.axvline(marker, color='#555555', linestyle='-.', lw=1)
    upper.set_yscale('log')
    upper.set_ylabel('Scalar derivative magnitude')
    upper.legend(ncol=3, fontsize=9)
    from matplotlib.lines import Line2D
    legend_lines = [Line2D([0], [0], color='#414141', linestyle=style, label=label)
                    for style, label in ((':','768'), ('--','1,536'), ('-','3,072'), ('-.','99.9% clock'))]
    lower.legend(handles=legend_lines, ncol=4, fontsize=8, loc='lower left')
    upper.set_title('Cold standing shell on matched ingoing cones', loc='left', weight='bold')
    lower.set_ylabel(r'Window slope $\alpha_{\rm eff}/\kappa_-$')
    lower.set_xlabel(r'Originating sphere time $v_R$')
    lower.axhline(.5, color='#999999', ls=':', lw=1)
    lower.axhline(1, color='#999999', ls=':', lw=1)
    fig.savefig(path/'transmitted_flux.png', dpi=150)
    fig.savefig(path/'transmitted_flux.svg')
    plt.close(fig)


if __name__ == '__main__':
    path = OUT/'extended'
    export_curves(path)
    plot(path)
