"""Plot the #387 local flux and energy diagnostics from archived traces."""
import csv
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
from scipy.integrate import cumulative_trapezoid
from .chase_bridge import OUT


def plot(path=OUT):
    with (path/'flux.csv').open() as f:
        rows=list(csv.DictReader(f))
    def series(case,key):
        return np.array([float(row[key]) for row in rows if row['case']==case])
    t=series('bridge','t')
    fig,axs=plt.subplots(2,1,figsize=(8.6,6.9),layout='constrained')
    ax=axs[0]
    for case,label,color in [('chase','Prepared chase','#953e18'),('bridge','Retarded bridge','#006c76')]:
        ax.plot(t,series(case,'outward'),label=label,color=color,lw=2)
    ax.axvline(.75,ls=':',c='#555',label='First E front at observer')
    ax.axhline(0,c='#888',lw=.6)
    ax.set(xlim=(.45,1.48),ylabel='Outward power / flash energy',
           title='Wave crossing the sphere around M')
    ax.legend(fontsize=8,ncol=2)
    ax=axs[1]
    for case,style,color in [('bridge','-','#006c76'),('reflector','--','#953e18')]:
        ax.plot(t,1000*cumulative_trapezoid(series(case,'forward_interference'),t,initial=0),
                style,color=color,label=f'{case.capitalize()}: forward interference')
    ax.plot(t,1000*cumulative_trapezoid(series('bridge','remote_power'),t,initial=0),
            color='#5f4590',label='Bridge: far-terminal receipt')
    ax.set(xlim=(.8,2.3),ylabel='Integrated energy / flash energy (×1000)',
           title='Interference and far-terminal energy')
    ax.legend(fontsize=8)
    for ax in axs:
        ax.set_xlabel('Conformal time since E emitted')
        ax.spines[['right','top']].set_visible(False)
        ax.grid(alpha=.18)
    with mpl.rc_context({'svg.hashsalt':'chase-bridge'}):
        fig.savefig(path/'flux.svg',metadata={'Date':None})
    plt.close(fig)


if __name__=='__main__':
    plot()
