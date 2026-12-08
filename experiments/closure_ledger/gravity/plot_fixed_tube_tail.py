"""Plot measured fixed-sphere derivatives and rolling finite-window exponents."""
import json
import numpy as np
from matplotlib import pyplot as plt
from .fixed_tube_tail_analysis import OUT, fit, sphere


def plot():
    fits=json.loads((OUT/'analysis.json').read_text())['fits']
    fig,axes=plt.subplots(2,2,figsize=(10.6,6.2),sharex='col',
                          gridspec_kw={'height_ratios':[1.4,1.]},layout='constrained')
    for col,gap in enumerate((.05,.01)):
        ax,lower=axes[:,col]
        rows=[r for r in fits if r['gap']==gap]
        fine=rows[-1]
        cap,k=fine['cap'],fine['kappa']
        data=sphere(gap,fine['cells'])
        for row in rows:
            tr=sphere(gap,row['cells'])
            v,f=tr[:,0],tr[:,1]
            y=np.full_like(f,np.nan)
            np.log(abs(f),out=y,where=f!=0)
            line,=ax.plot(v,y,lw=1.3 if row is fine else 1,
                          label=f"{row['cells']:,} cells",alpha=.95)
            # Each point is a trailing regression over ten percent of the
            # original checkpoint time; intervals with sign changes are omitted.
            x=np.linspace(.45*cap,v[-1],160)
            slopes=[fit(tr,t-.10*cap,t,k) for t in x]
            lower.plot(x,[s['beta'] if s['beta'] is not None else np.nan for s in slopes],
                       color=line.get_color(),lw=1.4)
        for window, style, label in ((fine['fits'][2], '-.', 'Fit to checkpoint'),
                                      (fine['fits'][-1], '--', 'Fit after checkpoint')):
            if window['alpha'] is None:
                continue
            points = np.array([window['start'], window['end']])
            ax.plot(points, window['intercept'] - window['alpha'] * points,
                    color='black', linestyle=style, lw=1.7, label=label)
        ax.set_ylim(np.log(max(abs(data[:,1])))-16,np.log(max(abs(data[:,1])))+1)
        ax.set_title(('Warm' if col==0 else 'Cold')+f"    κ₋ = {k:.5f}",loc='left',weight='bold')
        ax.legend(fontsize=8,loc='upper right',ncol=2)
        for pane in (ax,lower):
            pane.axvline(cap,color='#666666',ls=':',lw=1)
            pane.grid(color='#dcdcdc',lw=.55)
            pane.set_xlim(0,data[-1,0]*1.01)
        lower.axhline(.5,ls='--',lw=1,color='#7a365c')
        lower.axhline(1.,ls=':',lw=1,color='#7a365c')
        lower.set_ylim(.25,2.75)
        lower.set_yticks([.5,1.,1.5,2.,2.5])
        lower.set_xlabel('Fixed-sphere time  $v_R$')
    axes[0,0].set_ylabel(r'$\ln|\partial_{v_R}\psi|_R$')
    axes[1,0].set_ylabel(r'Trailing fit  $\alpha_{\rm eff}/\kappa_-$')
    fig.suptitle('Scalar decay on the fixed exterior spheres',fontsize=15,weight='bold')
    fig.savefig(OUT/'fixed_sphere_decay.png',dpi=170)
    plt.close(fig)


if __name__=='__main__':
    plot()
