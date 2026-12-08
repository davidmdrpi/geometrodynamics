"""Spacetime diagram of the crossed control, in angular distance from its emitter."""
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np

from .two_pair_identity import OUT, PI, SLICES, distance, evolve, initial_frames, scale


def plot(out=OUT):
    paths={m.pair+("+" if m.charge>0 else "−"): evolve(m,2e-13)
           for m in initial_frames("crossed")}
    pole=paths["A+"](PI/3)[:4]
    time=SLICES/PI
    fig,(top,ax)=plt.subplots(2,1,figsize=(9,6.4),sharex=True,
                              gridspec_kw={"height_ratios":[1,3]},layout="constrained")
    top.plot(time,scale(SLICES),color="#393745",lw=2)
    top.set_ylabel("Scale factor")
    top.set_title("Two conjugate pairs across cosmological turnaround",loc="left",weight="bold")
    for panel in (top,ax):
        panel.axvspan(time[0],1,color="#d7eaf6",alpha=.35)
        panel.axvspan(1,time[-1],color="#f5e5d0",alpha=.35)
        panel.axvline(1,color="#777",lw=1)
        panel.spines[['right','top']].set_visible(False)
    top.text(.48,1.83,"Expansion",ha="center")
    top.text(1.53,1.83,"Contraction",ha="center")
    for name,path in paths.items():
        ax.plot(time,distance(path(SLICES).T[:,:4],pole)/PI,
                color="#126373" if name[0]=="A" else "#9c401d",
                ls="-" if name[1]=="+" else "--",label=name,lw=2)
    for launch,label,end in ((1/3,"A+","B−"),(2/3,"B+","A−")):
        ax.plot([launch,launch+1],[0,1],color="#45404f",ls=":",lw=2)
        for x,y,n in ((launch,0,label),(launch+1,1,end)):
            ax.scatter(x,y,c="#45404f",s=22,zorder=5)
            ax.annotate(n,(x,y),xytext=(0,7 if y==1 else -17),
                        textcoords="offset points",ha="center",fontsize=9)
    ax.set(ylabel="Angular distance from flash origin / π",xlabel="Conformal time η / π",
           ylim=(-.085,1.085),xlim=(time[0],time[-1]))
    ax.set_yticks([0,.25,.5,.75,1])
    ax.legend(ncol=4,loc="upper left",fontsize=9,frameon=True)
    with mpl.rc_context({"svg.hashsalt":"two-pair-identity"}):
        fig.savefig(out/"two_pairs.svg",metadata={"Date":None})
    plt.close(fig)


if __name__=="__main__":
    plot()
