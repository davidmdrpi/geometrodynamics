"""Rest-frame throughput of a passing candidate and the response of its internal line."""
import json

import matplotlib.pyplot as plt
import numpy as np

from .curvature_barrier import OUT, load, scattering


def plot(out=OUT):
    result = json.loads((out/"result.json").read_text())
    b = result["scan"][3]["radius"]
    line = result["proper_high"]
    freq = np.unique(np.r_[np.geomspace(80,10000,350),np.linspace(.95*line,1.05*line,101)])
    r,t = scattering(freq*b)
    _,through,storage = load(r,t,freq,line,b)
    fig,(ax,res) = plt.subplots(1,2,figsize=(8.5,3.4))
    ax.semilogx(freq,abs(t)**2,color="#126976",label="Bare transmission")
    ax.semilogx(freq,abs(r)**2,color="#ac5126",label="Bare reflection")
    for f in (result["proper_low"],line):
        ax.axvline(f,color=".5",ls=":",lw=1)
    ax.set(xlabel="Mouth-frame frequency",ylabel="Fraction of incident flux",ylim=(-.03,1.06))
    ax.legend(fontsize=8)
    select = abs(freq/line-1)<=.05
    res.plot(freq[select]/line,storage[select],label="Stored energy / reference",color="#603988")
    res.plot(freq[select]/line,abs(through[select])**2,label="Loaded transmission",color="#126976")
    res.set(xlabel="Frequency / internal frequency",ylim=(-.03,1.08))
    res.legend(fontsize=7)
    for panel in (ax,res):
        panel.grid(alpha=.2)
    fig.tight_layout()
    with plt.rc_context({"svg.hashsalt":"ellis-port","svg.fonttype":"none"}):
        fig.savefig(out/"filter.svg",metadata={"Date":None})
    plt.close(fig)


if __name__=="__main__":
    plot()
