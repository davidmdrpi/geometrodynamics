"""Plot the resolved primary action and recoil histories from the numerical archive."""
import json

import matplotlib.pyplot as plt
import numpy as np

from .resonant_strip_mouth import OUT


def plot(out=OUT):
    rows = np.genfromtxt(out/"primary.csv",delimiter=",",names=True)
    results = json.loads((out/"result.json").read_text())
    d = max((v for k,v in results.items() if k.startswith("primary_")),key=lambda v:v["steps"])
    t = rows["eta"]
    fig,(ax,pk) = plt.subplots(2,1,sharex=True,figsize=(8,5.5))
    ax.plot(t,1-rows["B_action_fraction"],label="Released by B")
    ax.plot(t,rows["plus_fraction"],label="Positive angular modes")
    ax.plot(t,rows["minus_fraction"],label="Negative angular modes")
    ax.set_ylabel("Fraction of initial action")
    ax.legend(fontsize=8,loc="upper left")
    pk.plot(t,rows["B_kick"],color="#663d87",label="B impulse")
    pk.axhline(-.025,color="#97432a",ls="--",label="#391 target")
    pk.axhline(0,color="0.6",lw=.7)
    pk.set_ylabel("Signed angular impulse")
    pk.set_xlabel("Conformal time on contraction")
    pk.legend(fontsize=8,loc="lower left")
    for panel in (ax,pk):
        panel.axvline(d["reference_event"],color="0.4",ls=":",lw=1)
        panel.axvline(d["at_evolved_reunion"]["eta"],color="0.4",ls="-.",lw=1)
        panel.grid(alpha=.15)
    fig.tight_layout()
    with plt.rc_context({"svg.hashsalt":"resonant-strip-mouth","svg.fonttype":"none"}):
        fig.savefig(out/"exchange.svg",metadata={"Date":None})
    plt.close(fig)


if __name__=="__main__":
    plot()
