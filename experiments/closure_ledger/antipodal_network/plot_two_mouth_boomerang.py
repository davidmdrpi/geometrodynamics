"""Plot the two exterior paths and signed packet momentum from the archived run."""
import csv

import matplotlib.pyplot as plt
import numpy as np

from .two_mouth_boomerang import OUT


def plot(out=OUT):
    with (out/"trajectory.csv").open() as f:
        track = list(csv.DictReader(f))
    with (out/"vertices.csv").open() as f:
        vertices = list(csv.DictReader(f))
    def col(rows, name):
        return np.array([float(row[name]) for row in rows])
    eta = col(vertices,"eta")
    fig, (ax,ray) = plt.subplots(2,1,sharex=True,figsize=(8,5),height_ratios=(2,1))
    for key,name,color in (("chi_A","A","#185c77"),("chi_B","B","#b65231")):
        ax.plot(np.r_[eta[0],col(track,"eta"),eta[-1]]/np.pi,
                np.r_[0,col(track,key.lower()),float(vertices[-1][key])]/np.pi,
                label=name,color=color,lw=2)
        ax.scatter(eta[1:]/np.pi,col(vertices,key)[1:]/np.pi,s=16,color=color)
    ax.set_ylabel("Exterior angle χ / π")
    ax.legend(ncol=2)
    ax.set_yticks([-1,-.5,0,.5,1])
    ray.step(eta/np.pi,col(vertices,"k"),where="post",color="#68438b",lw=2)
    ray.set_ylabel("Packet momentum k")
    ray.set_xlabel("Conformal time η / π")
    for panel in (ax,ray):
        panel.axvline(1,color="0.5",ls="--",lw=1)
        panel.grid(alpha=.15)
    ax.set_title("Conjugate mouths meet at the antipode")
    fig.tight_layout()
    with plt.rc_context({"svg.hashsalt":"two-mouth-boomerang","svg.fonttype":"none"}):
        fig.savefig(out/"cycle.svg",metadata={"Date":None})
    plt.close(fig)


if __name__=="__main__":
    plot()
