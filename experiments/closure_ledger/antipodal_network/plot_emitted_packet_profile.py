"""Space-time map of B's actual positive angular field on the strip."""
import matplotlib.pyplot as plt
from matplotlib.colors import PowerNorm
import numpy as np


def plot(out, density, centers, diag):
    t,b = centers.T
    fig,ax = plt.subplots(figsize=(8,4.6))
    image = ax.pcolormesh(t,2*np.pi*np.arange(-128,128)/256,density.T,shading="auto",
                          norm=PowerNorm(.5,vmin=0),cmap="magma",rasterized=True)
    ax.axhspan(-.08,.08,color="#53f7ef",alpha=.22,label="A aperture (angular span)")
    ax.axhline(0,color="#53f7ef",lw=.8)
    b = b.copy()
    b[np.r_[False,abs(np.diff(b))>np.pi]] = np.nan
    ax.plot(t,b,color="white",ls="--",lw=1.2,label="B")
    for name,style in (("reflection",":"),("reunion","-.")):
        ax.axvline(diag[name]["eta"],color="#c9dbff",ls=style,lw=1)
    ax.set(xlabel="Conformal time",ylabel="Signed angle from A (rad)",
           title=f"Field emitted by B on contraction, source coupling {diag['g']}")
    ax.legend(loc="upper right",fontsize=8,facecolor="#4d4654",labelcolor="white")
    fig.colorbar(image,ax=ax,label="Positive-mode action / initial action / rad")
    fig.tight_layout()
    with plt.rc_context({"svg.hashsalt":"emitted-packet-profile","svg.fonttype":"none"}):
        fig.savefig(out/f"g{diag['g']}_profile.svg",metadata={"Date":None},dpi=100)
    plt.close(fig)
