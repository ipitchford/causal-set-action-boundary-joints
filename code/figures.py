"""Recreate the four spacetime regions shown in Figure 1."""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

def main():
    u = np.linspace(0,1,401)
    shapes = [
        ("Null diamond",np.zeros_like(u),np.ones_like(u),"#286B70"),
        ("Finite-angle lens",1-u-.8*u*(1-u),1-u+.8*u*(1-u),"#804D79"),
        ("Tangential lens",1-u,1-u+6*(u*(1-u))**2,"#AC662E"),
        ("Timelike strip",.35*u, .55+.4*u+.12*u*u,"#476640")]
    fig,axes=plt.subplots(1,4,figsize=(8.4,2.1))
    for ax,(label,lo,hi,col) in zip(axes,shapes):
        # Null coordinates: map to a common physical space/time aspect ratio.
        us = np.r_[u, u[::-1], u[0]]
        vs = np.r_[lo,hi[::-1],lo[0]]
        x,t=(us-vs)/np.sqrt(2),(us+vs)/np.sqrt(2)
        ax.fill(x,t,color=col,alpha=.16)
        ax.plot(x,t,color=col,lw=2)
        ax.set_aspect("equal")
        ax.set_title(label,fontsize=10)
        ax.set_xlim(x.min()-.15,x.max()+.15)
        ax.set_ylim((t.min()+t.max())/2-.83,(t.min()+t.max())/2+.83)
        ax.axis("off")
    fig.subplots_adjust(left=.03,right=.99,bottom=.075,top=.78,wspace=.08)
    fig.text(.018,.49,"Future",ha="center",va="center",rotation=90,fontsize=8,color="#474747")
    plt.savefig(Path(__file__).resolve().parents[1]/"boundaries.pdf",bbox_inches="tight")
if __name__=="__main__":
    main()
