"""Draw the scientific figures from fixed-time observations and compact reference records."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
from spin_illustrations import encoded_reversal, flip_pair, physical_reversal, ring_plate

INK="#222e49"
BLUE="#30648d"
TEAL="#007f7a"
AMBER="#eeac62"
PAPER="#ffffff"
GRAY="#78808a"


def base():
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.labelcolor":INK,
        "text.color":INK,"axes.edgecolor":"#838a91","xtick.color":INK,"ytick.color":INK,
        "axes.spines.right":False,"axes.spines.top":False,"axes.titlelocation":"left",
        "axes.titlesize":11,"legend.frameon":False,"savefig.facecolor":PAPER})


def save(fig,out,name):
    fig.savefig(out/name,dpi=180,bbox_inches="tight",pad_inches=.12)
    plt.close(fig)


def draw(data,out):
    base()
    out.mkdir(parents=True,exist_ok=False)
    with (data/"relaxation.csv").open() as f:
        rows=list(csv.DictReader(f))
    def curve(group,key):
        return np.array([float(r[key]) for r in rows if r["group"]==group])
    with np.load(data/"space_time.npz") as f:
        times,aligned=f["times"],f["space_aligned"]
        save(ring_plate(times,aligned),out,"spin-rings.png")
        before,after=flip_pair(times,aligned)
        save(physical_reversal(before,after),out,"single-spin-reversal.png")
        save(encoded_reversal(before,after),out,"paired-spin.png")
        fig,axes=plt.subplots(2,1,figsize=(8.5,4.4),sharex=True,layout="constrained")
        for ax,g,label in zip(axes,("space_aligned","space_pattern"),("Initially aligned","Alternating four-spin domains")):
            s=f[g]
            t=f["times"]
            dt=t[1]-t[0]
            ax.imshow(s.T,origin="lower",interpolation="nearest",aspect="auto",cmap=ListedColormap([INK,AMBER]),
                      vmin=-1,vmax=1,extent=(-dt/2,t[-1]+dt/2,-.5,s.shape[1]-.5))
            ax.set(xlim=(0,t[-1]),ylabel="Spin position",yticks=[0,31,63],title=label)
        axes[1].set(xlabel=r"Model time, $\alpha t$",xticks=np.arange(0,17,2))
        axes[0].legend(handles=[Patch(color=AMBER,label="+1"),Patch(color=INK,label="−1")],
            loc="lower right",bbox_to_anchor=(1,1.005),ncol=2,borderaxespad=0)
        save(fig,out,"spin-histories.png")
    fig,(ax,bx)=plt.subplots(1,2,figsize=(8.8,3.3),gridspec_kw={"width_ratios":[1.25,1]},layout="constrained")
    u=np.linspace(0,16,300)
    exact=np.exp(-(1-np.tanh(1))*u)
    ax.plot(u,exact,color=INK,lw=2,label="Exact")
    bx.axhline(0,color=GRAY,lw=1)
    for g,c,marker in (("ring64",TEAL,"o"),("ring256","#bc542c","s")):
        t=curve(g,"time")
        m=curve(g,"m")
        se=curve(g,"m_se")
        ax.plot(t[::2],m[::2],marker,ms=4,mfc="none",mec=c,label="N = "+g[4:])
        bx.errorbar(t[1::2],(m-curve(g,"m_exact"))[1::2],yerr=1.96*se[1::2],
                    color=c,lw=.9,marker=marker,ms=2.8,capsize=1.8,linestyle="none",
                    alpha=.85)
    ax.set(title="Loss of magnetization",ylabel=r"$\langle m\rangle$",ylim=(-.035,1.04))
    bx.set(title="Deviation from the exact curve",ylabel=r"$\langle m\rangle_{\rm sim}-\langle m\rangle_{\rm exact}$")
    for a in (ax,bx):
        a.set(xlabel=r"Model time, $\alpha t$",xticks=[0,4,8,12,16])
        a.grid(axis="y",alpha=.17)
    ax.legend()
    save(fig,out,"magnetization.png")

    fig,(ax,bx)=plt.subplots(1,2,figsize=(8.8,3.3),layout="constrained")
    t=curve("fourier","time")
    m=curve("fourier","mode")
    se=curve("fourier","mode_se")
    ax.plot(u,np.exp(-(1-np.tanh(1)*np.cos(np.pi/4))*u),color=INK,label="Exact mode")
    ax.errorbar(t[::2],m[::2],yerr=1.96*se[::2],color=TEAL,marker="o",mfc="white",ms=3.6,
                linestyle="none",capsize=2,label="NanoKMC")
    ax.axhline(0,color=GRAY,lw=.6)
    ax.set(title="Decay of an eight-site pattern",xlabel=r"Model time, $\alpha t$",ylabel="Normalized mode amplitude",
           xticks=[0,4,8,12,16])
    ax.legend()
    dist=json.loads((data/"binomial.json").read_text())[0]
    x=np.arange(len(dist["counts"]))
    obs=np.array(dist["counts"])
    bx.bar(x,obs/obs.sum(),width=.82,color=AMBER,label="NanoKMC")
    bx.plot(x,dist["pmf"],color=INK,marker=".",ms=3,label="Exact binomial")
    bx.set(title="Independent spins",xlabel="Number of negative spins",ylabel="Probability",xlim=(5,36))
    bx.legend()
    save(fig,out,"mode-and-fluctuations.png")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    draw(a.data,a.out)
