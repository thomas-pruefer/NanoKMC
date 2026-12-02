"""Draw all E05 figures from compact scientific records."""
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.colors import ListedColormap
import numpy as np
from analysis import csv_rows
from surface import GRID

INK="#183a42"
TEAL="#007d78"
GOLD="#d2904a"
BLUE="#40719a"
PAPER="#676579"
SUB="#12313b"
PALETTE=[SUB,"#91e2d3","#c38648","#f1bf79","#fff0c4"]
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.2,"text.color":INK,"axes.labelcolor":INK,
            "axes.edgecolor":"#9faeae","xtick.color":INK,"ytick.color":INK,"axes.spines.top":False,
            "axes.spines.right":False,"figure.facecolor":"white"})


def classify(a):
    nn=sum(np.roll(a,shift,axis) for axis in (0,1) for shift in (-1,1))
    return np.where(a,np.minimum(4,nn+1),0)


def opening(data,out):
    fig,axes=plt.subplots(1,4,figsize=(12,3.55))
    with np.load(data/"surfaces.npz") as file:
        for ax,n in zip(axes,(500,1000,2000,3000)):
            arr=file[f"theta{n}"]
            ax.imshow(classify(arr).T,origin="lower",interpolation="nearest",cmap=ListedColormap(PALETTE),
                      vmin=-.5,vmax=4.5)
            ax.set_title(f"{n/100:.0f}% coverage",loc="left",fontsize=13)
            ax.axis("off")
    legend=[Line2D([],[],marker="s",ls="",markeredgewidth=0,color=c,label=s)
            for c,s in zip(PALETTE[1:],("Isolated","1 neighbour","2 neighbours","3–4 neighbours"))]
    fig.legend(handles=legend,loc="lower center",ncol=4,frameon=False)
    fig.subplots_adjust(left=.01,right=.99,top=.9,bottom=.15,wspace=.04)
    fig.savefig(out/"arrival-to-islands.png",dpi=180,bbox_inches="tight",pad_inches=.05)
    plt.close(fig)


def densities(data,out):
    rows=csv_rows(data/"densities.csv")
    paper=csv_rows(data/"figure2a.csv")
    paths=csv_rows(data/"paths.csv")
    fig,axes=plt.subplots(1,2,figsize=(10.7,4.5))
    for ax,observable,colour in zip(axes,("islands","monomers"),(TEAL,"#ae562c")):
        ref=[r for r in paper if r["series"]==observable]
        x=[float(r["R"]) for r in ref]
        y=[float(r["density"]) for r in ref]
        ax.plot(x,y,"^-",markersize=4,lw=1,color=PAPER,mfc="white",label="Published Fig. 2(a)")
        for group,mark,lab in (("primary","o","80 × 80"),("finite","D","120 × 120")):
            rr=[r for r in rows if r["group"]==group and r["observable"]==observable]
            xx=np.array([float(r["R"]) for r in rr])
            yy=np.array([float(r["mean"]) for r in rr])
            err=np.array([[float(r["lo95"]),float(r["hi95"])] for r in rr])
            ax.errorbar(xx,yy,yerr=np.stack([yy-err[:,0],err[:,1]-yy]),fmt=mark+("-" if group=="primary" else ""),
                        lw=1.6,capsize=3,mfc=colour if group=="primary" else "white",color=colour,
                        markersize=6,label=lab)
        rr=[r for r in rows if r["group"]=="published_size" and r["observable"]==observable]
        for j,r in enumerate(rr):
            val=float(r["mean"])
            if val>0:
                ax.scatter(float(r["R"]),val,marker="s",color=BLUE,s=36,label="512 × 512" if j==0 else None,zorder=4)
        ax.set(xscale="log",yscale="log",xlabel="Diffusion-to-deposition ratio, R",
               ylabel="Count per substrate site",title="Islands" if observable=="islands" else "Isolated adatoms",
               xlim=(3.8e4,1.35e7))
        ax.grid(axis="y",which="major",alpha=.22)
    h,l=axes[0].get_legend_handles_labels()
    fig.legend(h,l,ncol=4,loc="lower center",frameon=False)
    fig.subplots_adjust(left=.09,right=.985,wspace=.32,top=.9,bottom=.25)
    fig.savefig(out/"density-scaling.png",dpi=170)
    plt.close(fig)


def witness(data,out):
    report=json.loads((data/"event_study.json").read_bytes())
    pts=set(map(tuple,report["witness"]["occupied"]))
    dst=tuple(report["witness"]["dest"])
    fig,axes=plt.subplots(1,3,figsize=(9,3.2),gridspec_kw={"width_ratios":[1,1,1.65]},layout="constrained")
    for ax,label,sites,pos in ((axes[0],"Before",pts,(0,0)),(axes[1],"After",pts-{(0,0)}|{dst},dst)):
        ax.set_facecolor(SUB)
        for x,y in sites:
            ax.add_patch(Rectangle((x-.46,y-.46),.92,.92,facecolor="#f1bf79",edgecolor="none"))
        ax.add_patch(Rectangle((pos[0]-.43,pos[1]-.43),.86,.86,facecolor="#91e2d3",edgecolor="white",lw=1))
        ax.set(xlim=(-2.5,2.5),ylim=(-2.5,2.5),aspect="equal",xticks=[],yticks=[],title=label)
        for u in (-1.5,-.5,.5,1.5):
            ax.axhline(u,c="#385660",lw=.6)
            ax.axvline(u,c="#385660",lw=.6)
        for spine in ax.spines.values():
            spine.set_visible(False)
    counts=report["counts"]
    m=np.arange(4)
    totals=[sum(v for k,v in counts.items() if k.startswith(f"{i}_")) for i in m]
    ax=axes[2]
    ax.bar(m[:3],totals[:3],color=[TEAL,GOLD,BLUE],width=.63)
    ax.set(yscale="log",xticks=m,xlabel="Neighbours before hopping",ylabel="Accepted hops",title="Departure environments")
    ax.text(3,1,"0",ha="center",va="bottom",fontsize=10)
    ax.set(xlim=(-.6,3.6),ylim=(.8,5e5))
    fig.savefig(out/"detachment.png",dpi=170)
    plt.close(fig)


def stopping(data,out):
    records=csv_rows(data/"paths.csv")
    fig,ax=plt.subplots(figsize=(7.4,3.65),layout="constrained")
    for group,color,mark in (("primary",TEAL,"o"),("finite",GOLD,"D"),("published_size",BLUE,"s")):
        values=[r for r in records if r["group"]==group and r["status"]=="coverage"]
        if not values: continue
        xs=sorted(set(float(r["R"]) for r in values))
        for field,fill in (("monomers",True),("pre_monomers",False)):
            means=[np.mean([int(r[field])/int(r["sites"]) for r in values if float(r["R"])==x]) for x in xs]
            ax.plot(xs,means,marker=mark,color=color,ls="-" if fill else "--",
                    mfc=color if fill else "white",ms=6,lw=1.3,
                    label=f"{values[0]['L']} × {values[0]['L']}" if fill else None)
    ax.set_xscale("log")
    ax.set(xlabel="Diffusion-to-deposition ratio, R",ylabel="Isolated adatoms per site")
    ax.ticklabel_format(axis="y",style="sci",scilimits=(0,0),useMathText=True)
    ax.grid(axis="y",alpha=.22)
    ax.legend(frameon=False,ncol=3,fontsize=9)
    fig.savefig(out/"last-arrival.png",dpi=170)
    plt.close(fig)


def figures(data,out):
    out.mkdir(parents=True,exist_ok=False)
    opening(data,out)
    densities(data,out)
    witness(data,out)
    stopping(data,out)
