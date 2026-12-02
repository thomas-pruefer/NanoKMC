"""Reproduce E03 illustrations from the compact scientific measurements."""
import argparse
from collections import Counter
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Line3DCollection
import numpy as np

HERE=Path(__file__).resolve().parent
COL={"A":"#526a83","B":"#be511f","V":"#086e69"}
INK="#263b46"


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as src:
        return list(csv.DictReader(src))


def save(fig,out,name):
    fig.savefig(out/name,dpi=190,facecolor="white",format="webp",pil_kwargs={"method":6,"quality":94})
    plt.close(fig)


def clean(ax):
    ax.spines[["top","right"]].set_visible(False)
    ax.grid(axis="y",c="#d9e3e3",lw=.6,zorder=0)


def opening(ref,out):
    dat=rows(ref/"paths.csv")
    xyz=lambda prefix:np.array([[float(r[prefix+k]) for k in "xyz"] for r in dat])
    v,b=xyz("v"),xyz("b")
    fig=plt.figure(figsize=(10.2,4.35),layout="constrained")
    left=fig.add_subplot(121,projection="3d",proj_type="ortho")
    count=Counter(tuple(sorted((tuple(i),tuple(j)))) for i,j in zip(v[:-1],v[1:]))
    segs=list(count)
    left.add_collection3d(Line3DCollection(np.array(segs),colors=COL["V"],alpha=.76,
                                         linewidths=[1+.62*np.sqrt(count[edge]) for edge in segs]))
    loc=np.unique(v,axis=0)
    left.scatter(*loc.T,s=8,c=COL["V"],depthshade=False)
    left.plot(*b.T,c=COL["B"],lw=4,zorder=7)
    left.scatter(*np.unique(b,axis=0).T,c=COL["B"],s=40,depthshade=False)
    left.scatter(*v[0],s=72,marker="o",facecolors="white",edgecolors=INK,depthshade=False)
    left.scatter(*v[-1],s=75,marker="X",c=INK,depthshade=False)
    left.auto_scale_xyz(v[:,0],v[:,1],v[:,2])
    left.set_box_aspect(np.maximum(np.ptp(v,axis=0),.5))
    left.view_init(elev=23,azim=-47)
    left.set(xlabel="$x/a$",ylabel="$y/a$",zlabel="$z/a$")
    left.tick_params(labelsize=8)
    for ax in (left.xaxis,left.yaxis,left.zaxis):
        ax.set_pane_color((.96,.98,.98,1))
    left.set_title("Unwrapped FCC paths",loc="left",weight="semibold")
    right=fig.add_subplot(122)
    for pos,k,tag in [(v,"V","Vacancy"),(b,"B","Tagged B atom")]:
        right.step(np.arange(len(pos)),np.sum((pos-pos[0])**2,axis=1),where="post",c=COL[k],lw=1.8,label=tag)
    right.set(xlabel="Successful vacancy hops",ylabel=r"Squared displacement  $|\Delta r|^2/a^2$",xlim=(0,len(v)-1))
    right.set_title("Distance from the starting site",loc="left",weight="semibold")
    clean(right)
    right.legend(frameon=False,loc="upper left")
    save(fig,out,"vacancy_paths.webp")


def shell(ref,out):
    dat=rows(ref/"shell.csv")
    coords=np.array([[float(r[k]) for k in "xyz"] for r in dat])
    labels=np.array([r["species"] for r in dat])
    mid=np.flatnonzero(labels=="V")[0]
    partner=next(i for i,r in enumerate(dat) if r["exchanges"]=="1")
    alt=labels.copy()
    alt[mid],alt[partner]=labels[partner],labels[mid]
    # Axis rotation is the same in both panels. Depth-sort the actual cuboctahedron.
    theta,phi=np.radians(26),np.radians(18)
    ux=np.array([np.cos(theta),np.sin(theta),0])
    uy=np.array([-np.sin(theta)*np.sin(phi),np.cos(theta)*np.sin(phi),np.cos(phi)])
    xx,yy,z=coords@ux,coords@uy,coords@np.cross(ux,uy)
    fig,axes=plt.subplots(1,2,figsize=(7.9,3.0))
    fig.subplots_adjust(left=.025,right=.975,bottom=.18,top=.88,wspace=.02)
    for ax,l,title in zip(axes,(labels,alt),("Before the hop","After the hop")):
        for i in range(len(dat)):
            for j in range(i):
                if mid not in (i,j) and np.isclose(np.sum((coords[i]-coords[j])**2),.5):
                    ax.plot(xx[[i,j]],yy[[i,j]],color="#c5d0d5",lw=1)
        ax.plot(xx[[mid,partner]],yy[[mid,partner]],c=COL["B"],lw=2.8)
        for i in np.argsort(z):
            ax.scatter(xx[i],yy[i],s=155 if i in (mid,partner) else 82,
                       c="white" if l[i]=="V" else COL[l[i]],
                       edgecolors=COL["V"] if l[i]=="V" else "white",linewidth=2,zorder=3+z[i])
        ax.set_aspect("equal")
        ax.set(xlim=(-.88,.88),ylim=(-.81,.81))
        ax.axis("off")
        ax.set_title(title,fontsize=12,weight="semibold")
    leg=[Line2D([],[],ls="",marker="o",mec=COL[k],mfc="white" if k=="V" else COL[k],label=tag)
         for k,tag in zip("ABV",("A","B","Vacancy"))]
    fig.legend(handles=leg,loc="lower center",ncol=3,frameon=False)
    save(fig,out,"exchange.webp")


def factors(ref,out):
    dat=rows(ref/"factors.csv")
    orig=rows(HERE/"fig7_readings.csv")
    fig,axes=plt.subplots(1,2,figsize=(10.1,4.3),sharey=True)
    fig.subplots_adjust(left=.075,right=.98,bottom=.25,top=.88,wspace=.10)
    for ax,rho in zip(axes,(10,100)):
        for sp in "ABV":
            pts=[r for r in orig if r["species"]==sp and int(r["ratio"])==rho]
            ax.scatter([float(r["x_B"]) for r in pts],[float(r["factor"]) for r in pts],
                       marker="s",s=25,facecolors="none",edgecolors=COL[sp],linewidth=.85,zorder=2)
            pts=sorted([r for r in dat if r["species"]==sp and r["factor"] and r["window"]=="1024"
                  and r["split"]=="all" and (r["group"].startswith(f"r{rho}_") or r["group"] in ("pureA","pureB"))],
                      key=lambda q:float(q["x_B"]))
            ax.errorbar([float(q["x_B"]) for q in pts],[float(q["factor"]) for q in pts],
                        yerr=[float(q["replica_se"]) for q in pts],color=COL[sp],fmt="-o",markersize=4,lw=1.5,capsize=2)
        ax.set(xlim=(-.02,1.02),ylim=(-.045,1.12),xlabel=r"B fraction of all sites  $x_B$")
        ax.set_title(rf"$w_B/w_A={rho}$",fontsize=13,weight="semibold")
        clean(ax)
    axes[0].set_ylabel("Correlation factor")
    leg=[Line2D([],[],color=COL[k],lw=2.4,label=name) for k,name in zip("ABV",("A tracer","B tracer","Vacancy"))]
    leg.extend([Line2D([],[],color=INK,marker="o",label="NanoKMC ± 1 SE",lw=1.2),
                Line2D([],[],ls="",mec=INK,mfc="none",marker="s",label="Published Fig. 7")])
    fig.legend(handles=leg,ncol=5,frameon=False,loc="lower center",fontsize=9)
    save(fig,out,"correlation_factors.webp")


def convergence(ref,longref,out):
    dat=rows(ref/"factors.csv")
    ext=rows(longref/"factors.csv")
    orig=rows(HERE/"fig7_readings.csv")
    fig,axes=plt.subplots(1,2,figsize=(9.4,3.75),layout="constrained")
    for ax,sp in zip(axes,"AB"):
        for table,group,style,marker,tag in [(dat,"r100_B200","--","o","Composition sweep"),
                                             (ext,"long_B200","-","D","Long trajectories")]:
            pts=[r for r in table if r["group"]==group and r["species"]==sp and r["split"]=="all"]
            ax.errorbar([int(r["window"]) for r in pts],[float(r["factor"]) for r in pts],
                        yerr=[float(r["replica_se"]) for r in pts],c=COL[sp],ls=style,marker=marker,
                        markersize=4,lw=1.3,fillstyle="none" if style=="--" else "full",capsize=2,label=tag)
        guide=min([r for r in orig if r["ratio"]=="100" and r["species"]==sp],key=lambda q:abs(float(q["x_B"])-.4))
        ax.axhline(float(guide["factor"]),ls=":",color=INK,label="Published marker")
        ax.set(xscale="log",xlabel="Successful hops per window",ylabel="Correlation factor")
        ax.set_title(f"{sp} tracer",loc="left",weight="semibold")
        clean(ax)
    axes[1].legend(frameon=False,fontsize=8)
    save(fig,out,"measurement_window.webp")


def render(ref,longref,out):
    out.mkdir(parents=True,exist_ok=False)
    plt.rcParams.update({"font.family":"DejaVu Sans","text.color":INK,"axes.labelcolor":INK,
        "xtick.color":INK,"ytick.color":INK,"axes.edgecolor":"#9faeb5","font.size":10})
    opening(ref,out)
    shell(ref,out)
    factors(ref,out)
    convergence(ref,longref,out)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,default=HERE/"reference/main")
    p.add_argument("--long-data",type=Path,default=HERE/"reference/long")
    p.add_argument("--output",type=Path,required=True)
    a=p.parse_args()
    render(a.data,a.long_data,a.output)
