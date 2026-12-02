"""Draw the channel and scientific comparisons from the compact E07 data."""
import csv
import json
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import to_rgb
from matplotlib.patches import Circle
import numpy as np
from analysis import theory

INK="#253847"
BATH="#7993a1"
TRACER="#c04b32"
LEFT="#16857d"
RIGHT="#6f63a2"
COLORS={.25:"#227d86",.5:"#c04b32",.75:"#5e599e"}


def load(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def points(table,**keys):
    return [r for r in table if all(str(r[k])==str(v) for k,v in keys.items())]


def numbers(rows,key):
    return np.array([float(r[key]) if r[key]!="" else np.nan for r in rows])


def save(fig,out,name):
    fig.savefig(out/name,dpi=175,bbox_inches="tight",pad_inches=.12)
    plt.close(fig)


def channel(data,out):
    with np.load(data/"channel.npz") as f:
        p,t,n=f["positions"],f["times"],int(f["n"])
    fig,(a,b)=plt.subplots(2,1,figsize=(8.8,4.85),height_ratios=[1,1.25],layout="constrained")
    m=p.shape[1]
    near={0:TRACER,1:RIGHT,m-1:LEFT}
    for y,when in zip([3.65,2.1,.55],[0,8,64]):
        row=p[np.flatnonzero(t==when).item()]
        a.fill_between([-11.6,11.6],y-.48,y+.48,color="#edf2f2")
        a.hlines([y-.48,y+.48],-11.6,11.6,color="#adbdc2",lw=.8)
        a.scatter(np.arange(-11,12),np.full(23,y),s=7,color="#adbcc2")
        for rank,xx in enumerate(row):
            x=(int(xx)+n//2)%n-n//2
            if abs(x)>11: continue
            c=near.get(rank,BATH)
            rgb=np.array(to_rgb(c))
            for f in np.linspace(0,1,16):
                colour=(.71+.27*f)*rgb+.23*f
                a.add_patch(Circle((x-.12*f,y+.13*f),.395*(1-.91*f),
                                   fc=np.clip(colour,0,1),ec="none"))
        a.text(-12.0,y,f"t = {when}",ha="right",va="center",fontsize=9)
    a.set(xlim=(-14.6,11.8),ylim=(-.1,4.29),aspect="equal")
    a.axis("off")
    for j in [-3,-2,-1,0,1,2,3]:
        track=p[:,j]-(n if j<0 else 0)
        c=near.get(j%m,"#aebdc3")
        b.plot(t,track,color=c,lw=2 if j==0 else 1.15,zorder=6 if j==0 else 2)
    b.set(xlabel="Model time",ylabel="Unwrapped position (sites)",xlim=(0,64))
    b.legend(handles=[Line2D([],[],color=LEFT,label="Left neighbour"),
        Line2D([],[],color=TRACER,label="Tracer"),Line2D([],[],color=RIGHT,label="Right neighbour")],
        loc="lower center",bbox_to_anchor=(.5,1.01),ncol=3,fontsize=8)
    save(fig,out,"single-file-channel.png")


def transport(data,out):
    table=load(data/"transport.csv")
    fig,(a,b)=plt.subplots(1,2,figsize=(9,3.7),layout="constrained")
    for rho,c in COLORS.items():
        group=f"N1024_r{int(100*rho)}"
        rows=points(table,group=group,origin="tag")[1:]
        t=numbers(rows,"t")
        a.errorbar(t,numbers(rows,"msd"),yerr=1.96*numbers(rows,"msd_se"),fmt="o",ms=3.1,
                   lw=.8,capsize=1.5,color=c,label=rf"$\rho={rho:.2f}$")
        a.plot(t[t>=16],numbers(rows,"asymptote")[t>=16],color=c,linestyle="--",lw=1.4)
        rows=points(table,group=group,origin="all_origins")[1:]
        y=numbers(rows,"slope")[1:]; err=numbers(rows,"slope_se")[1:]
        mid=np.sqrt(t[:-1]*t[1:])
        b.plot(mid,y,color=c,lw=1.3,marker="o",ms=2.7)
        b.fill_between(mid,y-1.96*err,y+1.96*err,color=c,alpha=.12)
    free=json.loads((data/"validation.json").read_text())
    a.plot(free["free_times"],free["free_variance"],"x",ms=4,c=INK,label="Isolated tracer")
    a.set(xscale="log",yscale="log",xlabel="Model time",ylabel=r"Mean-square displacement (sites$^2$)",
          title="Distance explored")
    a.legend(fontsize=8,loc="upper left")
    for s in [.5,1]:
        b.axhline(s,color="#65737b",linestyle=":",lw=1)
    b.set(xscale="log",xlabel="Model time",ylabel="Local variance exponent",title="Change of scaling")
    save(fig,out,"tracer-transport.png")


def first_profile(data,literature,out):
    rows=load(data/"profile_bins.csv")
    group="N1024_r50"
    fig,(a,b)=plt.subplots(1,2,figsize=(9,3.55),layout="constrained")
    for ax in (a,b):
        ax.axhline(0,color="#b8c2c7",lw=.7)
    for sign in (-1,1):
        vv=sign*np.linspace(.0001,2.4,161)
        a.plot(vv,theory(1,vv*np.sqrt(6000),3000,.5),color=INK,lw=1.5)
    for orig,color in [("tag","#94a7b3"),("all_origins",TRACER)]:
        rr=points(rows,group=group,origin=orig,t=3000.0,order=1)
        if orig=="tag": rr=rr[::2]
        a.errorbar(numbers(rr,"v"),numbers(rr,"cumulant"),yerr=1.96*numbers(rr,"se"),fmt="o",ms=3.4,
                   color=color,mfc="white" if orig=="tag" else color,capsize=1.6,lw=.85,
                   label="Designated tracer" if orig=="tag" else "All particle origins")
    a.set(title="Ahead of and behind the tracer",xlabel=r"Signed distance $r/\sqrt{2t}$",ylabel=r"$C_1$")
    a.legend(fontsize=8)
    for g,c in [(group,TRACER),("N2048_r50",LEFT)]:
        rr=points(rows,group=g,origin="all_origins",t=3000.0,order=1)
        rr=[r for r in rr if float(r["v"])>0]
        if not rr: continue
        b.errorbar(numbers(rr,"v"),numbers(rr,"cumulant")-numbers(rr,"theory"),
                   yerr=1.96*numbers(rr,"se"),fmt="o" if g==group else "s",ms=3,color=c,
                   lw=.8,capsize=2,label=g.split("_")[0].replace("N","N = "))
    rr=points(literature,rho=.5,order=1)
    calc=np.array([theory(1,np.arange(int(r["r0"]),int(r["r1"])+1),3000,.5).mean() for r in rr])
    b.plot(numbers(rr,"v"),numbers(rr,"published_solid")-calc,"x",ms=4,color=INK,label="Published curve")
    b.set(title="Departure from the asymptote",xlabel=r"Forward distance $r/\sqrt{2t}$",ylabel=r"$C_1-\overline{\Phi}_1$")
    b.legend(fontsize=8)
    save(fig,out,"tracer-density.png")


def additional(data,literature,out):
    h=load(data/"distributions.csv")
    fig,ax=plt.subplots(figsize=(7.1,3.0),layout="constrained")
    for t,c in [(1.,"#715d9e"),(64.,LEFT),(3000.,TRACER)]:
        rr=points(h,group="N1024_r50",origin="tag",t=t)
        x=numbers(rr,"x"); mass=numbers(rr,"mass")
        support=np.arange(int(x.min()),int(x.max())+1)
        vals=np.zeros_like(support,dtype=float);vals[(x-support[0]).astype(int)]=mass
        ax.step(support,vals,where="mid",color=c,lw=1.55,label=f"t = {t:g}")
    ax.set(xlabel="Signed tracer displacement (sites)",ylabel="Probability",yscale="linear")
    ax.legend(fontsize=8)
    save(fig,out,"displacements.png")
    rows=load(data/"profile_bins.csv")
    fig,(a,b)=plt.subplots(1,2,figsize=(9,3.45),layout="constrained")
    for ax,k in [(a,2),(b,3)]:
        for rho,c in COLORS.items():
            if k==3 and rho!=.5: continue
            g=f"N1024_r{int(100*rho)}"
            rr=[r for r in points(rows,group=g,origin="all_origins",t=3000.0,order=k) if float(r["v"])>0]
            x=numbers(rr,"v")
            ax.errorbar(x,numbers(rr,"cumulant"),yerr=1.96*numbers(rr,"se"),fmt="o",ms=3,color=c,
                        lw=.8,capsize=1.6,label=rf"$\rho={rho:.2f}$")
            ax.plot(x,numbers(rr,"theory"),color=c,linestyle="--",lw=1.25)
            lit=points(literature,rho=rho,order=k)
            ax.plot(numbers(lit,"v"),numbers(lit,"published_solid"),color=c,alpha=.65,lw=.8)
        ax.axhline(0,color="#aab5ba",lw=.7)
        ax.set(xlabel=r"Forward distance $r/\sqrt{2t}$",ylabel=rf"$C_{k}$",title="Second order" if k==2 else "Third order")
    a.legend(fontsize=8)
    save(fig,out,"higher-orders.png")


def draw(data,out,literature):
    out.mkdir(parents=True,exist_ok=False)
    plt.rcParams.update({"font.family":"DejaVu Sans","font.size":9,"axes.labelcolor":INK,"text.color":INK,
         "axes.spines.right":False,"axes.spines.top":False,"axes.titlelocation":"left","legend.frameon":False})
    lit=load(literature)
    channel(data,out)
    transport(data,out)
    first_profile(data,lit,out)
    additional(data,lit,out)
