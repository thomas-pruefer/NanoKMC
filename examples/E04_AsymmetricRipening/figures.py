"""Draw E04 directly from compact component records and saved minority positions."""
import csv
from itertools import product
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from PIL import Image, ImageDraw
from measure import xyz, radii, OFFSETS
from model import A, probability

SI="#176b88"
OX="#b65426"
INK="#18313e"
GREY="#b8c5c8"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":10.5,"axes.spines.right":False,
                     "axes.spines.top":False,"axes.labelcolor":INK,"text.color":INK,
                     "axes.edgecolor":"#9faeb0","xtick.color":INK,"ytick.color":INK,
                     "figure.facecolor":"white","axes.facecolor":"white"})


def read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


# Orthonormal camera basis. Both views use identical orthographic projection.
CAM=np.array([1.55,-2.5,1.35])
CAM/=np.linalg.norm(CAM)
RIGHT=np.cross([0,0,1.],CAM)
RIGHT/=np.linalg.norm(RIGHT)
UP=np.cross(CAM,RIGHT)
BASIS=np.column_stack((RIGHT,-UP,CAM))


def render_cube(ids,sizes,phase):
    from PIL import ImageColor
    side=20*A
    corners=np.array(list(product([0.,side],repeat=3)))
    projected=(corners-side/2)@BASIS
    pts=(xyz(ids,20)*A/2-side/2)@BASIS
    width,height=1200,1100
    scale=min((width-105)/np.ptp(projected[:,0]),(height-130)/np.ptp(projected[:,1]))
    def screen(p):
        return p[:,:2]*scale+[width/2,height/2-14]
    corners2=screen(projected)
    screenpts=screen(pts)
    canvas=Image.new("RGB",(width,height),"#f3f6f5")
    draw=ImageDraw.Draw(canvas)
    for i in range(8):
        for j in range(i):
            if np.count_nonzero(corners[i]!=corners[j])==1:
                draw.line([tuple(corners2[i]),tuple(corners2[j])],fill="#bac9ca",width=2)
    # A lit sphere is a scientific glyph of fixed radius. Depth-sorted opaque glyphs
    # preserve the ordering of overlapping minority sites in this projection.
    rad=int(round(scale*A/np.sqrt(2)*.49))
    yy,xx=np.mgrid[-rad:rad+1,-rad:rad+1]/rad
    inside=xx*xx+yy*yy<=1
    zz=np.sqrt(np.maximum(0,1-xx*xx-yy*yy))
    light=np.clip(-.43*xx-.55*yy+.71*zz,0,1)
    sprites=[]
    for col in (GREY,SI if phase=="Si" else OX):
        base=np.array(ImageColor.getrgb(col))
        rgb=base[None,None,:]*(.60+.49*light[:,:,None])+37*light[:,:,None]**10
        rgba=np.dstack((rgb.clip(0,255).astype("uint8"),inside.astype("uint8")*255))
        sprites.append(Image.fromarray(rgba))
    for k in np.argsort(pts[:,2]):
        x,y=np.rint(screenpts[k]).astype(int)
        glyph=sprites[int(sizes[k]>=2)]
        canvas.paste(glyph,(x-rad,y-rad),glyph)
    return canvas,scale


def opening(data,out):
    fig,axes=plt.subplots(1,2,figsize=(11.2,5.1))
    with np.load(data/"morphology.npz") as snapshots:
        for ax,phase,title in zip(axes,("Si","oxide"),("Si in oxide","Oxide in Si")):
            key=phase+"_160000"
            img,scale=render_cube(snapshots[key+"_id"],snapshots[key+"_size"],phase)
            ax.imshow(img)
            ax.set_title(title,fontsize=15,loc="left",color=SI if phase=="Si" else OX,pad=7)
            ax.axis("off")
            ax.plot([64,64+2*scale],[1036,1036],color=INK,lw=2.3)
            ax.text(64+scale,1008,"2 nm",ha="center",fontsize=9)
    legend=[Line2D([],[],marker="o",ls="",markeredgewidth=0,color=c,label=s)
            for s,c in (("Monomer",GREY),("Connected Si",SI),("Connected oxide",OX))]
    fig.legend(handles=legend,loc="lower center",ncol=3,frameon=False)
    fig.subplots_adjust(left=.015,right=.985,top=.92,bottom=.092,wspace=.028)
    fig.savefig(out/"morphology.png",dpi=165,bbox_inches="tight",pad_inches=.05)
    plt.close(fig)


def history(data,out):
    rows=[r for r in read(data/"series.csv") if r["cut"]=="2" and r["group"]=="extended"]
    fig,axs=plt.subplots(1,2,figsize=(10.5,3.8),layout="constrained")
    for p,c,label in (("Si_24",SI,"Si in oxide"),("oxide_24",OX,"Oxide in Si")):
        series=[r for r in rows if r["case"]==p]
        t=[int(r["mcs"]) for r in series]
        for ax,field in zip(axs,("mean_nm","matrix_minority_pct")):
            ax.plot(t,[float(r[field]) for r in series],"-o",c=c,ms=4,lw=2,label=label)
    for ax,y in zip(axs,("Mean cluster radius (nm)","Minority in matrix (%)")):
        ax.set_xscale("symlog",linthresh=1)
        ax.set_xticks([0,10,1000,160000],["0","10","1,000","160,000"])
        ax.set_xlabel("Attempted MCS")
        ax.set_ylabel(y)
        ax.grid(axis="y",alpha=.16)
    axs[0].legend(frameon=False,loc="upper left")
    fig.savefig(out/"history.png",dpi=165)
    plt.close(fig)


def distributions(data,out):
    rows=read(data/"cluster_counts.csv")
    fig,axs=plt.subplots(1,2,figsize=(10.5,3.7),layout="constrained")
    for phase,color,label in (("Si_24",SI,"Si in oxide"),("oxide_24",OX,"Oxide in Si")):
        chosen=[r for r in rows if r["group"]=="box" and r["case"]==phase
                and r["mcs"]=="4000" and int(r["sites"])>=2]
        r=radii([int(x["sites"]) for x in chosen])
        count=np.array([int(x["clusters"]) for x in chosen])
        cum=np.cumsum(count)/sum(count)
        for ax,x,lim in zip(axs,(r,r/np.average(r,weights=count)),(.75,1.85)):
            xx=np.r_[0,x,max(lim,x[-1]*1.02)]
            ax.step(xx,np.r_[0,cum,1],where="post",color=color,lw=2.4,label=label)
    for ax,x in zip(axs,("Equivalent radius (nm)","Radius / mean radius")):
        ax.set(xlabel=x,ylabel="Cumulative fraction of clusters",ylim=(-.02,1.04))
        ax.grid(axis="y",alpha=.16)
    axs[0].legend(loc="lower right",frameon=False)
    fig.savefig(out/"radii.png",dpi=165)
    plt.close(fig)


def physics(out):
    fig=plt.figure(figsize=(10.4,4.0),layout="constrained")
    a=fig.add_subplot(121,projection="3d")
    b=fig.add_subplot(122)
    origin=np.zeros(3,dtype=int)
    dest=np.array([1,1,0])
    set1=set(map(tuple,OFFSETS))-{tuple(dest)}
    set2=set(map(tuple,OFFSETS+dest))-{tuple(origin)}
    for center,env in ((origin,set1),(dest,set2)):
        for pt in env:
            a.plot(*np.array([center,pt]).T,color="#aabdbf",linewidth=.9,alpha=.72)
    a.plot(*np.array([origin,dest]).T,color=INK,lw=3)
    for points,col,label in ((set1-set2,"#77adc6","Si end (7)"),(set1&set2,"#705a89","Shared (4)"),
                             (set2-set1,"#eab276","Oxide end (7)")):
        a.scatter(*np.array(sorted(points)).T,c=col,s=54,edgecolors="white",linewidths=.5,label=label)
    a.scatter(*np.array([origin,dest]).T,c=[SI,OX],s=185,edgecolors=INK,linewidths=.8)
    a.set_box_aspect((1,1,.75),zoom=1.04)
    a.view_init(23,-64)
    a.set_axis_off()
    a.set_title("One exchange pair",fontsize=13)
    a.legend(loc="lower center",bbox_to_anchor=(.50,-.02),ncol=3,fontsize=8,frameon=False,
             handletextpad=.1,columnspacing=.5)
    q=np.arange(19)
    for d,col,lab in ((0,SI,"Neutral or downhill"),(2,OX,"Uphill, d = 2"),(5,"#705a89","Uphill, d = 5")):
        valid=q[(q>=d)&(q<=18-d)]
        b.semilogy(valid,[probability(int(k),d,.24) for k in valid],"-o",ms=3,lw=1.8,c=col,label=lab)
    b.set(xlabel="Si sites among the 18 bystanders",ylabel="Acceptance per eligible proposal",
          xticks=[0,3,6,9,12,15,18])
    b.legend(frameon=False,fontsize=9)
    b.grid(axis="y",alpha=.16)
    fig.savefig(out/"exchange.png",dpi=165)
    plt.close(fig)


def figures(data,out):
    out.mkdir(parents=True,exist_ok=False)
    opening(data,out)
    history(data,out)
    distributions(data,out)
    physics(out)
