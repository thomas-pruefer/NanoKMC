"""Plot scientific histories and endpoint distributions from the archived larger FCC study."""
import argparse
from collections import defaultdict
import csv
import hashlib
from itertools import product
import json
import math
import os
from pathlib import Path
import sys
import tempfile
import time

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"analysis"))
CASES = ("A20_T050", "A20_T100")
TEMPERATURE = ("Cold   ·   T* = 0.5", "Warm   ·   T* = 1.0")
CURVES = ("#2363a1", "#b45433")
INK = "#26333c"
SECONDARY = "#56636a"
GRID = "#d9dfe1"
# Categories denote component size only; no color here encodes local coordination.
SIZE_COLORS = ("#455a64", "#db8842", "#4d9d9a", "#e7ba39",
               "#367bb7", "#ad4e89", "#63a646", "#5a397a")
FRAME_BG = (250,250,247)
VERIFIED_INPUT_FILES = ("metrics.csv", "sensitivity.csv", "cluster_histogram.csv")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def csv_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer=csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def sha(path):
    with path.open("rb") as stream:
        digest=hashlib.sha256()
        for block in iter(lambda: stream.read(1024*1024), b""):
            digest.update(block)
    return digest.hexdigest()


def dimmeta(path):
    with (path/"run.json").open(encoding="utf-8-sig") as f:
        meta=json.load(f)
    c=meta["model"]["lattice"]["conventional_cells"]
    require(len(set(c))==1 and meta["model"]["lattice"]["boundary"]=="periodic",
            "The cluster views require this study's cubic periodic FCC lattice")
    return c[0],meta["site_count"]


def number(value):
    return f"{value:,}"


def save_figure(fig,out,name):
    fig.savefig(out/(name+".png"),dpi=180,facecolor="white",metadata={"Software":"NanoKMC E01 local analysis"})
    fig.savefig(out/(name+".pdf"),facecolor="white",
                metadata={"CreationDate":None,"ModDate":None,"Creator":"NanoKMC E01 local analysis"})


def scientific_histories(analysis,runs,cutoff,a_nm):
    selected = [r for r in csv_rows(analysis/"sensitivity.csv") if int(r["cutoff"])==cutoff]
    require(selected, f"No sensitivity records for cutoff {cutoff}")
    histograms = defaultdict(list)
    for row in csv_rows(analysis/"cluster_histogram.csv"):
        histograms[(row["condition"], int(row["target_mcs"]))].append(row)
    face=a_nm**2/(4*math.sqrt(2))
    radius_scale=(3*a_nm**3/(16*math.pi))**(1/3)
    curves=[]
    for case in CASES:
        case_rows=sorted((r for r in selected if r["condition"]==case),key=lambda r:int(r["target_mcs"]))
        obs=csv_rows(runs/case/"observations.csv")
        require(len(case_rows)>=2 and len(case_rows)==len(obs),"Saved schedule differs from the analyzed data")
        for r,o in zip(case_rows,obs):
            popped=int(r["A_resolved"])+int(r["A_dissolved"])
            denom=int(r["matrix_sites"])
            t=float(r["reached_mcs"])
            require(int(r["target_mcs"])==int(o["target_mcs"]) and math.isclose(t,float(o["actual_mcs"]),rel_tol=1e-12),"Observation mismatch")
            require(int(r["AB_bonds"])==int(o["unlike_edges"]) and popped==int(o["count_0"]) and
                    denom==int(r["A_dissolved"])+int(o["count_1"]),"Native bond or population mismatch")
            require(math.isclose(float(r["total_area_nm2"]),int(r["AB_bonds"])*face,rel_tol=1e-9) and
                    0<=float(r["resolved_area_nm2"])<=float(r["total_area_nm2"])+1e-8,
                    "Inconsistent face area, resolved surface, or a")
            require(math.isclose(float(r["dissolved_A_fraction"]),int(r["A_dissolved"])/denom,
                                 abs_tol=1e-12),"Dissolved A denominator differs")
            spectrum=histograms[(case,int(r["target_mcs"]))]
            keep=[h for h in spectrum if int(h["size"])>=cutoff]
            count=sum(int(h["components"]) for h in keep)
            resolved=sum(int(h["A_sites"]) for h in keep)
            bonds=sum(int(h["AB_bonds"]) for h in keep)
            require(sum(int(h["A_sites"]) for h in spectrum)==popped and
                    count==int(r["resolved_clusters"]) and resolved==int(r["A_resolved"]) and
                    math.isclose(bonds*face,float(r["resolved_area_nm2"]),abs_tol=1e-9),
                    "Histogram and plotted populations or resolved area disagree")
            if count:
                mean=sum(int(h["components"])*int(h["size"])**(1/3) for h in keep)*radius_scale/count
                require(math.isclose(mean,float(r["mean_radius_nm"]),rel_tol=1e-12),
                        "Histogram and plotted number-weighted mean radius disagree")
            else:
                require(r["mean_radius_nm"]=="","Empty resolved population has a defined radius")
            curves.append(dict(condition=case,target_mcs=int(r["target_mcs"]),reached_mcs=t,
                        cutoff_sites=cutoff,resolved_clusters=int(r["resolved_clusters"]),
                        arithmetic_mean_resolved_radius_nm=r["mean_radius_nm"],
                        resolved_AB_area_nm2=float(r["resolved_area_nm2"]),
                        dissolved_A_atom_percent=100*int(r["A_dissolved"])/denom))
    return curves


def evolution_figure(plt,points,out,edge_nm,cutoff):
    from matplotlib.ticker import FuncFormatter, MaxNLocator
    fig,axes=plt.subplots(2,2,figsize=(11.9,7.45),sharex=True)
    fig.subplots_adjust(left=.095,right=.973,top=.90,bottom=.105,wspace=.25,hspace=.42)
    panels = [("resolved_clusters","Number of resolved clusters","Components"),
              ("arithmetic_mean_resolved_radius_nm","Mean equivalent-sphere radius","nm"),
              ("resolved_AB_area_nm2","Interface of resolved clusters","nm²"),
              ("dissolved_A_atom_percent","A concentration in the B-rich matrix","Atom % A")]
    labels=("A","B","C","D")
    end=max(r["reached_mcs"] for r in points)
    ticks=[t for t in (0,1,10,100,1000,10000,30000) if t<=end+1e-3]
    if len(ticks)<2: ticks=[0,max(r["target_mcs"] for r in points)]
    for index,(ax,(key,title,ylabel)) in enumerate(zip(axes.flat,panels)):
        if not any(r[key] != "" for r in points):
            ax.text(.5,.52,"No components reach this cutoff",transform=ax.transAxes,
                    ha="center",va="center",fontsize=12,color=SECONDARY)
        for ci,case in enumerate(CASES):
            rows=[r for r in points if r["condition"]==case]
            y=[float(r[key]) if r[key]!="" else np.nan for r in rows]
            ax.plot([r["reached_mcs"] for r in rows],y,
                    color=CURVES[ci],linestyle=("-","--")[ci],marker=("o","s")[ci],
                    markersize=4.2,markerfacecolor=("white",CURVES[ci])[ci],linewidth=1.65,
                    label=("T* = 0.5","T* = 1.0")[ci],zorder=3-ci)
        ax.set_title(f"{labels[index]}   {title}",loc="left",fontsize=14.1,weight="semibold",pad=9)
        ax.set_ylabel(ylabel,fontsize=11.2)
        ax.set_xscale("symlog",linthresh=1,linscale=.65)
        ax.set_xlim(0,end*1.065)
        ax.set_xticks(ticks,labels=[f"{t//1000}k" if t>=1000 else str(t) for t in ticks])
        ax.set_ylim(bottom=0)
        ax.yaxis.set_major_locator(MaxNLocator(nbins=5,integer=(index==0)))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda val,pos:f"{val:,.4g}" if 0<abs(val)<1 else f"{val:,.3f}".rstrip("0").rstrip(".")))
        ax.grid(axis="y",color=GRID,linewidth=.7)
        ax.spines[["top","right"]].set_visible(False)
        ax.spines[["left","bottom"]].set_color(GRID)
        ax.tick_params(length=0,pad=5,labelsize=10.4)
        if index>=2:
            ax.set_xlabel("Reached mean MCS",fontsize=11.2)
    fig.legend(*axes[0,0].get_legend_handles_labels(),loc="upper right",bbox_to_anchor=(.98,.99),
               ncol=2,frameon=False,fontsize=12,handlelength=2.3,columnspacing=1.2)
    save_figure(fig,out,"evolution");plt.close(fig)


def band_bounds(cutoff):
    # Fixed high-size landmarks aid comparison even if the operational threshold changes.
    return sorted(set([1,2,3,cutoff,128,512,2048,8192]))


def size_label(lo,hi):
    if hi is None:
        return f"≥ {lo:,}"
    if hi==lo:
        return f"{lo:,}"
    return f"{lo:,}–{hi:,}"


def sphere_scene(xyz, colors, conv_cells, side=880):
    """Orthographic z-buffer. All A sites are drawn with the same radius and depth test."""
    xdir = np.array([1.12,-1.47,.86],float)
    xdir /= np.linalg.norm(xdir)
    right=np.cross([0,0,1.],xdir)
    right/=np.linalg.norm(right)
    down=-np.cross(xdir,right)
    basis=np.stack((right,down,xdir))
    projected=(xyz-conv_cells/2)@basis.T
    corners=(np.array(list(product([0,conv_cells],repeat=3)))-conv_cells/2)@basis.T
    px=(side*.91)/np.max(np.ptp(corners[:,:2],axis=0))
    projected*=px
    corners*=px
    # Leave space for spheres centred on boundary sites.
    projected[:,:2]+=side/2
    corners[:,:2]+=side/2
    x,y,z=projected.T
    radius=.32*px
    bx=np.floor(x).astype(np.int32); by=np.floor(y).astype(np.int32)
    particle=np.arange(len(x),dtype=np.int64)
    bits=len(x).bit_length()
    owner=np.zeros(side*side,dtype=np.int64)
    extent=math.ceil(radius)+1
    for dy in range(-extent,extent+1):
        cy=by+dy
        yy=cy+0.5-y
        for dx in range(-extent,extent+1):
            cx=bx+dx
            xx=cx+0.5-x
            square=radius**2-xx*xx-yy*yy
            draw=(square>0)&(cx>=0)&(cy>=0)&(cx<side)&(cy<side)
            if np.any(draw):
                depth=np.rint((z[draw]+np.sqrt(square[draw])+side)*32768).astype(np.int64)
                key=(depth<<bits)+particle[draw]
                np.maximum.at(owner,cy[draw]*side+cx[draw],key)
    image=np.full((side,side,3),FRAME_BG,np.uint8)
    flat=np.flatnonzero(owner)
    ys,xs=np.divmod(flat,side)
    ids=owner[flat]&((1<<bits)-1)
    nx=(xs+.5-x[ids])/radius
    ny=(ys+.5-y[ids])/radius
    nz=np.sqrt(np.clip(1-nx*nx-ny*ny,0,1))
    diffuse=np.clip(-.44*nx-.5*ny+.742*nz,0,1)
    palette=np.array([[int(v[n:n+2],16) for n in (1,3,5)] for v in SIZE_COLORS])
    base=palette[colors[ids]]
    image[ys,xs]=np.uint8(np.clip(base*(.57+.43*diffuse[:,None])+10*nz[:,None]**12,0,255))
    # Depth-test cell edges, including at the front of the cube. An edge behind a sphere stays hidden.
    zbuf=np.full((side,side),-np.inf)
    zbuf[ys,xs]=z[ids]+nz*radius
    for a in range(8):
        for bit in (1,2,4):
            b=a^bit
            if b<=a:continue
            u,v=corners[a],corners[b]
            for sample in np.linspace(u,v,max(2,int(2*np.linalg.norm(v[:2]-u[:2])))):
                sx,sy=np.rint(sample[:2]).astype(int)
                if 0<=sx<side and 0<=sy<side and sample[2]>=zbuf[sy,sx]:
                    image[sy,sx]=(140,152,153)
    return image


def endpoints(analysis,runs,points,cutoff):
    from measure import classify, load_frame
    histogram=csv_rows(analysis/"cluster_histogram.csv")
    bounds=band_bounds(cutoff)
    counts=[]; images=[]; frames=[]; thresholds=[]
    for case in CASES:
        matching=[r for r in points if r["condition"]==case]
        latest=max(matching,key=lambda r:r["target_mcs"])
        target=int(latest["target_mcs"])
        row,dims,codes=load_frame(runs/case,target)
        state=classify(codes,dims)
        sizes=np.asarray(state.sizes,dtype=np.int64)
        comp=np.asarray(state.component_id)
        lo=np.asarray(bounds)
        comp_bin=np.searchsorted(lo,sizes,side="right")-1
        sites=np.bincount(comp,minlength=len(sizes))
        require(np.array_equal(sites,sizes) and
                np.sum(sizes>=cutoff)==latest["resolved_clusters"] and
                sizes.sum()==int(row["count_0"]), "Plotted component membership or resolved count mismatch")
        native_edges=int(row["unlike_edges"])
        require(int(np.sum(state.component_open))==native_edges and
                int(np.sum(state.open_bonds))==native_edges, "The endpoint graph does not match native A-B counts")
        unique,n=np.unique(sizes,return_counts=True)
        reference={int(r["size"]):int(r["components"]) for r in histogram
                   if r["condition"]==case and int(r["target_mcs"])==target}
        require(dict(zip(unique,n))==reference,"Plotted size distribution differs from archived exact histogram")
        # The right-continuous staircase changes at s+1, the first integer cutoff that excludes size s.
        following_counts = np.r_[len(sizes),len(sizes)-np.cumsum(n)]
        following_sites = np.r_[sizes.sum(),sizes.sum()-np.cumsum(n*unique)]
        for limit,nc,na in zip(np.r_[1,unique+1],following_counts,following_sites):
            thresholds.append(dict(condition=case,target_mcs=target,minimum_sites=int(limit),
                components_at_or_above=int(nc),A_sites_at_or_above=int(na),
                percent_of_A_at_or_above=100*int(na)/int(sizes.sum())))
        conv,nsites=dimmeta(runs/case)
        xyz=np.asarray(state.a_xyz,dtype=float)*.5
        # The same Cartesian origin and camera apply to both terminal configurations.
        pixel=sphere_scene(xyz, comp_bin[comp], conv)
        images.append(pixel)
        for bi,left in enumerate(bounds):
            right=(bounds[bi+1]-1 if bi+1<len(bounds) else None)
            pick=(comp_bin==bi)
            nc=int(pick.sum());pop=int(sizes[pick].sum())
            counts.append(dict(condition=case,target_mcs=target,lower_sites=left,upper_sites=right,
                               bin_label=size_label(left,right),color=SIZE_COLORS[bi],
                               components=nc,A_sites=pop,percent_of_A=100*pop/len(xyz)))
        frames.append(dict(condition=case,target_mcs=target,reached_mcs=float(row["actual_mcs"]),
                           size_sites=nsites,A_sites=len(xyz),all_components=len(sizes),
                           resolved_components=int(np.sum(sizes>=cutoff)),
                           occupations_sha256=hashlib.sha256(codes.tobytes()).hexdigest()))
    return counts,images,frames,thresholds


def threshold_profile(plt,steps,out,cutoff):
    """Endpoint survival curves use every distinct component size without smoothing or binning."""
    from matplotlib.ticker import FuncFormatter
    fig,axes=plt.subplots(1,2,figsize=(11.9,4.55),sharex=True)
    fig.subplots_adjust(left=.085,right=.974,bottom=.18,top=.94,wspace=.27)
    for ci,case in enumerate(CASES):
        rows=[r for r in steps if r["condition"]==case]
        x=[r["minimum_sites"] for r in rows]
        for ax,field in zip(axes,("components_at_or_above","percent_of_A_at_or_above")):
            ax.step(x,[r[field] for r in rows],where="post",color=CURVES[ci],linestyle=("-","--")[ci],
                    linewidth=1.6,label=("T* = 0.5","T* = 1.0")[ci],zorder=3-ci)
    max_x=max(r["minimum_sites"] for r in steps)
    decades=[10**i for i in range(math.ceil(math.log10(max_x))+1) if 10**i<=max_x]
    for ax,ylabel in zip(axes,("Number of retained components","Share of all A retained (%)")):
        ax.set_ylabel(ylabel,fontsize=11.2); ax.set_xlabel("Minimum component size (A sites)",fontsize=11.2)
        ax.set_xscale("log");ax.set_xlim(1,max_x*1.07);ax.set_xticks(decades,labels=[number(i) for i in decades])
        ax.grid(axis="y",color=GRID,linewidth=.7)
        ax.spines[["top","right"]].set_visible(False); ax.spines[["left","bottom"]].set_color(GRID)
        ax.tick_params(which="both",length=0,pad=5,labelsize=10)
        if cutoff<=max_x:
            ax.axvline(cutoff,linestyle=":",color=SECONDARY,linewidth=1,zorder=1)
    axes[0].set_yscale("symlog",linthresh=1,linscale=.65)
    axes[0].set_ylim(bottom=-.02)
    max_count=max(r["components_at_or_above"] for r in steps)
    axes[0].set_yticks([0]+[10**i for i in range(math.ceil(math.log10(max_count))+1) if 10**i<=max_count])
    axes[0].yaxis.set_major_formatter(FuncFormatter(lambda x,pos:number(int(x))))
    axes[1].set_ylim(-2,104);axes[1].set_yticks([0,25,50,75,100])
    axes[1].legend(frameon=False,loc="lower left",fontsize=10)
    save_figure(fig,out,"cutoff_profile");plt.close(fig)


def distributions(plt,rows,images,frames,out,edge_nm,cutoff):
    fig=plt.figure(figsize=(12.7,9.3),facecolor="white")
    for i,case in enumerate(CASES):
        left=.045+.488*i
        ax=fig.add_axes([left+.020,.505,.405,.430])
        ax.imshow(images[i],interpolation="hanning")
        ax.set_axis_off()
        fig.text(left+.219,.96,TEMPERATURE[i],ha="center",fontsize=15.6,weight="bold",color=CURVES[i])
        r=[v for v in rows if v["condition"]==case]
        tab=fig.add_axes([left,.067,.437,.365]);tab.set_xlim(0,1);tab.set_ylim(0,1);tab.axis("off")
        xs=(.019,.343,.464)
        for xx,label,align in zip(xs,("Size (sites)","Count","Share of A"),("left","right","left")):
            tab.text(xx,1.03,label,ha=align,va="bottom",fontsize=11.4,weight="bold",color=INK)
        for k,b in enumerate(r):
            y=.945-k*.12
            tab.scatter(.014,y,s=57,c=b["color"],edgecolors="none",transform=tab.transAxes)
            tab.text(.043,y,b["bin_label"],va="center",fontsize=10.8,color=INK)
            tab.text(xs[1],y,number(b["components"]),ha="right",va="center",fontsize=10.8,color=INK)
            percent=float(b["percent_of_A"])
            tab.barh(y,.253,height=.047,left=xs[2],color="#eeeef0")
            tab.barh(y,.253*percent/100,height=.047,left=xs[2],color=b["color"])
            ptxt=f"{percent:.1f}%" if percent>=1 or percent==0 else f"{percent:.2f}%"
            if 0<percent<.01:ptxt="<0.01%"
            tab.text(.822,y,ptxt,ha="right",va="center",fontsize=10.0,color=INK)
            if k+1<len(r) and r[k+1]["lower_sites"]==cutoff:
                tab.axhline(y-.063,color="#75818a",lw=.8,ls="--")
    save_figure(fig,out,"cluster_populations");plt.close(fig)


def main():
    from measure import peak_rss_bytes
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",type=Path,required=True,help="Directory containing A20_T050 and A20_T100")
    parser.add_argument("--analysis",type=Path,required=True,help="Directory of measured histories and exact histograms")
    parser.add_argument("--output",type=Path,required=True,help="Fresh output directory")
    parser.add_argument("--a-nm",type=float,default=.5)
    parser.add_argument("--cutoff",type=int,default=12)
    args=parser.parse_args()
    require(math.isfinite(args.a_nm) and args.a_nm>0 and args.cutoff>=3,"Expected a positive length and cutoff of at least three")
    out=args.output.resolve();out.mkdir(parents=True,exist_ok=False)
    timings={};start=time.perf_counter()
    with tempfile.TemporaryDirectory(dir=out) as cache:
        os.environ.setdefault("MPLCONFIGDIR",cache)
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        plt.rcParams.update({"font.family":"DejaVu Sans","axes.labelcolor":INK,"xtick.color":SECONDARY,
                             "ytick.color":SECONDARY,"text.color":INK,"pdf.fonttype":42})
        conv,_=dimmeta(args.runs/CASES[0])
        require(dimmeta(args.runs/CASES[1])[0]==conv,"Inconsistent geometry")
        curves=scientific_histories(args.analysis,args.runs,args.cutoff,args.a_nm)
        write_csv(out/"evolution_points.csv",curves)
        evolution_figure(plt,curves,out,conv*args.a_nm,args.cutoff)
        timings["history_table_and_evolution_figure_seconds"]=time.perf_counter()-start
        mark=time.perf_counter()
        counts,images,frames,thresholds=endpoints(args.analysis,args.runs,curves,args.cutoff)
        write_csv(out/"size_bin_counts.csv",counts)
        distributions(plt,counts,images,frames,out,conv*args.a_nm,args.cutoff)
        timings["endpoint_graphs_projection_and_distribution_seconds"]=time.perf_counter()-mark
        mark=time.perf_counter()
        write_csv(out/"size_thresholds.csv",thresholds)
        threshold_profile(plt,thresholds,out,args.cutoff)
        timings["unbinned_threshold_figures_seconds"]=time.perf_counter()-mark
    hashes={p.name:sha(p) for p in sorted(out.iterdir()) if p.is_file()}
    fingerprints={n:sha(args.analysis/n) for n in VERIFIED_INPUT_FILES}
    metadata=dict(cases=frames,verified_analysis_files_sha256=fingerprints,products_sha256=hashes,
                  render_script_sha256=sha(Path(__file__)),plotted_frames=len(curves),
                  figure_validation=["Every target, reached time, population and total A-B cut matched the native observations.",
                                     "Every resolved count, resolved area, mean equivalent radius and dissolved population agreed with the exact-size histograms.",
                                     "For both rendered endpoints every A site was assigned once; exact size distribution and cut matched the native frame analysis."],
                  a_nm=args.a_nm,cutoff_sites=args.cutoff,periodic_cube_edge_nm=conv*args.a_nm,
                  projection="Orthographic; original unshifted periodic cell; shared view, scale, radius 0.32a",
                  computational_cost=timings,process_peak_working_set_bytes=peak_rss_bytes(),
                  numpy_version=np.__version__,matplotlib_version=matplotlib.__version__)
    (out/"figure_record.json").write_text(json.dumps(metadata,indent=2)+"\n",encoding="utf-8")
    print(f"Drew distribution and evolution plots, {len(curves)} frames, {time.perf_counter()-start:.2f} s")


if __name__=="__main__":
    main()

