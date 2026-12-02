"""Redraw the E02 web figures using saved public occupations and analysis tables."""
import argparse
import csv
import hashlib
from itertools import product
import json
from pathlib import Path
import sys
import time

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.lines import Line2D
import numpy as np
from PIL import Image, ImageDraw
from PIL import __version__ as pillow_version

FIGURES = Path(__file__).resolve().parent
BLUE = "#375f82"
TEAL = "#007d78"
GOLD = "#b56a23"
INK = "#263239"
PAPER = "#ffffff"
A = "#ba6743"
B = "#e3edef"
SIZES = {16: BLUE, 32: TEAL, 64: GOLD}
SHIFT_COLORS = {0: BLUE, 2.5: TEAL, 5: GOLD}


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def value(row, key):
    return float(row[key]) if row.get(key) else float("nan")


def read_spin(run, observation, length):
    n = length**3
    with (run/"occupations.u8").open("rb") as stream:
        stream.seek(int(observation["frame_offset_bytes"]))
        spin = np.frombuffer(stream.read(n), dtype="u1")
    if len(spin) != n or spin.max() != 1 or int(np.sum(spin)) != n//2:
        raise ValueError(f"Incorrect balance or frame size in {run.name}")
    cube = (1-2*spin.astype(np.int8)).reshape(length, length, length)
    unlike = sum(np.count_nonzero(cube != np.roll(cube, 1, axis=i)) for i in range(3))
    if unlike != int(observation["unlike_edges"]):
        raise ValueError(f"3D unlike edges disagree with the native observable in {run.name}")
    return cube


def voxel_projection(spin):
    """Orthographic front faces of occupied A voxels, in painter's depth order.

    Opposite periodic images enter the physics. This display opens one box
    at its three front boundaries, showing the occupied cross-sections there.
    """
    occupied = spin == 1
    length = spin.shape[0]
    side = 1152
    basis = np.array([[.707106781187, .408248290464],
                      [-.707106781187, .408248290464],
                      [0., -.816496580928]])
    scale = .94*side/(1.633*length)
    origin = np.array([side/2,side/2])
    def projected(points):
        return np.rint(points @ basis*scale+origin).astype(np.int32)
    image = Image.new("RGB",(side,side),PAPER)
    pen = ImageDraw.Draw(image)
    corners = np.array(list(product((0,length),repeat=3)))
    positions = projected(corners)
    for i, point in enumerate(corners):
        for axis in (1,2,4):
            j = i^axis
            if j>i:
                pen.line([tuple(positions[i]),tuple(positions[j])],fill="#c9d2d3",width=2)
    polygons, levels, shades = [], [], []
    colours = ("#a55637","#874831","#d58961")
    for direction, colour in enumerate(colours):
        visible = occupied & ~np.roll(occupied,-1,axis=direction)
        boundary = [slice(None)]*3
        boundary[direction] = -1
        visible[tuple(boundary)] = occupied[tuple(boundary)]
        cells = np.argwhere(visible)
        base = np.zeros(3, dtype=int)
        base[direction] = 1
        u,v = np.delete(np.eye(3,dtype=int),direction,axis=0)
        vertices = cells[:,None,:]+np.array([base,base+u,base+u+v,base+v])
        polygons.extend(projected(vertices).reshape(-1,8).tolist())
        levels.extend(cells.sum(axis=1))
        shades.extend([colour]*len(cells))
    for idx in np.argsort(levels,kind="stable"):
        pen.polygon(polygons[idx],fill=shades[idx])
    return image.resize((730,730), Image.Resampling.LANCZOS)


def save(fig, path):
    fig.savefig(path, dpi=175, facecolor=PAPER, format="webp",
                pil_kwargs={"method":6,"quality":94})
    plt.close(fig)


def opening(frames, output):
    fig,axes = plt.subplots(2,3,figsize=(10.8,5.75),
                           gridspec_kw={"height_ratios":[1.45,1]})
    fig.subplots_adjust(left=.055,right=.992,bottom=.045,top=.9,hspace=.055,wspace=.02)
    for col,(t,spins) in enumerate(frames):
        axes[0,col].imshow(voxel_projection(spins))
        axes[0,col].set_title(f"{t:,} MCS",fontsize=15,pad=3)
        axes[1,col].imshow(spins[:,:,spins.shape[2]//2].T,origin="lower",
                           cmap=ListedColormap([B,A]),vmin=-1,vmax=1,interpolation="nearest")
        for ax in axes[:,col]:
            ax.set_axis_off()
    fig.text(.024,.68,"A phase",va="center",rotation=90,color=INK,fontsize=11)
    fig.text(.024,.21,"Central section",va="center",rotation=90,color=INK,fontsize=11)
    save(fig,output/"coarsening.webp")


def measurement(spins, output):
    sys.path.insert(0,str(FIGURES.parent/"analysis"))
    from analyze import majoritize, radial_correlation, first_zero
    filtered = majoritize(spins)
    z = spins.shape[2]//2
    fig,axes=plt.subplots(1,3,figsize=(10.8,3.55),
                         gridspec_kw={"width_ratios":[1,1,1.35]})
    fig.subplots_adjust(left=.018,right=.988,bottom=.208,top=.868,wspace=.28)
    for ax, grid, title in zip(axes,(spins,filtered),("Raw occupations","Filtered labels")):
        ax.imshow(grid[:,:,z].T, origin="lower", cmap=ListedColormap([B,A]),
                  vmin=-1,vmax=1,interpolation="nearest")
        ax.set_title(title, fontsize=12,pad=9)
        ax.set_axis_off()
    layer=spins[:,:,z]
    # Mark the in-plane unlike x bond nearest the centre, without wrapping the drawing.
    candidates=np.argwhere(layer[:-1]!=layer[1:])
    if not len(candidates):
        raise ValueError("No visible unlike bond in the designated slice")
    i,j=candidates[np.argmin(np.sum((candidates-layer.shape[0]/2)**2,axis=1))]
    axes[0].plot([i,i+1],[j,j],"-",lw=2,color=INK)
    axes[0].scatter([i,i+1],[j,j],s=31,facecolors="none",edgecolors=INK,lw=1.5)
    ax=axes[2]
    for grid, name, color in [(spins,"Raw",BLUE),(filtered,"Filtered",TEAL)]:
        c=radial_correlation(grid)
        ax.plot(np.arange(len(c)),c,label=name,color=color,lw=2,
                linestyle="--" if name=="Raw" else "-")
    c=radial_correlation(filtered)
    length=first_zero(c)
    ax.axhline(0,color="#8d999a",lw=.8)
    if np.isfinite(length):
        ax.plot([length,length],[-.16,0],":",color=INK,lw=1)
        ax.scatter(length,0,s=38,facecolor="white",edgecolor=TEAL,zorder=3)
        ax.annotate(r"$\ell$", (length,0), xytext=(3,-17),textcoords="offset points")
    ax.set_xlabel("Separation  $r$  (lattice spacings)")
    ax.set_ylabel(r"$C(r)$")
    ax.set_title("First zero of the correlation",fontsize=12)
    ax.legend(frameon=False,fontsize=9)
    ax.spines[["top","right"]].set_visible(False)
    save(fig,output/"measurement.webp")
    return {"mcs":1000,"slice_z":int(z),"unlike_pair_xyz":[[int(i),int(j),int(z)],
            [int(i)+1,int(j),int(z)]],"single_frame_filtered_first_zero":float(length)}


def chart_axes(axes):
    for ax in axes:
        ax.spines[["top","right"]].set_visible(False)
        ax.grid(axis="y",lw=.6,color="#dce1e0")
        ax.set_axisbelow(True)


def growth_plot(analysis, digitized, output):
    growth = [row for row in rows(analysis/"growth.csv") if row["form"] == "filtered"]
    samples = rows(digitized)
    fig,axes = plt.subplots(1,2,figsize=(11.4,4.75))
    fig.subplots_adjust(left=.077,right=.985,bottom=.17,top=.88,wspace=.31)
    ax=axes[0]
    max_times = {}
    ordinate = axes[1]
    for L,colour in SIZES.items():
        subset=[r for r in growth if int(r["L"])==L and int(r["mcs"])>=10]
        if not subset:
            continue
        t=np.array([value(r,"mcs") for r in subset])
        max_times[L]=t.max()
        ax.plot(t,[value(r,"length") for r in subset],"-o",label=f"$L={L}$",
                color=colour,lw=1.6,markersize=3.0)
        ax.fill_between(t,[value(r,"ci_low") for r in subset],[value(r,"ci_high") for r in subset],
                        color=colour,alpha=.14,linewidth=0)
        shifted=[r for r in subset if value(r,"mcs")>10]
        t_shifted=np.array([value(r,"mcs")-10 for r in shifted])
        ordinate.plot(t_shifted,[value(r,"Y") for r in shifted],"-o",label=f"$L={L}$",
                      color=colour,lw=1.6,markersize=3)
        ordinate.fill_between(t_shifted,[value(r,"Y_low") for r in shifted],
                              [value(r,"Y_high") for r in shifted],color=colour,alpha=.14,linewidth=0)
    if not max_times:
        raise ValueError("Growth curves are missing")
    overlap=0
    for row in samples:
        L = int(row["L"]) if row.get("L","").isdigit() else None
        t = float(row["target_mcs"])
        if t < 10 or t > max_times.get(L,max(max_times.values())):
            continue
        mid,low,high = [value(row,k) for k in ("ell_approx","ell_low","ell_high")]
        ax.errorbar(t,mid,xerr=value(row,"mcs_reading_half_width"),yerr=[[mid-low],[high-mid]],
                    fmt="D",mfc="white",mec=SIZES.get(L,INK),ecolor=SIZES.get(L,INK),
                    markersize=6.5,capsize=2.5,zorder=6)
        overlap+=1
    if not overlap:
        raise ValueError("No matching-size published point in the measured time window")
    handles,desc=ax.get_legend_handles_labels()
    handles.append(Line2D([],[],marker="D",mfc="white",mec=INK,ls="none",markersize=5))
    ax.legend(handles,desc+["Fig. 11(a) reading"],loc="upper left",frameon=False,fontsize=9)
    ax.set_xscale("log")
    ax.set(xlabel="Time after quench (MCS)",ylabel=r"First-zero length  $\ell$  (lattice spacings)")
    ax.set_title("A   Domain growth",loc="left",weight="semibold",fontsize=13)
    ordinate.axhline(.24,color=INK,lw=1.1,ls="--",label=r"Published $A=0.24$")
    ordinate.set_xscale("log")
    ordinate.set(xlabel=r"Shifted time  $t-10$  (MCS)",ylabel=r"Compensated length  $(\ell-2.5)/(t-10)^{0.35}$")
    ordinate.legend(loc="lower center",frameon=False,ncol=2,fontsize=9)
    ordinate.set_title("B   Finite-window growth amplitude",loc="left",weight="semibold",fontsize=13)
    chart_axes(axes)
    save(fig,output/"growth.webp")


def exponent_plot(analysis, digitized, output):
    measured=[r for r in rows(analysis/"alpha.csv") if int(r["L"])==64]
    if not measured:
        raise ValueError("L=64 instantaneous exponents are missing")
    fig,axes = plt.subplots(1,2,figsize=(11.4,4.35))
    fig.subplots_adjust(left=.077,right=.985,bottom=.18,top=.88,wspace=.31)
    narrow,full = axes
    for (shift,colour),marker in zip(SHIFT_COLORS.items(),("o","s","^")):
        subset=[r for r in measured if value(r,"ell_s")==shift]
        if not subset:
            raise ValueError(f"No measured exponents at shift {shift}")
        x=np.array([value(r,"inverse_shifted_length") for r in subset])
        y=np.array([value(r,"alpha_i") for r in subset])
        ref=np.array([0,.4])
        narrow.plot(ref,.34*(1-(2.5-shift)*ref),ls="--",lw=1.2,color=colour)
        narrow.plot(x,y,marker=marker,mfc="white",mec=colour,color=colour,lw=1.2,markersize=5)
        full.plot(x,y,marker=marker,mfc="white",mec=colour,color=colour,lw=1.2,markersize=5,
                  label=rf"$\ell_s={shift:g}$")
    handles,desc=full.get_legend_handles_labels()
    handles.append(Line2D([],[],ls="--",color=INK,lw=1))
    desc.append("Eq. (37), " +r"$\alpha=0.34$")
    sample=rows(digitized)
    if not sample or any(value(r,"ell_shift")!=2.5 or value(r,"L")!=64 for r in sample):
        raise ValueError("Expected Fig. 12 readings for the L=64, shift=2.5 curve")
    x=np.array([value(r,"inv_shift_length") for r in sample])
    y=np.array([value(r,"alpha_approx") for r in sample])
    bounds=[y-np.array([value(r,"alpha_low") for r in sample]),
            np.array([value(r,"alpha_high") for r in sample])-y]
    widths=np.array([value(r,"inv_length_reading_half_width") for r in sample])
    points=narrow.errorbar(x,y,xerr=widths,yerr=bounds,fmt="D",mfc="#66566f",mec="white",ecolor="#66566f",
                           mew=.6,capsize=1.3,markersize=4.5,lw=.8,zorder=6)
    handles.append(points)
    desc.append(r"Fig. 12 reading, $\ell_s=2.5$")
    narrow.set_title("A   Figure 12 coordinate window",loc="left",weight="semibold",fontsize=13)
    narrow.set(xlim=(0,.4),ylim=(.2,.6))
    full.set_title("B   Full measured range",loc="left",weight="semibold",fontsize=13)
    full.legend(handles,desc,loc="upper right",frameon=False,fontsize=9)
    full.set(xlim=(0,None),ylim=(0,None))
    for ax in axes:
        ax.set(xlabel=r"Inverse shifted length  $1/(\ell-\ell_s)$",ylabel=r"Local slope  $\alpha_i$")
    chart_axes(axes)
    save(fig,output/"exponents.webp")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",type=Path,required=True,help="Directory containing production run folders")
    parser.add_argument("--analysis",type=Path,required=True,help="Directory with ensemble growth.csv and alpha.csv")
    parser.add_argument("--output",type=Path,required=True,help="Fresh folder for the E02 WebP figures")
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    plt.rcParams.update({"font.family":"DejaVu Sans","axes.labelcolor":INK,"xtick.color":INK,
                         "ytick.color":INK,"text.color":INK,"axes.edgecolor":"#b3c1bf"})
    run=args.runs/"L032_r01"
    obs={int(r["target_mcs"]):r for r in rows(run/"observations.csv")}
    t0=time.perf_counter()
    frames=[(t,read_spin(run,obs[t],32)) for t in (0,1000,100000)]
    opening(frames,args.output)
    witness=measurement(frames[1][1],args.output)
    growth_plot(args.analysis,FIGURES.parent/"references/fig11a_readings.csv",args.output)
    exponent_plot(args.analysis,FIGURES.parent/"references/fig12_readings.csv",args.output)
    report={"run":"L032_r01","slice_axis":"z","slice_index":16,"frames":{},
            "measurement":witness,"numpy":np.__version__,"matplotlib":matplotlib.__version__,
            "pillow":pillow_version,"images":{}}
    for t,spins in frames:
        occupations=((1-spins)//2).astype("u1")
        report["frames"][str(t)]={"occupations_sha256":hashlib.sha256(occupations.tobytes()).hexdigest(),
                                  "frame_offset_bytes":int(obs[t]["frame_offset_bytes"]),
                                  "native_unlike_edges":int(obs[t]["unlike_edges"])}
    for path in sorted(args.output.glob("*.webp")):
        with Image.open(path) as im:
            report["images"][path.name]={"dimensions_px":list(im.size),
                                         "sha256":hashlib.sha256(path.read_bytes()).hexdigest()}
    (args.output/"render_manifest.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print(f"Drew four figures from the L=32 replica-1 frames and ensemble tables in {time.perf_counter()-t0:.2f} s")


if __name__=="__main__":
    main()
