"""Draw four warm-run frames and exact component-count distributions."""
import argparse
import csv
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "analysis"))
from measure import classify, load_frame
from render import band_bounds, size_label, sphere_scene, SIZE_COLORS, dimmeta

TIMES = (1, 10, 1000, 30000)

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--analysis", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--cutoff", type=int, default=12)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    case = "A20_T100"
    with (args.analysis / "cluster_histogram.csv").open(newline="", encoding="utf-8-sig") as f:
        histogram = list(csv.DictReader(f))
    bounds = band_bounds(args.cutoff)
    fig, axes = plt.subplots(2, 4, figsize=(18, 8.2),
                             gridspec_kw={"height_ratios":[1.25, 1]})
    fig.subplots_adjust(left=.075, right=.985, bottom=.12, top=.93, hspace=.1, wspace=.16)
    records = []
    for column, target in enumerate(TIMES):
        obs, dims, codes = load_frame(args.runs / case, target)
        state = classify(codes, dims)
        sizes = np.asarray(state.sizes, dtype=np.int64)
        ids = np.asarray(state.component_id)
        classes = np.searchsorted(bounds, sizes, side="right") - 1
        exact, counts = np.unique(sizes, return_counts=True)
        reference = {int(r["size"]): int(r["components"]) for r in histogram
                     if r["condition"] == case and int(r["target_mcs"]) == target}
        if dict(zip(exact, counts)) != reference or int(np.sum(state.open_bonds)) != int(obs["unlike_edges"]):
            raise ValueError(f"Mismatch in saved frame {target}")
        conv, _ = dimmeta(args.runs / case)
        image = sphere_scene(np.asarray(state.a_xyz, dtype=float)*.5, classes[ids], conv)
        axes[0,column].imshow(image)
        axes[0,column].axis("off")
        axes[0,column].set_title(f"{target:,} MCS", fontsize=17, weight="bold", pad=5)
        ax = axes[1,column]
        groups = [int(np.count_nonzero(classes == k)) for k in range(len(bounds))]
        y = np.arange(len(bounds))
        ax.barh(y, groups, color=SIZE_COLORS[:len(bounds)], height=.68)
        ax.set_xscale("symlog", linthresh=1)
        ax.set_xlim(0, 30000)
        ax.set_xticks([0, 1, 10, 100, 1000, 10000])
        ax.set_xticklabels(["0","1","10","100","1k","10k"])
        ax.set_yticks(y)
        ax.set_yticklabels([size_label(lo, bounds[k+1]-1 if k+1<len(bounds) else None)
                            for k,lo in enumerate(bounds)] if column==0 else [])
        ax.invert_yaxis()
        ax.set_xlabel("Components", fontsize=11)
        ax.tick_params(axis="both", labelsize=10, length=0)
        ax.spines[["top","right","left"]].set_visible(False)
        ax.grid(axis="x", color="#e2e8e8", zorder=0)
        ax.set_axisbelow(True)
        for k, group in enumerate(groups):
            records.append(dict(target_mcs=target, reached_mcs=obs["actual_mcs"],
                lower_sites=bounds[k], upper_sites=bounds[k+1]-1 if k+1<len(bounds) else "",
                components=group, color=SIZE_COLORS[k]))
    axes[1,0].set_ylabel("Component size (A sites)", fontsize=11)
    fig.savefig(args.output/"warm_cluster_timeline.png", dpi=180, facecolor="white")
    fig.savefig(args.output/"warm_cluster_timeline.pdf", facecolor="white",
                metadata={"CreationDate":None,"ModDate":None})
    plt.close(fig)
    with (args.output/"warm_cluster_timeline.csv").open("w",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f, fieldnames=records[0].keys())
        writer.writeheader()
        writer.writerows(records)
    print("Verified four warm frames and exact cluster histograms; rendered timeline.")

if __name__ == "__main__":
    main()
