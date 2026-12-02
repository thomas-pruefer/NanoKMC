"""Verify plotted tables directly against the unbinned per-component archive (standard library)."""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path


def check(condition, message):
    if not condition:
        raise ValueError(message)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def verify(analysis, figures):
    meta = json.loads((figures/"figure_record.json").read_text(encoding="utf-8"))
    for name, digest in meta["products_sha256"].items():
        check(hashlib.sha256((figures/name).read_bytes()).hexdigest() == digest, f"Hash mismatch: {name}")
    a = meta["a_nm"]
    cutoff = meta["cutoff_sites"]
    points = rows(figures/"evolution_points.csv")
    keys = [(r["condition"], int(r["target_mcs"])) for r in points]
    check(len(set(keys)) == len(keys), "Duplicate plotted condition and MCS")
    final = {r["condition"]: r["target_mcs"] for r in meta["cases"]}
    inventory = {key: Counter() for key in keys}
    endpoint_sizes = {c: Counter() for c in final}
    with gzip.open(analysis/"component_measurements.csv.gz", "rt", encoding="utf-8", newline="") as stream:
        for component in csv.DictReader(stream):
            key = (component["condition"], int(component["target_mcs"]))
            if key not in inventory:
                continue
            n = int(component["size"])
            check(n > 0, "Invalid component size")
            bucket = inventory[key]
            bucket["A"] += n
            if n >= cutoff:
                bucket["count"] += 1
                bucket["retained_A"] += n
                bucket["radius_sum"] += (3*n*a**3/(16*math.pi))**(1/3)
                bucket["area"] += int(component["AB_bonds"])*a**2/(4*math.sqrt(2))
            if key[1] == final[key[0]]:
                endpoint_sizes[key[0]][n] += 1
    expected_sites = {r["condition"]: r["size_sites"] for r in meta["cases"]}
    for p,key in zip(points,keys):
        x = inventory[key]
        check(x["count"] == int(p["resolved_clusters"]), "Count differs from individual components")
        if x["count"]:
            check(math.isclose(x["radius_sum"]/x["count"], float(p["arithmetic_mean_resolved_radius_nm"]),
                               rel_tol=2e-12), "Mean radius differs")
        else:
            check(p["arithmetic_mean_resolved_radius_nm"] == "", "Undefined radius was assigned a value")
        check(math.isclose(x["area"], float(p["resolved_AB_area_nm2"]), rel_tol=2e-12, abs_tol=1e-10),
              "Area differs")
        percent = 100*(x["A"]-x["retained_A"])/(expected_sites[key[0]]-x["retained_A"])
        check(math.isclose(percent, float(p["dissolved_A_atom_percent"]), abs_tol=1e-12), "Matrix fraction differs")
    bins = rows(figures/"size_bin_counts.csv")
    steps = rows(figures/"size_thresholds.csv")
    for case, spectrum in endpoint_sizes.items():
        total = sum(s*n for s,n in spectrum.items())
        check(total > 0, "Empty endpoint spectrum")
        bands = [b for b in bins if b["condition"] == case]
        covered = set()
        for b in bands:
            lo = int(b["lower_sites"])
            hi = int(b["upper_sites"]) if b["upper_sites"] else math.inf
            members = {s for s in spectrum if lo <= s <= hi}
            check(not covered.intersection(members), "Overlapping size classes")
            covered.update(members)
            mass = sum(s*spectrum[s] for s in members)
            check(int(b["A_sites"]) == mass and int(b["components"]) == sum(spectrum[s] for s in members)
                  and math.isclose(100*mass/total, float(b["percent_of_A"]), abs_tol=1e-12), "Size class mismatch")
        check(covered == set(spectrum), "A component was omitted from the size classes")
        points_ccdf = [r for r in steps if r["condition"] == case]
        thresholds = [int(r["minimum_sites"]) for r in points_ccdf]
        check(thresholds == [1, *[s+1 for s in sorted(spectrum)]], "Missing size threshold")
        for c,r in zip(thresholds,points_ccdf):
            count = sum(n for s,n in spectrum.items() if s >= c)
            mass = sum(s*n for s,n in spectrum.items() if s >= c)
            check(count == int(r["components_at_or_above"]) and mass == int(r["A_sites_at_or_above"])
                  and math.isclose(100*mass/total, float(r["percent_of_A_at_or_above"]), abs_tol=1e-12),
                  "Unbinned retention curve mismatch")
    return dict(status="passed", cutoff=cutoff, frames=len(points), endpoint_size_classes=len(bins),
                endpoint_thresholds=len(steps), figure_and_plot_table_hashes=len(meta["products_sha256"]),
                checks=["Direct arithmetic for all four observables from individual components at every saved time in both trajectories.",
                        "Complete partition of endpoint size classes, exact thresholds, component counts, A populations and percentages.",
                        "Byte integrity of every published plot and plotted table in the figure receipt."])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--analysis", type=Path, required=True)
    parser.add_argument("--figures", type=Path, required=True)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    result = json.dumps(verify(args.analysis, args.figures), indent=2)+"\n"
    if args.output:
        with args.output.open("x", encoding="utf-8", newline="\n") as dest:
            dest.write(result)
    print(result, end="")
