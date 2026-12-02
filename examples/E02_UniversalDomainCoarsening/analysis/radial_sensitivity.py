"""Explore how completing the outer periodic radial shells affects the first zero."""
import argparse
import csv
from pathlib import Path
import re
import numpy as np

from analyze import detect_plateau, fields, first_zeros


def compare(runs, primary, output):
    with primary.open(encoding="utf-8", newline="") as src:
        rows = [r for r in csv.DictReader(src) if r["form"] == "filtered"]
    groups = {}
    for folder in sorted(runs.iterdir()):
        match = re.fullmatch(r"L(\d+)_r(\d+)", folder.name)
        if folder.is_dir() and match:
            L, rep = map(int, match.groups())
            groups.setdefault(L, []).append((rep, folder))
    if set(groups) != {int(r["L"]) for r in rows}:
        raise ValueError("Group sizes differ from the primary analysis")
    with output.open("x", encoding="utf-8", newline="") as dst:
        writer = csv.writer(dst, lineterminator="\n")
        writer.writerow("L mcs replicas primary_length all_displacements_length all_displacements_plateau plateau_start_mcs".split())
        for L, replicas in groups.items():
            obs = [r for r in rows if int(r["L"]) == L]
            times = np.array([int(r["mcs"]) for r in obs])
            curves = []
            for rep, folder in replicas:
                targets, correlations = fields(folder, L, rep, None, full_box=True)
                if not np.array_equal(times, targets) or len(replicas) != int(obs[0]["replicas"]):
                    raise ValueError(f"Ensemble or schedule mismatch in {folder.name}")
                curves.append(correlations[:, 1, :])
            lengths = first_zeros(np.mean(curves, axis=0))
            plateau, start = detect_plateau(times, lengths)
            for row, t, length in zip(obs, times, lengths):
                writer.writerow([L,t,len(replicas),row["length"],
                                 format(length,".12g") if np.isfinite(length) else "",
                                 format(plateau,".12g") if plateau is not None else "",
                                 int(start) if start is not None else ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--growth", type=Path, required=True, help="Primary growth.csv")
    parser.add_argument("--output", type=Path, required=True, help="Fresh CSV path")
    args = parser.parse_args()
    compare(args.runs, args.growth, args.output)
