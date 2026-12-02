#!/usr/bin/env python3
"""Generate the NanoKMC documentation output gallery from one completed run.

Usage
-----
Run the case as described in docs/output-features.md. Pass the completed
native run directory to the plotting script, for example::

    python docs/examples/plot_output_features.py path/to/completed/run --outdir path/to/new/plots

The script reads only native NanoKMC outputs and writes PNG documentation
figures.  It does not rerun or alter the simulation.
"""
from __future__ import annotations

import argparse
import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DEFAULT_RUN = ROOT / "examples" / "output_features"
DEFAULT_OUT = ROOT / "docs" / "assets"


def read_semicolon_dict(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter=";"))


def latest_checkpoint(rows: list[dict[str, str]]) -> float:
    vals = [float(r["checkpoint_mcs"]) for r in rows]
    return max(vals)


def save(fig: plt.Figure, path: Path, *, extra_artists=None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=180, bbox_inches="tight", bbox_extra_artists=extra_artists)
    plt.close(fig)


def plot_cluster_distribution(run: Path, outdir: Path) -> None:
    """Plot counts of species-0 components by size at each native checkpoint."""
    path = run / "evaluation" / "clusters_S0.csv"
    rows = []
    with path.open(encoding="utf-8") as handle:
        for number, line in enumerate(handle, start=1):
            fields = [x for x in line.rstrip().split(";") if x != ""]
            if not fields:
                continue
            checkpoint = float(fields[0])
            if len(fields) != 1001:
                raise ValueError(f"{path}:{number}: expected a checkpoint and 1000 cluster bins")
            bounded = np.asarray([int(v) for v in fields[1:-1]], dtype=np.int64)
            upper_edges = 10 * (np.flatnonzero(bounded > 0) + 1)
            rows.append((checkpoint, upper_edges, bounded[bounded > 0], int(fields[-1])))

    # The last bin has no finite upper edge. Give it a separate category
    # with the same count scale as the bounded bins when it contains data.
    overflow_ax = None
    if any(overflow > 0 for _, _, _, overflow in rows):
        fig, (ax, overflow_ax) = plt.subplots(
            1, 2, sharey=True, figsize=(8.0, 4.6), gridspec_kw={"width_ratios": [5, 1]}
        )
        overflow_ax.set_xticks([0], labels=[">9990"])
        overflow_ax.set_xlabel("Open bin [sites]")
        overflow_ax.grid(axis="y", which="both", alpha=0.2)
    else:
        fig, ax = plt.subplots(figsize=(7.3, 4.6))
    for checkpoint, edges, counts, overflow in rows:
        line, = ax.plot(edges, counts, marker="o", linewidth=1.4, label=f"{checkpoint:g} MCS")
        if overflow > 0:
            overflow_ax.plot([0], [overflow], marker="o", color=line.get_color())
    if not any(len(edges) for _, edges, _, _ in rows):
        ax.set_xlim(10, 9990)
        if overflow_ax is None:
            ax.set_ylim(0.8, 1.2)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Cluster-size bin upper bound [sites]")
    ax.set_ylabel("Number of species-0 clusters")
    ax.set_title("Native ClusterDistribution output")
    ax.grid(True, which="both", alpha=0.2)
    ax.legend(title="Checkpoint")
    save(fig, outdir / "cluster_distribution.png")


def plot_axial(run: Path, outdir: Path) -> None:
    path = next((run / "evaluation" / "AxialCompositionProfile").glob("axis_*.csv"))
    rows = read_semicolon_dict(path)
    checkpoint = latest_checkpoint(rows)
    fig, ax = plt.subplots(figsize=(7.3, 4.6))
    species = sorted({(int(r["species"]), r["species_name"]) for r in rows})
    for idx, name in species:
        sub = [r for r in rows if float(r["checkpoint_mcs"]) == checkpoint and int(r["species"]) == idx]
        sub.sort(key=lambda r: int(r["coordinate_index"]))
        ax.plot([float(r["coordinate"]) for r in sub], [float(r["fraction"]) for r in sub],
                marker="o", linewidth=1.5, label=name)
    axis = rows[0]["axis"]
    ax.set_xlabel(f"{axis} coordinate")
    ax.set_ylabel("Species fraction")
    ax.set_ylim(0, 1)
    ax.set_title(f"AxialCompositionProfile at {checkpoint:g} MCS")
    ax.grid(True, alpha=0.2)
    ax.legend(title="Species")
    save(fig, outdir / "axial_composition_profile.png")


def plot_cylindrical(run: Path, outdir: Path) -> None:
    path = next((run / "evaluation" / "CylindricalCompositionProfile").glob("axis_*.csv"))
    rows = read_semicolon_dict(path)
    checkpoint = latest_checkpoint(rows)
    chosen = min(int(r["species"]) for r in rows)
    sub = [r for r in rows if float(r["checkpoint_mcs"]) == checkpoint and int(r["species"]) == chosen]
    axial = sorted({(int(r["axial_index"]), float(r["axial_coordinate"])) for r in sub})
    radial = sorted({(int(r["radial_bin"]), float(r["radial_coordinate"])) for r in sub})
    ai = {key: i for i, (key, _) in enumerate(axial)}
    ri = {key: i for i, (key, _) in enumerate(radial)}
    arr = np.full((len(radial), len(axial)), np.nan)
    for r in sub:
        arr[ri[int(r["radial_bin"])], ai[int(r["axial_index"])]] = float(r["fraction"])
    fig, ax = plt.subplots(figsize=(7.3, 4.9))
    im = ax.imshow(arr, origin="lower", aspect="auto", vmin=0, vmax=1,
                   extent=[axial[0][1], axial[-1][1], radial[0][1], radial[-1][1]])
    axis = rows[0]["axis"]
    species_name = sub[0]["species_name"]
    ax.set_xlabel(f"{axis}-axis coordinate")
    ax.set_ylabel("Radial coordinate")
    ax.set_title(f"CylindricalCompositionProfile: fraction {species_name}, {checkpoint:g} MCS")
    cb = fig.colorbar(im, ax=ax)
    cb.set_label(f"Fraction {species_name}")
    save(fig, outdir / "cylindrical_composition_profile.png")


def plot_spherical(run: Path, outdir: Path) -> None:
    path = run / "evaluation" / "SphericalCompositionProfile" / "profile.csv"
    rows = read_semicolon_dict(path)
    checkpoint = latest_checkpoint(rows)
    fig, ax = plt.subplots(figsize=(7.3, 4.6))
    species = sorted({(int(r["species"]), r["species_name"]) for r in rows})
    for idx, name in species:
        sub = [r for r in rows if float(r["checkpoint_mcs"]) == checkpoint and int(r["species"]) == idx]
        sub.sort(key=lambda r: int(r["radial_bin"]))
        ax.plot([float(r["radial_coordinate"]) for r in sub], [float(r["fraction"]) for r in sub],
                marker="o", linewidth=1.5, label=name)
    ax.set_xlabel("Radius from box centre")
    ax.set_ylabel("Species fraction")
    ax.set_ylim(0, 1)
    ax.set_title(f"SphericalCompositionProfile at {checkpoint:g} MCS")
    ax.grid(True, alpha=0.2)
    ax.legend(title="Species")
    save(fig, outdir / "spherical_composition_profile.png")


def plot_projection(run: Path, outdir: Path) -> None:
    path = run / "evaluation" / "ProjectedCompositionXZ" / "projection.csv"
    rows = read_semicolon_dict(path)
    checkpoint = latest_checkpoint(rows)
    chosen = min(int(r["species"]) for r in rows)
    sub = [r for r in rows if float(r["checkpoint_mcs"]) == checkpoint and int(r["species"]) == chosen]
    xs = sorted({(int(r["x_index"]), float(r["x_coordinate"])) for r in sub})
    zs = sorted({(int(r["z_index"]), float(r["z_coordinate"])) for r in sub})
    xi = {key: i for i, (key, _) in enumerate(xs)}
    zi = {key: i for i, (key, _) in enumerate(zs)}
    arr = np.full((len(zs), len(xs)), np.nan)
    for r in sub:
        arr[zi[int(r["z_index"])], xi[int(r["x_index"])]] = float(r["fraction"])
    fig, ax = plt.subplots(figsize=(6.0, 5.2))
    im = ax.imshow(arr, origin="lower", aspect="equal", vmin=0, vmax=1,
                   extent=[xs[0][1], xs[-1][1], zs[0][1], zs[-1][1]])
    species_name = sub[0]["species_name"]
    ax.set_xlabel("X coordinate")
    ax.set_ylabel("Z coordinate")
    ax.set_title(f"ProjectedCompositionXZ: fraction {species_name}, {checkpoint:g} MCS")
    cb = fig.colorbar(im, ax=ax)
    cb.set_label(f"Fraction {species_name}")
    save(fig, outdir / "projected_composition_xz.png")


def parse_xyz(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Read one native OnefileRasmol frame, whose header counts emitted sites."""
    species: list[str] = []
    xyz: list[tuple[float, float, float]] = []
    with path.open(encoding="utf-8") as handle:
        try:
            count = int(handle.readline())
            if count < 0:
                raise ValueError
        except ValueError as error:
            raise ValueError(f"{path}:1: expected a nonnegative XYZ atom count") from error
        if not handle.readline():
            raise ValueError(f"{path}:2: missing XYZ comment line")
        for number, line in enumerate(handle, start=3):
            fields = line.split()
            if len(fields) < 4:
                raise ValueError(f"{path}:{number}: expected a label and three XYZ coordinates")
            try:
                position = (float(fields[1]), float(fields[2]), float(fields[3]))
            except ValueError as error:
                raise ValueError(f"{path}:{number}: invalid XYZ coordinate") from error
            if not all(math.isfinite(v) for v in position):
                raise ValueError(f"{path}:{number}: nonfinite XYZ coordinate")
            species.append(fields[0])
            xyz.append(position)
    if len(xyz) != count:
        raise ValueError(f"{path}:1: XYZ header declares {count} sites, found {len(xyz)}")
    return np.asarray(species, dtype=str), np.asarray(xyz, dtype=float).reshape(-1, 3)


def plot_morphology(run: Path, outdir: Path) -> None:
    """Plot the enabled sites emitted by OnefileRasmol at its last checkpoint."""
    folder = run / "evaluation" / "OnefileRasmol"
    xyz_files = [p for p in folder.glob("*.xyz") if p.stem.isdecimal()]
    if not xyz_files:
        raise FileNotFoundError("No OnefileRasmol XYZ files found")
    path = max(xyz_files, key=lambda p: int(p.stem))
    species, xyz = parse_xyz(path)
    fig = plt.figure(figsize=(6.3, 5.8))
    ax = fig.add_subplot(111, projection="3d")
    for name in sorted(set(species.tolist())):
        pts = xyz[species == name]
        ax.scatter(pts[:, 0], pts[:, 1], pts[:, 2], s=7, alpha=0.6, label=name)
    ax.set_xlabel("X [half-grid index]")
    ax.set_ylabel("Y [half-grid index]")
    ax.set_zlabel("Z [half-grid index]")
    ax.set_title(
        f"OnefileRasmol at {int(path.stem)} MCS\n"
        f"{len(xyz)} enabled sites with 1–11 like neighbours"
    )
    ax.legend(title="Species", loc="upper right")
    # Matplotlib's automatic tight bounds can clip the projected z-axis label.
    save(fig, outdir / "morphology_coordinate_export.png", extra_artists=[ax.zaxis.label])


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", nargs="?", type=Path, default=DEFAULT_RUN,
                        help="Completed NanoKMC run directory (default: examples/output_features)")
    parser.add_argument("--outdir", type=Path, default=DEFAULT_OUT,
                        help="Output directory (default: docs/assets)")
    args = parser.parse_args()
    run = args.run_dir.resolve()
    outdir = args.outdir.resolve()

    required = run / "evaluation" / "Benchmark.csv"
    if not required.exists():
        raise SystemExit(
            f"No completed output-feature run found at {run}.\n"
            "Pass the completed run copy used in the output-feature example."
        )

    plot_cluster_distribution(run, outdir)
    plot_axial(run, outdir)
    plot_cylindrical(run, outdir)
    plot_spherical(run, outdir)
    plot_projection(run, outdir)
    plot_morphology(run, outdir)
    print(f"Wrote NanoKMC documentation gallery to: {outdir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
