# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Count like bonds and clustered, interface and isolated sites in saved FCC frames."""

import argparse
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import tempfile

from nanokmc_results import VERSION, RunResult, digest, publish_new, require, safe_output


# One direction per undirected nearest-neighbour contact in the periodic half-grid.
FORWARD = ((1, 1, 0), (1, -1, 0), (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1))


def frame_counts(geometry, codes, species):
    nx, ny, nz = geometry.dimensions
    require(geometry.preset == "fcc" and all(geometry.pbc) and geometry.mapping == "index-space",
            "FCC frame counts require a periodic FCC result in index space")
    require(all(n >= 4 and n % 2 == 0 for n in geometry.dimensions),
            "FCC frame counts require at least two conventional cells along every axis for 12 distinct neighbours")
    require(len(codes) == nx * ny * nz // 2, "FCC frame requires one occupation per site")
    rows = [dict(species_code=i, species_label=label, sites=0, internal_bonds=0,
                 clustered_sites=0, interface_sites=0, isolated_sites=0)
            for i, label in enumerate(species)]
    like_degree = bytearray(len(codes))
    unlike_edges = 0
    for site, (x, y, z) in enumerate(geometry.positions()):
        code = codes[site]
        for dx, dy, dz in FORWARD:
            # The reader's public site order is x, y, z with even parity and z fastest.
            neighbour = (((x + dx) % nx) * ny + (y + dy) % ny) * (nz // 2) + ((z + dz) % nz) // 2
            if codes[neighbour] == code:
                like_degree[site] += 1
                like_degree[neighbour] += 1
                rows[code]["internal_bonds"] += 1
            else:
                unlike_edges += 1
    for code, degree in zip(codes, like_degree):
        row = rows[code]
        row["sites"] += 1
        row["clustered_sites"] += degree > 0
        row["interface_sites"] += degree < 12
        row["isolated_sites"] += degree == 0
    return {"by_species": rows, "unlike_edges": unlike_edges}


def analyze(run_dir, output):
    result = RunResult(run_dir)
    output = safe_output(output, result)
    geometry = result.geometry("index-space")
    require(geometry.preset == "fcc", "FCC frame counts require the periodic FCC preset")
    frames = result.frames
    require(frames, "No complete saved occupation frames for FCC analysis")
    # The reader has already checked and resolved these declared input paths.
    names = ["run.json", *(result.outputs[key] for key in ("resolved_configuration", "observations", "frames"))]
    hashes = {name: digest(result.path / name) for name in names}
    report = {
        "metric": "fcc_frame_counts_v1", "reader_version": VERSION,
        "run": result.path.name, "input_sha256": hashes, "worker_sha256": result.metadata["executable_sha256"],
        "clock": result.clock, "time_unit": "MCS", "dimensions": geometry.dimensions,
        "topology": "periodic FCC, 12 nearest neighbours, even-parity half-grid, public site order",
        "units": {"internal_bonds": "unordered like-species pairs", "unlike_edges": "unordered unlike-species pairs",
                  "sites": "fixed sites", "clustered_sites": "sites with at least one like neighbour",
                  "interface_sites": "sites with at least one unlike neighbour",
                  "isolated_sites": "sites with zero like neighbours"},
        "site_count": result.site_count, "frames": [],
    }
    for frame in frames:
        codes = result.occupations(frame.ordinal)
        report["frames"].append({**asdict(frame), "occupations_sha256": hashlib.sha256(codes).hexdigest(),
                                 **frame_counts(geometry, codes, result.species)})
    require(all(digest(result.path / name) == value for name, value in hashes.items()),
            "A source result changed during analysis")
    with tempfile.TemporaryDirectory(prefix=".nanokmc-counts-", dir=output.parent) as temp:
        staged = Path(temp) / "report.json"
        staged.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        publish_new(staged, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="Public NanoKMC result directory with complete FCC occupation frames")
    parser.add_argument("output", type=Path, help="New JSON file outside the source case and result")
    args = parser.parse_args()
    try:
        analyze(args.run, args.output)
    except (ValueError, OSError) as error:
        parser.exit(2, f"FCC frame analysis failed: {error}\n")
