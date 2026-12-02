# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Prepare one fixed-site RasMol view from a saved NanoKMC result."""
import argparse
import hashlib
import json
import re
import sys
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory

from nanokmc_results import RunResult, ResultError, safe_output


def create_view(result_path, ordinal, destination, color_specs, mode, radius):
    run = RunResult(result_path)
    codes = run.occupations(ordinal)
    geometry = run.geometry(mode)
    palette = {}
    for spec in color_specs:
        label, sep, hex_rgb = spec.rpartition("=")
        if not sep or label in palette or not re.fullmatch(r"[0-9a-fA-F]{6}", hex_rgb):
            raise ValueError("Specify each model label once as LABEL=RRGGBB")
        palette[label] = [int(hex_rgb[i:i + 2], 16) for i in (0, 2, 4)]
    if set(palette) != set(run.species):
        raise ValueError("Supply one RGB color for every declared model label")
    if not 1 <= radius <= 750:
        raise ValueError("Radius must be 1 to 750 RasMol display units")
    out = safe_output(destination, run)

    with TemporaryDirectory(dir=out.parent) as tmp:
        new = Path(tmp) / "view"
        new.mkdir()
        with (new / "sites.xyz").open("w", encoding="ascii") as stream:
            stream.write(f"{run.site_count}\nNanoKMC fixed sites; C is a display placeholder\n")
            for xyz in geometry.positions():
                stream.write("C " + " ".join(format(v, ".17g") for v in xyz) + "\n")
        with (new / "view.rsm").open("w", encoding="ascii") as stream:
            stream.write("zap\nload xyz sites.xyz\nselect all\nwireframe off\n")
            stream.write(f"spacefill {radius}\nbackground [255,255,255]\n")
            for code, label in enumerate(run.species):
                # XYZ serials start at zero in RasMol 2.7.5.2. Re-select short batches
                # explicitly to stay within its command-line length limit.
                color = ",".join(map(str, palette[label]))
                ids = [i for i, value in enumerate(codes) if value == code]
                for start in range(0, len(ids), 6):
                    terms = ["atomno=" + str(i) for i in ids[start:start + 6]]
                    stream.write("select " + " or ".join(terms) + "\n")
                    stream.write("colour atoms [" + color + "]\n")
            stream.write("select all\n")
        info = {
            "source_run_sha256": hashlib.sha256((run.path / "run.json").read_bytes()).hexdigest(),
            "source_frame_sha256": hashlib.sha256(codes).hexdigest(),
            "frame": asdict(run.frames[ordinal]), "clock": run.clock,
            "species": run.species, "rgb": palette, "count_by_code": [codes.count(i) for i in range(len(run.species))],
            "geometry": asdict(geometry), "cell": geometry.cell,
            "selection": "all sites, including any model-defined vacancies",
            "site_ids": "XYZ row zero onward; fixed sites",
            "display": {"xyz_type": "C placeholder", "coordinate_scale": 1,
                        "orientation": "RasMol reset view", "radius_RasMol_units": radius,
                        "bonds": "disabled; launch with -noconnect"},
            "losses": ["No cell, PBC, model species, units, frame identity or simulation clock in plain XYZ.",
                       "Read this legend with the script. Use the public result for numerical coordinates."],
        }
        (new / "legend.json").write_text(json.dumps(info, indent=2) + "\n", encoding="utf-8")
        new.rename(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("result")
    parser.add_argument("output", help="new view directory; its parent must exist")
    parser.add_argument("--ordinal", type=int, required=True)
    parser.add_argument("--color", action="append", required=True, metavar="LABEL=RRGGBB")
    parser.add_argument("--geometry", choices=("physical", "index-space", "bcc-display"), default="physical")
    parser.add_argument("--radius", type=int, default=55, help="sphere radius in RasMol units (250 per XYZ unit)")
    args = parser.parse_args()
    try:
        create_view(args.result, args.ordinal, args.output, args.color, args.geometry, args.radius)
    except (OSError, ResultError, ValueError) as error:
        parser.exit(2, f"RasMol view: {error}\n")


if __name__ == "__main__":
    main()
