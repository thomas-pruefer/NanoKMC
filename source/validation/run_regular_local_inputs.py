"""Validate new regular-lattice input contracts through the public CLI."""

import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    exe = args.exe.resolve()
    examples = Path(__file__).resolve().parents[1] / "examples"
    shell = {"EnergyShellsFile": "shell"}
    law = {"LocalStencilFile": "stencil", "LocalPositionProbabilitiesFile": "values"}
    # SC exchange directions 0,1,2 are +x,+y,+z. All spectators are two sites away.
    stencil = "0 2 0 0\n1 0 2 0\n2 0 0 2\n"
    four = "0.2 1 0.5 0.1"
    eight = four + " " + four
    cases = [
        ("pair_only", law, {"stencil": "", "values": four}, None),
        ("directional", law, {"stencil": stencil, "values": eight}, None),
        ("shell", shell, {"shell": "1 1 0 -1 0 -1"}, None),
        ("no_shell_file", shell, {}, "cannot open"),
        ("short_shell_matrix", shell, {"shell": "1 1 0 -1 0"}, "missing upper-triangular"),
        ("surplus_shell_field", shell, {"shell": "1 1 0 -1 0 -1 2"}, "unexpected field"),
        ("opposite_shell", shell, {"shell": "1 1 0 0 0 0\n-1 -1 0 0 0 0"}, "duplicate periodic"),
        ("bad_energy", shell, {"shell": "1 1 0 0 NaN 0"}, "finite numeric"),
        ("self_shell", shell, {"shell": "0 0 0 0 0 0"}, "origin"),
        ("flat_table_short", law, {"stencil": "", "values": "1 1 1"}, "exactly 4"),
        ("flat_table_long", law, {"stencil": "", "values": eight}, "too many"),
        ("p_range", law, {"stencil": "", "values": "1 0 0 1.001"}, "[0,1]"),
        ("unequal_width", law, {"stencil": "0 2 0 0", "values": eight}, "equal stencil width"),
        ("endpoint", law, {"stencil": "0 1 0 0", "values": eight}, "duplicates an endpoint"),
        ("repeat_slot", law, {"stencil": stencil + "0 2 0 0\n", "values": eight}, "duplicates an endpoint"),
        ("bad_direction", law, {"stencil": "3 2 0 0", "values": eight}, "canonical exchange direction"),
        ("partial_local", {"LocalStencilFile": "stencil"}, {"stencil": ""}, "supply LocalStencilFile"),
        ("double_mobility", dict(law, LocalMobilityFile="m"), {}, "already include mobility"),
        ("energy_conflict", dict(law, **shell), {}, "conflicts with explicit physical energy"),
        ("off_route", shell, {}, "requires an Active-Filtered solver"),
    ]
    with tempfile.TemporaryDirectory(dir=args.work_dir) as temp:
        for name, settings, files, error in cases:
            folder = Path(temp) / name
            shutil.copytree(examples / ("classical" if name == "off_route" else "active_filtered_generic"), folder)
            (folder / "evaluation").mkdir(exist_ok=True)
            (folder / "output/bit").mkdir(exist_ok=True)
            (folder / "output/CalcData.csv").write_text("0;0;0;0;0;0;0;\n1;0;0;0;0;0;0;\n")
            with (folder / "nanokmc.in").open("a") as cfg:
                cfg.write('\nCoreTopology="SC";\n')
                for key, value in settings.items():
                    cfg.write(f'{key}="{value}";\n')
            for filename, value in files.items():
                (folder / filename).write_text(value)
            proc = subprocess.run([str(exe), str(folder)], capture_output=True, encoding="utf-8",
                                  errors="replace", timeout=30)
            console = proc.stdout + proc.stderr
            if proc.returncode != (2 if error else 0) or (error and error not in console):
                raise RuntimeError(f"{name}: exit {proc.returncode}\n{console[-3000:]}")
    print(json.dumps({"passed": len(cases), "cases": [case[0] for case in cases]}))


if __name__ == "__main__":
    main()
