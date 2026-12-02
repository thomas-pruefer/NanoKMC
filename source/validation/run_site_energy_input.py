"""Exercise the site-field option alone through the NanoKMC executable."""

import argparse
import json
import shutil
import subprocess
import tempfile
from pathlib import Path

EXAMPLES = Path(__file__).resolve().parents[1] / "examples"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", required=True, type=Path)
    args = parser.parse_args()
    exe = args.exe.resolve()
    valid = " # sparse field\n0 0 0 0 -0.25  # one species only\n0 0 0 1 0\n"
    # Empty and incomplete fields exercise zero defaults. Kinetics with a
    # nonzero field are verified independently by run_core_policy_oracle.py.
    cases = [
        ("empty", "active_filtered_generic", "", None),
        ("sparse", "active_filtered_generic", valid, None),
        ("binary", "active_filtered_binary_nn", valid, None),
        ("missing", "active_filtered_generic", None, "cannot open site energy file"),
        ("duplicate", "active_filtered_generic", valid + "0 0 0 1 -1\n", "duplicate site/species"),
        ("gap", "active_filtered_generic", "0 0 1 1 2\n", "does not contain a lattice site"),
        ("outside", "active_filtered_generic", "-1 0 0 0 1\n", "does not contain a lattice site"),
        ("species", "active_filtered_generic", "0 0 0 2 42\n", "invalid site-energy species"),
        ("incomplete", "active_filtered_generic", "0 0 0 0.5\n", "expected x y z species energy"),
        ("fractional", "active_filtered_generic", "0.0 0 0 0 1\n", "coordinates must be integers"),
        ("nonfinite", "active_filtered_generic", "0 0 0 0 inf\n", "site energy must be finite"),
        ("overflow", "active_filtered_generic", "0 0 0 0 1e1000\n", "site energy must be finite"),
        ("trailing", "active_filtered_generic", "0 0 0 1 2 extra\n", "unexpected trailing"),
        ("off_route", "classical", valid, "require an Active-Filtered solver"),
    ]
    with tempfile.TemporaryDirectory() as temp:
        for label, example, data, error in cases:
            folder = Path(temp) / label
            shutil.copytree(EXAMPLES / example, folder)
            with (folder / "nanokmc.in").open("a") as config:
                config.write('\nSiteEnergiesFile="field.txt";\n')
            if data is not None:
                (folder / "field.txt").write_text(data)
            (folder / "evaluation").mkdir(exist_ok=True)
            (folder / "output/bit").mkdir(exist_ok=True)
            (folder / "output/CalcData.csv").write_text("0;0;0;0;0;0;0;\n1;0;0;0;0;0;0;\n")
            run = subprocess.run([str(exe), str(folder)], cwd=folder,
                                 capture_output=True, encoding="utf-8", errors="replace", timeout=20)
            output = run.stdout + run.stderr
            if (run.returncode != (2 if error else 0)) or (error and error not in output):
                raise RuntimeError(f"{label}: return code {run.returncode}\n{output[-2000:]}")
    print(json.dumps({"passed": len(cases), "cases": [case[0] for case in cases]}))


if __name__ == "__main__":
    main()
