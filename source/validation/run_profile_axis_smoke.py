#!/usr/bin/env python3
"""Validate configurable axes for the public spatial-composition profiles."""
from __future__ import annotations

import argparse
import csv
import shutil
import subprocess
import tempfile
import sys
from pathlib import Path

if __name__ == "__main__":
    sys.dont_write_bytecode = True
from fixture_workspace import copy_case

ROOT = Path(__file__).resolve().parents[1]
EXAMPLE = ROOT / "examples" / "output_features"


def main() -> int:
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", type=Path, default=ROOT / "build" / "nanokmc")
    parser.add_argument("--work-dir", type=Path, help="Parent for a fresh fixture directory")
    args = parser.parse_args()
    exe = args.exe.resolve()
    if not exe.exists():
        raise SystemExit(f"NanoKMC executable not found: {exe}")

    if args.work_dir is not None:
        args.work_dir.mkdir(parents=True, exist_ok=True)
    run_dir = Path(tempfile.mkdtemp(prefix="axes_", dir=args.work_dir)).resolve()
    print(f"Validation work directory: {run_dir}", flush=True)
    copy_case(EXAMPLE, run_dir)
    (run_dir / "evaluation").mkdir(exist_ok=True)
    (run_dir / "output" / "bit").mkdir(parents=True, exist_ok=True)
    shutil.copy2(run_dir / "output" / "CalcData.template.csv",
                 run_dir / "output" / "CalcData.csv")

    input_path = run_dir / "nanokmc.in"
    text = input_path.read_text(encoding="utf-8")
    text = text.replace('AxialCompositionProfileAxis="X";',
                        'AxialCompositionProfileAxis="Y";')
    text = text.replace('CylindricalCompositionProfileAxis="X";',
                        'CylindricalCompositionProfileAxis="Z";')
    input_path.write_text(text, encoding="utf-8")

    print("[profile-axis-smoke] axial=Y cylindrical=Z")
    cp = subprocess.run([str(exe), str(run_dir)], cwd=run_dir)
    if cp.returncode != 0:
        print(f"PROFILE AXIS VALIDATION: FAIL - process exited with {cp.returncode}")
        return 1

    checks = [
        (run_dir / "evaluation" / "AxialCompositionProfile" / "axis_Y.csv", "Y"),
        (run_dir / "evaluation" / "CylindricalCompositionProfile" / "axis_Z.csv", "Z"),
    ]
    errors: list[str] = []
    for path, expected_axis in checks:
        if not path.is_file() or path.stat().st_size == 0:
            errors.append(f"missing or empty: {path.relative_to(run_dir)}")
            continue
        with path.open(newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f, delimiter=";"))
        if not rows:
            errors.append(f"no data rows: {path.relative_to(run_dir)}")
            continue
        axes = {row.get("axis") for row in rows}
        if axes != {expected_axis}:
            errors.append(
                f"wrong axis values in {path.relative_to(run_dir)}: {sorted(axes)}"
            )

    if errors:
        print("\nPROFILE AXIS VALIDATION: FAIL")
        for error in errors:
            print(" -", error)
        return 1

    print("\nPROFILE AXIS VALIDATION: PASS")
    print(" - AxialCompositionProfileAxis=Y")
    print(" - CylindricalCompositionProfileAxis=Z")
    shutil.rmtree(run_dir, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
