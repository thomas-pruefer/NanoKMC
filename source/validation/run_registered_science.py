# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Run a registered scientific oracle with fresh inputs in the selected build tree."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("check", choices=("replay", "geometry", "counts"))
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--probe", type=Path)
    parser.add_argument("--work-dir", type=Path, required=True)
    args = parser.parse_args()
    source = Path(__file__).resolve().parents[1]
    exe = args.exe.resolve(strict=True)
    args.work_dir.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(dir=args.work_dir, prefix=args.check + "_")).resolve()
    print(run, flush=True)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    if os.name == "nt":
        env["PATH"] = os.pathsep.join((str(exe.parent / "nanokmc_io/tools"),
                                       str(Path(sys.executable).parent), env["PATH"]))
    python = [sys.executable, "-B"]
    if args.check == "counts":
        fixture = run / "ternary.dat"
        subprocess.run([*python, source / "scripts/make_ternary_count_example.py", fixture],
                       cwd=run, env=env, check=True)
        argv = [exe, fixture, run / "invalid"]
    elif args.check == "geometry":
        argv = [*python, source / "validation/run_box_geometry.py", "--exe", exe, "--output", run / "cases"]
    else:
        if args.probe is None:
            parser.error("replay requires the production-linked energy probe")
        argv = [*python, source / "validation/run_core_policy_oracle.py", "--exe", exe, "--out", run,
                "--energy-probe", args.probe.resolve(strict=True)]
    subprocess.run(argv, cwd=run, env=env, check=True)


if __name__ == "__main__":
    main()
