# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Link the native lifetime probe with an existing GNU/Clang stage build and run it."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--build", type=Path, required=True, help="stage build with compile_commands.json")
    cli.add_argument("--out", type=Path, required=True, help="fresh result directory")
    args = cli.parse_args()
    build = args.build.resolve(strict=True)
    source = Path(__file__).resolve().parents[1]
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    commands = json.loads((build / "compile_commands.json").read_text(encoding="utf-8"))
    units = {source / "src" / f for f in ["SystemClass.cpp", "SystemClassEval.cpp", "CalcClass.cpp", "RunDirectory.cpp"]}
    selected = [row for row in commands if Path(row["file"]).resolve() in units]
    if len(selected) != len(units) or {Path(row["file"]).resolve() for row in selected} != units:
        cli.error("build objects must belong to this stage's source")
    objects = [Path(row["output"]).resolve(strict=True) for row in selected]
    cache = (build / "CMakeCache.txt").read_text(encoding="utf-8")
    compiler = Path(re.search(r"^CMAKE_CXX_COMPILER:[^=]+=(.+)$", cache, re.M)[1]).resolve(strict=True)
    # Carry through ABI, language, optimization and diagnostic instrumentation.
    flags = [opt for opt in selected[0]["command"].split()
             if opt.startswith(("-std=", "-O", "-g", "-DNDEBUG", "-D_GLIBCXX_", "-f", "-m"))]
    test = source / "validation/test_lifecycle.cpp"
    work = Path(tempfile.mkdtemp(prefix="lifecycle_", dir=build))
    executable = work / ("test_lifecycle.exe" if os.name == "nt" else "test_lifecycle")
    env = os.environ.copy()
    env.update(PATH=str(compiler.parent) + os.pathsep + env["PATH"],
               TEMP=str(work), TMP=str(work), TMPDIR=str(work))
    argv = [compiler, *flags, "-I", source / "src", test, *objects, "-o", executable]
    receipt = {"stage_source": str(source), "build": str(build), "compiler_sha256": digest(compiler),
               "test_sha256": digest(test), "object_hashes": {obj.name: digest(obj) for obj in objects},
               "compile_command": list(map(str, argv)), "work": str(work), "status": "failed"}
    try:
        with (out / "compile.log").open("x") as log:
            subprocess.run(argv, cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT, check=True, timeout=120)
        receipt["executable_sha256"] = digest(executable)
        with (out / "lifecycle.log").open("x") as log:
            subprocess.run([executable], cwd=work, env=env, stdout=log, stderr=subprocess.STDOUT,
                           check=True, timeout=60)
        lines = (out / "lifecycle.log").read_text(encoding="utf-8").splitlines()
        expected = ("constructor", "grid", "identity", "schedule", "cluster")
        if not all(f"{check} passed" in lines for check in expected):
            raise ValueError("incomplete lifetime checks")
        receipt.update(status="passed", checks=expected)
    finally:
        (out / "lifecycle.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Native lifetime checks passed: {out}")


if __name__ == "__main__":
    main()
