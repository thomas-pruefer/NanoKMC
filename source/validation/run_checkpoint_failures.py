# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Exercise failed checkpoint publication and restart through the native CLI."""

import argparse
import csv
import hashlib
import io
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile
import zipfile

from run_box_geometry import setup, snapshot


SCHEDULE = Path("output/CalcData.csv")
ARCHIVE = Path("output/bit/data.zip")
SCIENTIFIC = ("CommonMCSExact", "AtomNumber0", "AtomNumber1", "NJumpsRecord",
              "NAcceptedRecord", "UnequalBondCount", "BondNumberInternal",
              "ProbabilityEvaluationCountRecord", "ActiveTableUpdatesRecord")


def require(condition, detail):
    if not condition:
        raise AssertionError(detail)


def invoke(exe, case, env, name, error=None):
    result = subprocess.run([str(exe), str(case)], cwd=case,
                            env={**env, "NANOKMC_CASE_NATIVE": str(case)},
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                            timeout=30, text=True, errors="replace")
    (case / (name + ".log")).write_text(result.stdout, encoding="utf-8")
    if error is None:
        require(result.returncode == 0, result.stdout[-1600:])
    else:
        require(result.returncode == 2 and error.lower() in result.stdout.lower(),
                (name, result.returncode, error, result.stdout[-1600:]))
    return result.stdout


def final_state(case):
    data, geometry = snapshot(case, 5)
    with (case / "evaluation/Benchmark.csv").open(newline="") as stream:
        terminal = list(csv.DictReader(stream, delimiter=";"))[-1]
    require(int(terminal["StepCount"]) == 5 and int(terminal["NAcceptedRecord"]) > 0,
            (case, terminal))
    return {"packed_occupation_sha256": hashlib.sha256(data).hexdigest(), "geometry": geometry,
            **{key: terminal[key] for key in SCIENTIFIC}}


def recovery_point(case, exact):
    # Compare scientific payloads. Archive timestamps and compression may change.
    with zipfile.ZipFile(case / ARCHIVE) as outer:
        require(outer.testzip() is None, "invalid outer archive")
        with zipfile.ZipFile(io.BytesIO(outer.read("output/bit/00000002.zip"))) as inner:
            require(inner.testzip() is None, "invalid packed checkpoint")
            parts = {"packed": inner.read("00000002.dat"), "geometry": inner.read("00000002.geometry")}
        if exact:
            parts["exact_sidecar"] = outer.read("output/bit/00000002.attempt")
    return {field: hashlib.sha256(data).hexdigest() for field, data in parts.items()}


def append_target(case):
    with (case / SCHEDULE).open("a", encoding="ascii") as stream:
        stream.write("5;0;0;0;0;0;0;\n")


def archive_fault(work, env, after_consolidation=False):
    # Ordinary checkpoints use the positive control's archiver. For the later
    # fault, allow -0 to complete, then block the output metadata rename.
    shim = work / ("block-rename" if after_consolidation else "fail-final-zip")
    shim.mkdir()
    if os.name == "nt":
        real = shutil.which("zip.cmd", path=env["PATH"])
        require(real, "Windows tests need the stage's archive helpers")
        lines = ["@echo off"]
        if not after_consolidation:
            lines.append('if "%~1"=="-0" exit /b 37')
        lines.extend([f'call "{real}" %*', "if errorlevel 1 exit /b %errorlevel%"])
        if after_consolidation:
            lines.append('if "%~1"=="-0" ren evaluation\\eval.sce.tmp eval.sce.held')
        (shim / "zip.cmd").write_text("\n".join(lines) + "\nexit /b %errorlevel%\n")
    else:
        real = shutil.which("zip", path=env["PATH"])
        require(real, "zip required")
        script = shim / "zip"
        lines = ["#!/bin/sh", "set -e"]
        if not after_consolidation:
            lines.append('if [ "$1" = "-0" ]; then exit 37; fi')
        lines.append(shlex.quote(real) + ' "$@"')
        if after_consolidation:
            lines.append('if [ "$1" = "-0" ]; then mv evaluation/eval.sce.tmp evaluation/eval.sce.held; fi')
        script.write_text("\n".join(lines) + "\n")
        script.chmod(0o755)
    return {**env, "PATH": str(shim) + os.pathsep + env["PATH"]}


def exercise(exe, work):
    env = dict(os.environ)
    if os.name == "nt":
        helpers = exe.parent / "nanokmc_io/tools"
        if not (helpers / "archive_adapter.py").is_file():
            helpers = Path(__file__).resolve().parents[2] / "tools"
        require((helpers / "archive_adapter.py").is_file(), "missing stage archive helper")
        env["PATH"] = os.pathsep.join((str(helpers), str(Path(sys.executable).parent), env["PATH"]))
    broken_zip_env = archive_fault(work, env)
    rename_env = archive_fault(work, env, after_consolidation=True)
    results = {}
    for exact in (True, False):
        clock = "exact" if exact else "mean"
        prefix = work / (clock + "-through-2")
        setup(prefix, "SC", "Generic", (5, 6, 7), final=2)
        if exact:
            with (prefix / "nanokmc.in").open("a") as cfg:
                cfg.write("\nAttemptClock=exact;\nParticleTracking=off;\n")
        control = work / (clock + "-control")
        shutil.copytree(prefix, control)
        if exact:
            # Same microscopic path in one process through all three targets.
            append_target(control)
            invoke(exe, control, env, "uninterrupted")
        invoke(exe, prefix, env, "create")
        if not exact:
            # Mean-clock restart has no saved RNG state. Compare two identical
            # restarts from 2 MCS, with the same initialization and schedule.
            invoke(exe, control, env, "create")
            append_target(control)
            invoke(exe, control, env, "continue")
        reference = final_state(control)
        old = recovery_point(prefix, exact)
        probes = [("final-archiver", None, "data.zip")]
        if exact:
            probes.extend([
                ("packed-write", "00000005.dat", "00000005.dat"),
                ("metadata-write", "00000005.geometry", "00000005.geometry"),
                ("exact-sidecar", "output/bit/00000005.attempt.tmp", "00000005.attempt"),
                ("exact-sidecar-rename", "output/bit/00000005.attempt", "could not publish"),
                ("schedule-write", "output/CalcData.csv.tmp", "CalcData.csv"),
                ("metadata-rename", None, "eval.sce"),
            ])
        for fault, filename, diagnostic in probes:
            name = f"{clock}-{fault}"
            case = work / name
            shutil.copytree(prefix, case)
            append_target(case)
            schedule = (case / SCHEDULE).read_bytes()
            if filename:
                (case / filename).mkdir()
            fault_env = {"final-archiver": broken_zip_env, "metadata-rename": rename_env}.get(fault, env)
            text = invoke(exe, case, fault_env, "failure", error=diagnostic)
            if fault in ("packed-write", "metadata-write"):
                require(not any("Bitfile saved:" in line and "00000005" in line for line in text.splitlines()),
                        "reported an incomplete checkpoint as saved")
            if fault == "final-archiver":
                require("Bitfiles zipped" not in text, "reported a failed consolidation as complete")
            require((case / SCHEDULE).read_bytes() == schedule, f"{name} advanced the saved schedule")
            require(recovery_point(case, exact) == old, f"{name} damaged the earlier checkpoint")
            if fault == "metadata-rename":
                with zipfile.ZipFile(case / ARCHIVE) as outer:
                    require("output/bit/00000005.attempt" in outer.namelist(), "archive did not advance")
                (case / "evaluation/eval.sce.held").unlink()
            if filename:
                (case / filename).rmdir()
            retry = invoke(exe, case, env, "retry")
            if exact:
                require("Restored exact attempt clock" in retry, "retry skipped exact continuation")
            actual = final_state(case)
            require(actual == reference, (name, actual, reference))
            results[name] = {"failure_exit": 2, "prior_checkpoint_sha256": old,
                             "schedule_preserved": True, "retry_exit": 0, "terminal": actual}
        if exact:
            invalid = work / "invalid-checkpoint-model"
            shutil.copytree(prefix, invalid)
            append_target(invalid)
            cfg = invalid / "nanokmc.in"
            cfg.write_text(cfg.read_text().replace("kT=1.0;", "kT=0.5;"))
            invoke(exe, invalid, env, "failure", error="checkpoint does not match")
            require(recovery_point(invalid, True) == old, "invalid startup changed the recovery point")
            results["exact-model-mismatch"] = {"failure_exit": 2, "prior_checkpoint_sha256": old}

    invalid = work / "invalid-startup"
    setup(invalid, "SC", "Generic", (5, 6, 7))
    (invalid / SCHEDULE).write_text("0;bad;0;0;0;0;0;\n")
    invoke(exe, invalid, env, "failure", error="Invalid integer in output/CalcData.csv")
    require(not (invalid / ARCHIVE).exists(), "invalid startup published a checkpoint")
    results["invalid-startup"] = {"failure_exit": 2}
    # An absorbing single-species state reaches this time without Monte Carlo
    # work. The new consolidation mask must include names starting with '1'.
    wide = work / "nonzero-leading-digit"
    setup(wide, "SC", "Generic", (5, 6, 7), final=10_000_000)
    with (wide / "nanokmc.in").open("a") as cfg:
        cfg.write("\nSpeciesFractions=0 1;\n")
    invoke(exe, wide, env, "complete")
    require(snapshot(wide, 0) == snapshot(wide, 10_000_000), "missing or altered absorbing checkpoint")
    results["large-checkpoint-name"] = {"target_mcs": 10_000_000, "identical_to_initial": True}
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--work-dir", required=True, type=Path)
    args = parser.parse_args()
    base = args.work_dir.resolve()
    base.mkdir(parents=True, exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="checkpoint-", dir=base))
    results = exercise(args.exe.resolve(strict=True), work)
    (work / "results.json").write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
    print(f"{len(results)} checkpoint and recovery checks passed: {work}")


if __name__ == "__main__":
    main()
