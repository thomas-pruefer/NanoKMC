#!/usr/bin/env python3
"""Validate the two controlled limiting cases of KMCRateCategoryOptimized.

M=8 must reproduce the Exact-Class solver trajectory for the bundled binary-NN
model (apart from diagnostics that count the residual-probability evaluation).
M=1 is checked as a structurally active single-majorant population with residual
rejection and exact structural bond accounting.
"""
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
TIMING_FIELDS = {"TimeMsCumulative", "EvolutionWallSecondsCumulative"}
DIAGNOSTIC_FIELDS = {
    "ProbabilityEvaluationCountRecord",
    "ProbabilityEvaluationsPerAccepted",
    "ProbabilityEvaluationFraction",
}


def read_rows(path: Path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f, delimiter=";"))


def prepare_from_example(run_root: Path, example: str, name: str) -> Path:
    src = ROOT / "examples" / example
    dst = run_root / name
    copy_case(src, dst)
    (dst / "evaluation").mkdir(exist_ok=True)
    (dst / "output" / "bit").mkdir(parents=True, exist_ok=True)
    shutil.copy2(dst / "output" / "CalcData.template.csv", dst / "output" / "CalcData.csv")
    return dst


def run(exe: Path, case: Path) -> list[dict[str, str]]:
    cp = subprocess.run([str(exe), str(case)], cwd=case)
    if cp.returncode != 0:
        raise RuntimeError(f"{case.name}: executable returned {cp.returncode}")
    return read_rows(case / "evaluation" / "Benchmark.csv")


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", type=Path, default=ROOT / "build" / "nanokmc")
    ap.add_argument("--work-dir", type=Path, help="Parent for a fresh fixture directory")
    args = ap.parse_args()
    exe = args.exe.resolve()
    if not exe.exists():
        raise SystemExit(f"NanoKMC executable not found: {exe}")

    if args.work_dir is not None:
        args.work_dir.mkdir(parents=True, exist_ok=True)
    run_root = Path(tempfile.mkdtemp(prefix="categories_", dir=args.work_dir)).resolve()
    print(f"Validation work directory: {run_root}", flush=True)

    exact_case = prepare_from_example(run_root, "exact_class_optimized", "exact")
    m8_case = prepare_from_example(run_root, "rate_category_optimized", "rate_M8")
    text = (m8_case / "nanokmc.in").read_text(encoding="utf-8")
    text = text.replace("RateCategoryCount=4;", "RateCategoryCount=8;")
    (m8_case / "nanokmc.in").write_text(text, encoding="utf-8")

    exact = run(exe, exact_case)
    m8 = run(exe, m8_case)
    if len(exact) != len(m8):
        print("RATE-CATEGORY LIMIT VALIDATION: FAIL")
        print(" - M=8 / Exact-Class row-count mismatch")
        return 1

    ignored = TIMING_FIELDS | DIAGNOSTIC_FIELDS
    for i, (a, b) in enumerate(zip(exact, m8)):
        for key in set(a) | set(b):
            if key in ignored:
                continue
            if a.get(key) != b.get(key):
                print("RATE-CATEGORY LIMIT VALIDATION: FAIL")
                print(f" - M=8 differs from Exact-Class at row {i}, {key}: {b.get(key)} != {a.get(key)}")
                return 1

    m1_case = prepare_from_example(run_root, "rate_category_optimized", "rate_M1")
    text = (m1_case / "nanokmc.in").read_text(encoding="utf-8")
    text = text.replace("RateCategoryCount=4;", "RateCategoryCount=1;")
    (m1_case / "nanokmc.in").write_text(text, encoding="utf-8")
    m1 = run(exe, m1_case)
    saw_rejection = False
    for i, row in enumerate(m1):
        if row["BondNumberInternal"] != row["UnequalBondCount"]:
            print("RATE-CATEGORY LIMIT VALIDATION: FAIL")
            print(f" - M=1 bond recount mismatch at row {i}")
            return 1
        jumps = int(float(row["NJumpsRecord"]))
        accepted = int(float(row["NAcceptedRecord"]))
        inactive = int(float(row["InactiveRejectedCountRecord"]))
        if inactive != 0:
            print("RATE-CATEGORY LIMIT VALIDATION: FAIL")
            print(f" - M=1 produced structural null proposals at row {i}")
            return 1
        saw_rejection |= jumps > accepted
    if not saw_rejection:
        print("RATE-CATEGORY LIMIT VALIDATION: FAIL")
        print(" - M=1 showed no residual energetic rejection")
        return 1

    print("RATE-CATEGORY LIMIT VALIDATION: PASS")
    print(" - M=8 reproduced Exact-Class non-timing/non-diagnostic outputs")
    print(" - M=1 retained one active population with residual rejection")
    print(" - structural unlike-bond accounting remained exact")
    shutil.rmtree(run_root, ignore_errors=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
