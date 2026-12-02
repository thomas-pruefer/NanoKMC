#!/usr/bin/env python3
"""Sequential six-solver NanoKMC benchmark used for release verification.

This script intentionally benchmarks only the six public solvers in this
repository. It does not replace the cross-software benchmark campaign used by
the paper.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
# In the staged source layout the CMake project and archive tools share a checkout.
CHECKOUT = ROOT.parent if ROOT.name == "source" and (ROOT.parent / "tools/archive_adapter.py").is_file() else ROOT
CASES = {
    "classical": "KMCClassical",
    "active_filtered_binary_nn": "KMCActiveFilteredBinaryNN",
    "active_filtered_generic": "KMCActiveFilteredGeneric",
    "partial_filter_optimized": "KMCPartialFilterOptimized",
    "rate_category_optimized": "KMCRateCategoryOptimized",
    "exact_class_optimized": "KMCExactClassOptimized",
}
DEFAULT_CHECKPOINTS = [0, 10, 30, 100, 300, 1000, 3000, 10000, 30000, 100000]
TIMING_FIELDS = {"TimeMsCumulative", "EvolutionWallSecondsCumulative"}


def input_text(system_id: str, k: int, mcs: int, seed: int,
               x_a: float, kt: float) -> str:
    return f'''// NanoKMC public internal benchmark\nSystemID="{system_id}";\nSeed={seed};\nSeedStart={seed};\nSeedEnd={seed};\nSeedStep=1;\nNSpecies=2;\nknx={k};\nkny={k};\nknz={k};\nlc=0.4338;\nkT={kt};\nSpeciesName(1)="A";\nSpeciesName(2)="B";\nSpeciesColor(1)="[255,0,0]";\nSpeciesColor(2)="[0,0,255]";\nRasmolSpeciesPlot(1)=1;\nRasmolSpeciesPlot(2)=1;\nEvalParam=" Benchmark ";\nSysEvalParam=" ";\nIndex="StrCalcSystemID_IntCalcT_IntSysEB_IntSysdE_IntCalcSeed";\nT={mcs};\nEB=1.0;\ndE=0.0;\nE01=0.0;\nf01=1.0;\nEa=1.0;\ndev=0.0;\nclvl={x_a};\nFluence=0;\n'''


def prepare_case(base: Path, name: str, sid: str, args, checkpoints) -> Path:
    d = base / name
    d.mkdir()
    (d / "output" / "bit").mkdir(parents=True)
    (d / "evaluation").mkdir()
    (d / "nanokmc.in").write_text(
        input_text(sid, args.k, args.mcs, args.seed, args.xa, args.kt),
        encoding="utf-8",
    )
    calc = "".join(f"{x};0;0;0;0;0;0;\n" for x in checkpoints)
    (d / "output" / "CalcData.csv").write_text(calc, encoding="utf-8")
    (d / "output" / "CalcData.template.csv").write_text(calc, encoding="utf-8")
    return d


def read_rows(path: Path):
    with path.open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f, delimiter=";")
        if not reader.fieldnames or len(reader.fieldnames) != len(set(reader.fieldnames)):
            raise ValueError(f"{path}: missing or duplicate observation columns")
        rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f"{path}: observation row width differs from its header")
    return rows


def check_targets(rows, checkpoints, name):
    try:
        targets = [int(row["CalcDataStep"]) for row in rows]
    except (KeyError, TypeError, ValueError) as error:
        raise ValueError(f"{name}: missing or invalid requested CalcDataStep") from error
    if targets != checkpoints:
        raise ValueError(f"{name}: expected CalcDataStep {checkpoints}, found {targets}")


def compare_active(generic, binary, checkpoints):
    check_targets(generic, checkpoints, "Generic")
    check_targets(binary, checkpoints, "BinaryNN")
    for i, (g, b) in enumerate(zip(generic, binary)):
        for key in set(g) | set(b):
            if key in TIMING_FIELDS:
                continue
            if g.get(key) != b.get(key):
                return False, f"row {i}, field {key}: {g.get(key)} != {b.get(key)}"
    return True, ""


def executable_identity(exe: Path, receipt: Path | None):
    digest = hashlib.sha256(exe.read_bytes()).hexdigest()
    identity = {"path": str(exe), "sha256": digest, "compiler_settings": "unknown"}
    if receipt is not None:
        data = receipt.read_bytes()
        record = json.loads(data)
        if not isinstance(record, dict) or record.get("sha256") != digest:
            raise ValueError(f"Build receipt does not match the selected executable: {receipt}")
        flags = record.get("options_per_native_unit")
        if not isinstance(flags, dict) or not flags or not all(
            isinstance(unit, str) and isinstance(options, list) and options
            and all(isinstance(option, str) for option in options)
            for unit, options in flags.items()
        ):
            raise ValueError(f"Build receipt lacks per-unit compiler settings: {receipt}")
        identity.update(compiler_settings="from hash-matched receipt",
                        options_per_native_unit=flags, receipt_path=str(receipt.resolve()),
                        receipt_sha256=hashlib.sha256(data).hexdigest())
    return identity


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--exe", type=Path, default=ROOT / "build" / "nanokmc")
    ap.add_argument("--k", type=int, choices=[5, 6], default=5)
    ap.add_argument("--mcs", type=int, default=100000)
    ap.add_argument("--seed", type=int, default=12345)
    ap.add_argument("--xa", type=float, default=0.10)
    ap.add_argument("--kt", type=float, default=0.75)
    ap.add_argument("--output-dir", type=Path, help="Fresh directory for this comparison")
    ap.add_argument("--build-receipt", type=Path, help="Optional trusted build identity JSON for --exe")
    args = ap.parse_args()
    exe = args.exe.resolve()
    if not exe.is_file():
        raise SystemExit(f"Executable not found: {exe}")
    if args.mcs < 0:
        ap.error("--mcs must be nonnegative")
    checkpoints = [x for x in DEFAULT_CHECKPOINTS if x <= args.mcs]
    if checkpoints[-1] != args.mcs:
        checkpoints.append(args.mcs)
    identity = executable_identity(exe, args.build_receipt)
    tag = f"k{args.k}_xA{args.xa!r}_T{args.kt!r}_{args.mcs}mcs_seed{args.seed}"
    base = (args.output_dir or Path.cwd() / "benchmark" / "results" / tag).resolve()
    if base == CHECKOUT or CHECKOUT in base.parents:
        ap.error(f"Results must be outside the source checkout {CHECKOUT}. Choose a fresh --output-dir.")
    try:
        base.mkdir(parents=True, exist_ok=False)
    except FileExistsError:
        ap.error(f"Results directory already exists: {base}. Choose a fresh --output-dir.")

    summary = []
    all_rows = {}
    for name, sid in CASES.items():
        case = prepare_case(base, name, sid, args, checkpoints)
        print(f"[benchmark] {name}")
        cp = subprocess.run([str(exe), str(case)], cwd=case)
        if cp.returncode != 0:
            return cp.returncode
        rows = read_rows(case / "evaluation" / "Benchmark.csv")
        check_targets(rows, checkpoints, name)
        all_rows[name] = rows
        last = rows[-1]
        accepted = sum(int(float(r["NAcceptedRecord"])) for r in rows)
        selected = sum(int(float(r["NJumpsRecord"])) for r in rows)
        sec = float(last["EvolutionWallSecondsCumulative"])
        summary.append({
            "case": name,
            "system_id": sid,
            "evolution_wall_seconds": sec,
            "selected_or_proposed_events": selected,
            "executed_exchanges": accepted,
            "microseconds_per_executed_exchange": sec * 1e6 / accepted if accepted else 0.0,
            "final_interface_bond_fraction": float(last["InterfaceDensityFCC"]),
            "final_common_mcs_exact": float(last["CommonMCSExact"]),
            "total_atoms": int(float(last["TotalAtoms"])),
        })

    ok, detail = compare_active(
        all_rows["active_filtered_generic"],
        all_rows["active_filtered_binary_nn"],
        checkpoints,
    )
    if hashlib.sha256(exe.read_bytes()).hexdigest() != identity["sha256"]:
        raise ValueError(f"Executable changed during the comparison: {exe}")

    out_csv = base / "performance_summary.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summary[0]))
        w.writeheader(); w.writerows(summary)

    by = {r["case"]: r for r in summary}
    ratios = {
        "classical_over_binary_runtime": by["classical"]["evolution_wall_seconds"] /
                                         by["active_filtered_binary_nn"]["evolution_wall_seconds"],
        "generic_over_binary_runtime": by["active_filtered_generic"]["evolution_wall_seconds"] /
                                       by["active_filtered_binary_nn"]["evolution_wall_seconds"],
        "partial_over_binary_runtime": by["partial_filter_optimized"]["evolution_wall_seconds"] /
                                       by["active_filtered_binary_nn"]["evolution_wall_seconds"],
        "rate_category_over_binary_runtime": by["rate_category_optimized"]["evolution_wall_seconds"] /
                                               by["active_filtered_binary_nn"]["evolution_wall_seconds"],
        "exact_over_binary_runtime": by["exact_class_optimized"]["evolution_wall_seconds"] /
                                     by["active_filtered_binary_nn"]["evolution_wall_seconds"],
        "active_backend_same_seed_equivalent": ok,
        "active_backend_mismatch_detail": detail,
    }
    (base / "comparison.json").write_text(json.dumps(ratios, indent=2), encoding="utf-8")
    (base / "metadata.json").write_text(json.dumps({
        "k": args.k, "x_A": args.xa, "kT": args.kt, "target_mcs": args.mcs,
        "seed": args.seed, "run_policy": "sequential", "metadata_schema": 2,
        "requested_checkpoints": checkpoints, "executable": identity,
    }, indent=2), encoding="utf-8")

    print("\nInternal comparison complete")
    for r in summary:
        print(f"  {r['system_id']}: {r['evolution_wall_seconds']:.6g} s")
    print(f"  Generic/BinaryNN same-seed non-timing equivalence: {'PASS' if ok else 'FAIL'}")
    print(f"Results: {base}")
    return 0 if ok else 1


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError) as error:
        raise SystemExit(str(error))
