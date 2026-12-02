"""Run or replay the E02 coarsening study and compare its scientific records."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

EXAMPLE = Path(__file__).resolve().parent

def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))

def verify_runs(runs, reference, exact, worker):
    found = {p.name for p in runs.glob("L*_r*") if p.is_dir()}
    if found != set(reference):
        raise ValueError(f"Different ensemble membership: expected {sorted(reference)}, got {sorted(found)}")
    checked = 0
    for case, expected in sorted(reference.items()):
        folder = runs / case
        metadata = read_json(folder / "run.json")
        frame_size = expected["site_count"]
        if (metadata["clock"] != "exact_mcs" or metadata["status"] != "completed"
            or metadata["site_count"] != frame_size or metadata["seed"] != expected["kinetic_seed"]
            or metadata["worker"]["sha256"] != (worker or metadata["executable_sha256"])):
            raise ValueError(f"{case}: worker clock, site count or completion differs")
        with (folder / "observations.csv").open(newline="", encoding="utf-8-sig") as file:
            rows = list(csv.DictReader(file))
        if len(rows) != len(expected["frames"]):
            raise ValueError(f"{case}: incomplete observation schedule")
        with (folder / "occupations.u8").open("rb") as stream:
            for index, (row, frame) in enumerate(zip(rows, expected["frames"])):
                actual = stream.read(frame_size)
                fields = {"actual_attempts": "attempts", "accepted_exchanges": "accepted",
                          "selected_proposals": "eligible_proposals", "unlike_edges": "unlike_bonds",
                          "target_mcs": "mcs"}
                if (any(int(row[key]) != frame[value] for key, value in fields.items() if exact or value in ("attempts","mcs"))
                    or int(row["eligible_edges"]) != int(row["unlike_edges"])
                    or int(row["observation_index"]) != index or int(row["frame_offset_bytes"]) != index * frame_size
                    or float(row["actual_mcs"]) != frame["mcs"] or int(row["count_0"]) != frame_size // 2
                    or int(row["count_1"]) != frame_size // 2 or len(actual) != frame_size
                    or actual.count(0) != frame_size // 2 or actual.count(1) != frame_size // 2
                    or (exact or index==0) and hashlib.sha256(actual).hexdigest() != frame["frame_sha256"]):
                    raise ValueError(f"{case}: scientific mismatch at observation {index}")
                checked += 1
            if stream.read(1):
                raise ValueError(f"{case}: trailing frame data")
    return checked

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("quick", "full", "figures"), required=True)
    parser.add_argument("--worker", type=Path, help="Ordinary worker in its extracted researcher distribution")
    parser.add_argument("--data", type=Path, help="Extracted research data, or its runs directory")
    parser.add_argument("--output", type=Path, required=True, help="Fresh working directory")
    parser.add_argument("--check-reference", action="store_true", help="Compare the seeded trajectory with the archived reference")
    args = parser.parse_args()
    if args.mode == "figures" and not args.data:
        parser.error("Figures mode requires the saved ensemble (--data).")
    if args.mode != "figures" and not args.worker:
        parser.error("Numerical modes require --worker.")
    out = args.output.resolve()
    data = args.data.resolve(strict=True) if args.data else None
    worker = args.worker.resolve(strict=True) if args.worker else None
    if data and (out == data or out.is_relative_to(data)):
        parser.error("Choose output outside the archived inputs.")
    out.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1", MPLBACKEND="Agg", MPLCONFIGDIR=str(out / ".mpl-cache"))
    steps = {}
    def run(script, *arguments):
        start = time.perf_counter()
        subprocess.run([sys.executable, "-B", str(EXAMPLE / script), *map(str, arguments)],
                       check=True, env=env, cwd=out)
        steps[script] = time.perf_counter() - start
    if args.mode == "figures":
        runs = data / "runs" if (data / "runs").is_dir() else data
    else:
        folder = out / "acquisition"
        plan = "quick.json" if args.mode == "quick" else "production.json"
        run("simulation/run.py", "--plan", EXAMPLE / "simulation" / plan, "--worker", worker, "--output", folder)
        runs = folder / "runs"
    profile = "quick" if args.mode == "quick" else "production"
    ref = read_json(EXAMPLE / "reference" / (profile + "_frames.json"))
    frames = verify_runs(runs, ref, args.check_reference, hashlib.sha256(worker.read_bytes()).hexdigest() if worker else None)
    if args.mode in ("full","quick"):
        for case, expected in ref.items():
            for name, key in (("case.toml","case_sha256"), ("sites.csv","sites_file_sha256")):
                payload = (folder / "inputs" / case / name).read_bytes()
                if hashlib.sha256(payload).hexdigest() != expected[key]:
                    raise ValueError(f"{case}: generated {name} differs from reference")
    if args.mode != "quick":
        run("analysis/analyze.py", "--runs", runs, "--output", out / "analysis")
        run("analysis/compare_publication.py", "--growth", out / "analysis/growth.csv",
            "--output", out / "analysis/fig11a_comparison.csv")
        run("analysis/compare_fig12.py", "--alpha", out / "analysis/alpha.csv",
            "--output", out / "analysis/fig12_comparison.csv")
        run("analysis/radial_sensitivity.py", "--runs", runs, "--growth", out / "analysis/growth.csv",
            "--output", out / "analysis/radial_sensitivity.csv")
        run("figures/render.py", "--runs", runs, "--analysis", out / "analysis", "--output", out / "figures")
    receipt = {"mode": args.mode, "verified_cases": len(ref), "verified_frames": frames,
               "steps_wall_seconds": steps}
    (out / "reproduction.json").write_text(json.dumps(receipt, indent=2) + "\n", encoding="utf-8")
    print(f"Verified {frames} saved observations from {len(ref)} trajectories.")

if __name__ == "__main__":
    main()
