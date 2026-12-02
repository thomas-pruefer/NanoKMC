"""Export the native observation series and optional occupation frames in public site order."""

import csv
import json
import math
import re
import time
from contextlib import ExitStack
from pathlib import Path

def resolved_method(log_path):
    pattern = re.compile(r"^NanoKMC resolved: method=(\w+) variation=(\w+) evaluator=(\w+)\s*$")
    with Path(log_path).open(encoding="utf-8", errors="replace") as log:
        found = {match.groups() for line in log if (match := pattern.match(line))}
    if len(found) != 1:
        raise ValueError("Worker log must identify a single resolved method, variation and evaluator")
    return found.pop()


def frame_metadata(n_sites):
    return {"file": "occupations.u8", "dtype": "uint8", "order": "site_id",
            "frame_size_bytes": n_sites, "offset_column": "frame_offset_bytes"}


def publish_json(path, contents):
    partial = path.with_suffix(".partial")
    with partial.open("w", encoding="utf-8") as output:
        json.dump(contents, output, indent=2, allow_nan=False)
        output.write("\n")
    partial.replace(path)


def run_metadata(prepared, result, native_log):
    """Join normalized inputs with the actual selection emitted by this worker."""
    method, variation, evaluator = resolved_method(native_log)
    if method != prepared["method"]:
        raise ValueError(f"Worker selected {method}, case requested {prepared['method']}")
    model = prepared["model"]
    layout = model["law"].get("layout")
    # Signed-count tables can be reduced by the native worker. Preserve both the request and its resolution.
    count_layouts = {"fcc_cached_binary_counts": "fcc_binary_signed_15",
                     "fcc_binary_spectator_counts": "fcc_binary_signed_15",
                     "fcc_union_counts": "fcc_binary_union_19x15"}
    selection = dict(method=method, variation=variation, evaluator=evaluator,
                     resolved_layout=count_layouts.get(evaluator, layout))
    resolved = dict(prepared["resolved_configuration"], selection=selection, worker=prepared["worker"],
                    tools=prepared["tools"])
    publish_json(result / "resolved.json", resolved)
    return {
        "particle_tracking": model["run"].get("particle_tracking", False),
        "accepted_event_tracking": model["run"].get("accepted_events", False),
        "schema": 1, **selection, "system_id": prepared["system_id"], "layout": layout,
        "clock": prepared["clock"], "seed": prepared["seed"], "units": model.get("units", {}),
        "model": model, "species": prepared["species"], "site_count": prepared["site_count"], "dimensions": prepared["dimensions"],
        "coordinate_convention": prepared["coordinate_convention"],
        "site_order": "Increasing x, then y, then z; FCC uses only even-parity coordinates.",
        "initial_species_counts": prepared["initial_species_counts"], "input_sha256": prepared["input_sha256"],
        "executable_sha256": prepared["worker"]["sha256"], "worker": prepared["worker"],
        "resolved_configuration": "resolved.json",
        "outputs": {"resolved_configuration": "resolved.json", "native_directory": "native"},
    }


def publish_events(native, result, receipt, accepted):
    file = "accepted_events.csv"
    (native / "evaluation" / file).rename(result / file)
    receipt["events"] = {"file": file, "kind": "accepted_exchanges", "count": accepted,
                         "order": "sequence", "size_bytes": (result / file).stat().st_size}


def publish_observed_run(result, receipt):
    """Locate each available result relative to the run.json that indexes it."""
    products = receipt["outputs"]
    products["observations"] = "observations.csv"
    if "frames" in receipt:
        products["frames"] = receipt["frames"]["file"]
    if "events" in receipt:
        products["events"] = receipt["events"]["file"]
    if "profile" in receipt:
        products["profile"] = receipt["profile"]["files"]
    if "restarts" in receipt:
        products["restarts"] = receipt["restarts"]
    publish_json(result / "run.json", receipt)


def write_outputs(native_dir, result_dir, prepared, *, process_seconds, native_log=None,
                  started_at=None, prepare_seconds=None):
    """Write observations and return the successful run.json record. The caller creates a fresh directory."""
    export_start = time.perf_counter()
    native = Path(native_dir)
    result = Path(result_dir)
    receipt = run_metadata(prepared, result, native_log or native / "console.log")
    method = receipt["method"]
    n_sites = prepared["site_count"]
    species = prepared["species"]
    requested = prepared["schedule"]
    frame_targets = prepared["frame_targets"]
    frame_offsets = {target: i * n_sites for i, target in enumerate(frame_targets)}
    exact = prepared["clock"] == "exact_mcs"
    with ExitStack() as opened:
        bench = opened.enter_context((native / "evaluation/Benchmark.csv").open(encoding="utf-8-sig", newline=""))
        observations = opened.enter_context((result / "observations.csv").open("x", encoding="utf-8", newline=""))
        if frame_targets:
            frame = native / "evaluation/occupations.u8"
            if frame.stat().st_size != n_sites * len(frame_targets):
                raise ValueError("Incomplete native occupation series")
            frame.rename(result / "occupations.u8")
            receipt["frames"] = dict(frame_metadata(n_sites), targets_mcs=frame_targets)
        selected, accepted = 0, 0
        for index, (record, target) in enumerate(zip(csv.DictReader(bench, delimiter=";"), requested, strict=True)):
            if int(record["CalcDataStep"]) != target or int(record["TotalAtoms"]) != n_sites:
                raise ValueError(f"Worker observation at index {index} disagrees with the prepared case")
            reached = float(record["CommonMCSExact"])
            evolution = float(record["EvolutionWallSecondsCumulative"])
            advance = float(record["AdvanceWallSecondsCumulative"])
            if not math.isfinite(advance) or advance < 0:
                raise ValueError(f"Invalid advancement duration at {target} MCS")
            if not math.isfinite(reached) or reached < target or not math.isfinite(evolution) or evolution < 0:
                raise ValueError(f"Invalid worker clock or duration at {target} MCS")
            selected += int(record["NJumpsRecord"])
            accepted += int(record["NAcceptedRecord"])
            row = {"observation_index": index, "target_mcs": target, "actual_mcs": reached,
                   "accepted_exchanges": accepted, "unlike_edges": int(record["UnequalBondCount"]),
                   "evolution_seconds": evolution, "advance_seconds": advance}
            if method == "newman_barkema":
                row.update(selected_proposals=selected, eligible_edges=int(record["BondNumberInternal"]))
            if exact:
                if reached != target:
                    raise ValueError(f"Exact attempted clock missed target {target}")
                row["actual_attempts"] = target * n_sites
            elif method == "classical":
                row["actual_attempts"] = selected
            counts = [int(record[f"AtomNumber{s}"]) for s in range(len(species))]
            if sum(counts) != n_sites or (index == 0 and counts != prepared["initial_species_counts"]):
                raise ValueError(f"Invalid native species inventory at {target} MCS")
            row.update({f"count_{i}": n for i, n in enumerate(counts)})
            if frame_targets:
                row["frame_offset_bytes"] = frame_offsets.get(target)
            if index == 0:
                writer = csv.DictWriter(observations, fieldnames=list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
    profile = prepared["model"]["run"].get("profile","off")
    if profile != "off":
        paths = ["segments.csv","boundaries.csv"]
        if profile == "detailed":
            paths += ["samples.csv","progress.csv"]
        directory = native / "evaluation/profile"
        if not all((directory / item).is_file() for item in paths):
            raise ValueError("Profile output files missing")
        receipt["profile"] = {"mode": profile, "base_observer_seed": prepared["model"]["run"].get("profile_seed",24681357),
                              "files": [(directory / item).relative_to(result).as_posix() for item in paths]}
    if prepared["restart_targets"]:
        files = []
        for target in prepared["restart_targets"]:
            base = native / "output/bit" / f"{target:08d}"
            required = [base.with_suffix(ext) for ext in (".zip", ".row")]
            if exact:
                required.append(base.with_suffix(".attempt"))
            if not all(path.is_file() and path.stat().st_size > 0 for path in required):
                raise ValueError(f"Incomplete native restart at {target} MCS")
            files.append({"target_mcs": target, "files": [p.relative_to(result).as_posix() for p in required]})
        receipt["restarts"] = files
    if receipt["accepted_event_tracking"]:
        publish_events(native, result, receipt, accepted)
    receipt.update(status="completed", terminal_observation=row, evolution_seconds=evolution,
                   process_seconds=process_seconds, observation_count=index + 1, advance_seconds=advance,
                   export_seconds=time.perf_counter() - export_start)
    if prepare_seconds is not None:
        receipt["prepare_seconds"] = prepare_seconds
    if started_at is not None:
        receipt["end_to_end_seconds"] = time.perf_counter() - started_at
    publish_observed_run(result, receipt)
    return receipt
