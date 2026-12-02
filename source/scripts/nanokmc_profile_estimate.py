"""Attribute sampled advance time within each segment and report coverage and operation rates."""
import argparse
import csv
from collections import Counter, defaultdict
import json
import math
from pathlib import Path

DENOMINATORS = {
    "Selection": "proposals", "StructuralTest": "structural_tests",
    "EnergyAcceptance": "energy_evaluations", "Exchange": "accepted",
    "Affected": "accepted", "Refresh": "accepted", "AffectedRefresh": "accepted", "Other": None,
}


def phase_map(method, evaluator):
    phases = {
        "classical": {"Selection", "StructuralTest", "EnergyAcceptance", "Exchange", "Refresh"},
        "partial_filter": {"Selection", "StructuralTest", "EnergyAcceptance", "Exchange", "Affected", "Refresh"},
        "rate_category": {"Selection", "EnergyAcceptance", "Exchange", "Affected", "Refresh"},
        "exact_class": {"Selection", "Exchange", "Affected", "Refresh"},
        "newman_barkema": {"Selection", "EnergyAcceptance", "Exchange", "AffectedRefresh"},
    }[method] | {"Other"}
    if method == "newman_barkema" and evaluator in ("fcc_cached_binary_counts", "regular_cached_binary_counts",
                                                  "fcc_masked_binary_counts", "fcc_union_counts"):
        phases.add("Refresh")
    return phases


def load_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def estimate(segments, hits, method, evaluator):
    """Roll up full segments of one mode, run and method, retaining incomplete phase support."""
    possible = phase_map(method, evaluator)
    durations = Counter()
    hit_totals = Counter()
    operations = Counter()
    missing = set()
    hist = defaultdict(Counter)
    seen = {}
    for segment in segments:
        key = int(segment["segment"])
        if key in seen:
            raise ValueError(f"Duplicate segment {key}")
        seen[key] = segment
    for hit in hits:
        key, t, phase = int(hit["segment"]), int(hit["timestamp_ns"]), hit["phase"]
        seg = seen[key]
        if phase not in possible or not int(seg["start_ns"]) <= t < int(seg["end_ns"]):
            raise ValueError(f"Sample outside its phase map or segment: {hit}")
        hist[key][phase] += 1
    total = progress = unallocated = 0.0
    pieces = []
    for key, seg in seen.items():
        seconds, count = float(seg["active_seconds"]), sum(hist[key].values())
        span = float(seg["end_mcs"]) - float(seg["start_mcs"])
        if seconds < 0 or not math.isfinite(seconds) or span < 0 or not math.isfinite(span) or count != int(seg["sample_count"]):
            raise ValueError(f"Invalid time, progress or sample count for segment {key}")
        total += seconds
        progress += span
        if not count:
            unallocated += seconds
        piece = {}
        for phase in possible:
            field = DENOMINATORS[phase]
            n = int(seg[field]) if field else None
            if n is not None:
                operations[phase] += n
            h = hist[key][phase]
            hit_totals[phase] += h
            if count:
                piece[phase] = seconds * h / count
                durations[phase] += piece[phase]
            elif seconds > 0 and (n is None or n > 0):
                missing.add(phase)
        pieces.append(dict(segment=key, seconds=seconds, progress_mcs=span, hits=count,
                           histogram=dict(hist[key]), attributed_seconds=piece))
    rows = {}
    for phase, field in DENOMINATORS.items():
        n = operations[phase] if field else None
        h = hit_totals[phase]
        if phase not in possible:
            status = "absent_or_folded"
        elif phase in missing:
            status = "unsampled_applicable_segment"
        elif not h and n == 0:
            status = "zero_operations"
        elif not h:
            status = "no_phase_hits"
        elif h < 5:
            status = "sparse"
        else:
            status = "supported"
        seconds = durations[phase] if status in ("supported","zero_operations") else None
        rows[phase] = dict(status=status, hits=h, operation_field=field,
                           operations=n if phase in possible else None, observed_segment_estimate_s=durations[phase],
                           supported_seconds=seconds,
                           operations_per_mcs=n/progress if n is not None and phase in possible and progress > 0 else None,
                           ms_per_mcs=1e3*seconds/progress if seconds is not None and progress > 0 else None,
                           ns_per_operation=1e9*seconds/n if seconds is not None and n else None)
    if not math.isclose(sum(durations.values())+unallocated, total, rel_tol=1e-10,abs_tol=1e-12):
        raise ValueError("Time budget did not close")
    return dict(method=method, evaluator=evaluator, active_seconds=total, progress_mcs=progress,
                unallocated_seconds=unallocated, segments=pieces, phases=rows)


def read_run(folder):
    receipt = json.loads((folder/"run.json").read_bytes())
    if receipt["status"] != "completed":
        raise ValueError("A completed detailed execution is required")
    trace = folder / "native/evaluation/profile"
    return estimate(load_csv(trace/"segments.csv"), load_csv(trace/"samples.csv"),
                    receipt["method"], receipt["evaluator"])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_directory", type=Path)
    parser.add_argument("--out", type=Path, help="Fresh JSON destination; default writes to stdout")
    args = parser.parse_args()
    data = json.dumps(read_run(args.run_directory), indent=2, allow_nan=False)
    if args.out:
        with args.out.open("x", encoding="utf-8") as handle:
            handle.write(data+"\n")
    else:
        print(data)
