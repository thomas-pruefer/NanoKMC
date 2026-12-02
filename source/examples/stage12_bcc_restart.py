# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Two worked BCC recipes: exact native continuation and fresh public initialization."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from zipfile import ZipFile


PACKAGE = Path(__file__).resolve().parents[1]
CASE = PACKAGE / "examples/case_bcc_vacancy"
WORKER = PACKAGE / "bin/nanokmc.exe"
sys.path.insert(0, str(PACKAGE / "offline"))
from nanokmc_results import RunResult


def replace_once(text, old, new):
    if text.count(old) != 1:
        raise ValueError(f"BCC example has changed: expected exactly one {old!r}")
    return text.replace(old, new)


def file_hashes(directory):
    return {p.relative_to(directory).as_posix(): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(directory.rglob("*")) if p.is_file()}


def checkpoint_state(path):
    # Stage11 version 1, Windows x64. Only wall time is process-dependent.
    version, identity, counters, rng, vectors = path.read_bytes().split(b"\n", 4)
    if version != b"NanoKMC exact attempts 1":
        raise ValueError("Unrecognized exact-clock sidecar")
    target, seed, model, active, ids, pending = map(int, identity.split())
    selected, accepted, evaluated, rejected, updates, wall = counters.split()
    if len(vectors) != 4 * (active + ids) or ids != 210 or float(wall) < 0:
        raise ValueError("Invalid tracked BCC state")
    return {"mcs": target, "seed": seed, "model_fingerprint": model, "pending_wait": pending,
            "selected": int(selected), "accepted": int(accepted), "evaluated": int(evaluated),
            "rejected": int(rejected), "updates": int(updates), "tracked_ids": ids,
            "rng_sha256": hashlib.sha256(rng).hexdigest(),
            "active_order_sha256": hashlib.sha256(vectors[:4 * active]).hexdigest(),
            "site_to_particle_sha256": hashlib.sha256(vectors[4 * active:]).hexdigest()}


def example(out):
    out = out.resolve()
    if out.is_relative_to(CASE):
        raise ValueError("Choose a fresh directory outside the BCC input.")
    for parent in out.parents:
        if (parent / "case.toml").is_file() or (parent / "run.json").is_file():
            raise ValueError(f"Choose an output outside existing cases and results: {parent}")
    out.mkdir(parents=True, exist_ok=False)
    originals = {CASE: file_hashes(CASE)}
    worker_identity = json.loads(subprocess.check_output([WORKER, "--worker-info"]))
    source_text = (CASE / "case.toml").read_text(encoding="utf-8")

    # Preserve the shipped physics, initial occupations, clock and seed.
    tracked = out / "tracked input"
    shutil.copytree(CASE, tracked)
    text = replace_once(source_text, "seed = 7", "seed = 7, particle_tracking = true")
    text = replace_once(text, "at = [0, 1, 10, 100]", "at = [0, 1, 10, 50, 100], restart_at = [10, 50, 100]")
    (tracked / "case.toml").write_text(text, encoding="utf-8")
    originals[tracked] = file_hashes(tracked)
    full = out / "uninterrupted"
    subprocess.run([WORKER, "case", tracked, "--output", full], check=True)
    originals[full] = file_hashes(full)
    reference = RunResult(full)
    declared = {row["target_mcs"]: row["files"] for row in reference.metadata["outputs"]["restarts"]}
    native = full / reference.metadata["outputs"]["native_directory"]
    cut = 10
    continuation = out / "exact continuation"
    bit = continuation / "output/bit"
    bit.mkdir(parents=True)
    # This list is specific to the supplied BCC probability model.
    for name in ("nanokmc.in", "initial.u8", "mask.dat", "values.dat", "stencil.dat"):
        shutil.copyfile(native / name, continuation / name)
    for member in declared[cut]:
        src = full / member
        shutil.copyfile(src, bit / src.name)
    boundary = (bit / "00000010.row").read_text(encoding="ascii").strip()
    field_count = len(boundary.rstrip(";").split(";"))
    future = [50, 100]
    with (continuation / "output/CalcData.csv").open("x", encoding="ascii") as stream:
        stream.write(boundary + "\n")
        for target in future:
            stream.write(";".join([str(target)] + ["0"] * (field_count - 1)) + ";\n")
    schedule = "10 1 1 0\n50 1 1 1\n100 1 1 1\n"
    (continuation / "observations.dat").write_text(schedule, encoding="ascii")
    env = os.environ.copy()
    env.update(NANOKMC_CASE_NATIVE=str(continuation),
               PATH=str(WORKER.parent / "nanokmc_io/tools") + os.pathsep + env["PATH"])
    subprocess.run([WORKER, continuation], check=True, env=env)
    originals[continuation] = file_hashes(continuation)

    saved = {frame.target_mcs: reference.occupations(frame.ordinal) for frame in reference.frames}
    expected_bytes = b"".join(saved[t] for t in [cut, *future])
    if (continuation / "evaluation/occupations.u8").read_bytes() != expected_bytes:
        raise ValueError("Resumed site occupations diverged")
    checkpoint = checkpoint_state(bit / "00000010.attempt")
    if checkpoint["pending_wait"] <= 0:
        raise ValueError("This checkpoint must exercise an unfinished sampled wait")
    states = []
    for target in future:
        stem = f"{target:08d}"
        at_reference = native / "output/bit"
        observed = checkpoint_state(bit / (stem + ".attempt"))
        if observed != checkpoint_state(at_reference / (stem + ".attempt")):
            raise ValueError(f"Scientific continuation state differs at {target} MCS")
        with ZipFile(bit / (stem + ".zip")) as a, ZipFile(at_reference / (stem + ".zip")) as b:
            if sorted(a.namelist()) != sorted(b.namelist()) or any(a.read(n) != b.read(n) for n in a.namelist()):
                raise ValueError(f"Packed occupations or geometry differ at {target} MCS")
        states.append(observed)

    # A different experiment can take *only* site occupations from the final frame.
    fresh_case = out / "fresh input"
    shutil.copytree(CASE, fresh_case)
    text = replace_once(source_text, "seed = 7", "seed = 29")
    text = replace_once(text, "exact_mcs", "mean_mcs")
    (fresh_case / "case.toml").write_text(text, encoding="utf-8")
    with (fresh_case / "sites.csv").open("w", encoding="ascii", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["site_id", "species"])
        writer.writerows(enumerate(saved[100]))
    originals[fresh_case] = file_hashes(fresh_case)
    fresh = out / "fresh from occupations"
    subprocess.run([WORKER, "case", fresh_case, "--output", fresh], check=True)
    originals[fresh] = file_hashes(fresh)
    new = RunResult(fresh)
    initial = new.scalars()[0]
    digest = hashlib.sha256(saved[100]).hexdigest()
    resolved = json.loads((fresh / new.metadata["outputs"]["resolved_configuration"]).read_bytes())
    if (new.occupations(0) != saved[100] or resolved["initial"]["site_ordered_u8_sha256"] != digest
            or new.metadata["seed"] != 29 or new.metadata["clock"] != "mean_mcs"
            or any(initial[k] != 0 for k in ("actual_mcs", "selected_proposals", "accepted_exchanges"))):
        raise ValueError("Initial state or clock of the fresh run differs from its declaration")
    counts = [saved[100].count(code) for code in range(3)]
    if counts != [101, 99, 10] or resolved["initial"]["species_counts"] != counts:
        raise ValueError("Fresh BCC inventory differs")
    protected = {}
    for directory, before in originals.items():
        after = file_hashes(directory)
        if before != after:
            raise ValueError(f"An input or recorded result changed during inspection: {directory}")
        protected[str(directory)] = {"before": before, "after": after}
    report = {"worker": worker_identity, "source_case": str(CASE), "declared_checkpoint": declared[cut],
              "cut_mcs": cut, "cut_state": checkpoint, "matching_states": states,
              "matching_frame_targets": [cut, *future], "matching_frame_sha256": hashlib.sha256(expected_bytes).hexdigest(),
              "fresh_source_target_mcs": 100, "fresh_initial_sha256": digest,
              "fresh_counts_A_B_V": counts, "fresh_seed": new.metadata["seed"], "fresh_clock": new.metadata["clock"],
              "fresh_initial_scalar": initial, "frozen_trees": protected}
    (out / "comparison.json").write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")
    print(out / "comparison.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="New working directory for the example")
    example(parser.parse_args().output)
