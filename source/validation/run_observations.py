# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Check independent public observations against deterministic controls and a fresh exact restart."""
import argparse
import csv
import json
import os
from pathlib import Path
import shutil
import struct
import subprocess
import sys
from zipfile import ZipFile

from run_case_interface import example
from run_run_state import Build, SOURCE, SITES, decoded_frame, invoke, require, sha, sidecar


SCALARS = (0, 2, 7, 20)
FRAMES = (0, 1, 3, 7, 17, 20)
RESTARTS = (1, 4, 7, 20)
SCIENTIFIC_FIELDS = ("target_mcs", "actual_mcs", "accepted_exchanges", "selected_proposals",
                     "unlike_edges", "eligible_edges", "count_0", "count_1")
WORK_FIELDS = ("NJumpsRecord", "NAcceptedRecord", "ProbabilityEvaluationCountRecord",
               "InactiveRejectedCountRecord", "ActiveTableUpdatesRecord")
BIT = Path("output/bit")


def read_rows(path, delimiter=","):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def checkpoint(native, target):
    stem = f"{target:08d}"
    with ZipFile(native / BIT / (stem + ".zip")) as archive:
        return decoded_frame(archive.read(stem + ".dat"))


def tracked(native, t):
    raw = (native / BIT / f"{t:08d}.attempt").read_bytes()
    fields = sidecar(raw)
    return fields, list(struct.unpack(f"<{SITES}I", raw[-4*SITES:]))


class CaseRun:
    def __init__(self, build, root, name, *, clock, scalar=SCALARS, frames=(), restarts=(),
                 identities=False, events=False):
        self.case = root / (name + "-input")
        self.output = root / name
        initial, self.edges = example(self.case)
        self.initial = initial
        manifest = self.case / "case.toml"
        text = manifest.read_text(encoding="utf-8").split("observe =")[0]
        text = text.replace('clock = "exact_mcs"', f'clock = "{clock}_mcs"')
        flags = f"particle_tracking = {str(identities).lower()}, accepted_events = {str(events).lower()}"
        text = text.replace("until = 20", "until = 20, " + flags)
        text += (f"observe = {{ at = {list(scalar)}, fields = [], frames_at = {list(frames)}, "
                 f"restart_at = {list(restarts)} }}\n")
        manifest.write_text(text, encoding="utf-8")
        adapter = build.exe.parent / "nanokmc_io/nanokmc_case_run.py"
        env = {**build.env, "PATH": str(Path(sys.executable).parent) + os.pathsep + build.env["PATH"]}
        invoke([sys.executable, "-B", adapter, self.case, "--exe", build.exe, "--output", self.output],
               root, env, root / (name + ".log"))
        self.native = self.output / "native"
        self.receipt = json.loads((self.output / "run.json").read_text(encoding="utf-8"))
        require(self.receipt["status"] == "completed", name)
        self.rows = {int(r["target_mcs"]): r for r in read_rows(self.output / "observations.csv")}
        require(list(self.rows) == list(scalar) and self.receipt["observation_count"] == len(scalar),
                f"{name}: scalar schedule")
        self.benchmark = {int(r["CalcDataStep"]): r for r in
                          read_rows(self.native / "evaluation/Benchmark.csv", ";")}
        require(list(self.benchmark) == list(scalar), f"{name}: native scalar schedule")
        self.frames = {}
        files = {"observations.csv", "run.json", "resolved.json"}
        if frames:
            files.add("occupations.u8")
            stream = (self.output / "occupations.u8").read_bytes()
            require(len(stream) == SITES * len(frames), f"{name}: frame byte count")
            meta = self.receipt["frames"]
            require(meta["targets_mcs"] == list(frames) and meta["frame_size_bytes"] == SITES,
                    f"{name}: frame metadata")
            for i, t in enumerate(frames):
                self.frames[t] = stream[i*SITES:(i+1)*SITES]
            for t, r in self.rows.items():
                offset = str(SITES * frames.index(t)) if t in frames else ""
                require(r["frame_offset_bytes"] == offset, f"{name}: scalar frame offset at {t}")
        if events:
            files.add("accepted_events.csv")
        require({p.name for p in self.output.iterdir() if p.is_file()} == files,
                f"{name}: unexpected public output files")
        checkpoint_names = {f"{t:08d}.{ext}" for t in restarts for ext in
                            (("zip", "row", "attempt") if clock == "exact" else ("zip", "row"))}
        bit_files = {p.name for p in (self.native / BIT).rglob("*") if p.is_file()}
        require(bit_files == checkpoint_names, f"{name}: unrequested/missing checkpoints: {bit_files ^ checkpoint_names}")
        if not frames:
            require(not (self.native / "evaluation/occupations.u8").exists(),
                    f"{name}: unrequested native frames")


def compare_rows(a, b, *, counters):
    for t in a.rows.keys() & b.rows.keys():
        fields = SCIENTIFIC_FIELDS + (("actual_attempts",) if a.receipt["clock"] == "exact_mcs" else ())
        require(all(a.rows[t][f] == b.rows[t][f] for f in fields), f"scalar trajectory at {t}")
        if counters:
            require(all(a.benchmark[t][f] == b.benchmark[t][f] for f in WORK_FIELDS), f"interval work at {t}")


def replay(run, exact):
    events = read_rows(run.output / "accepted_events.csv")
    labels = bytearray(run.initial)
    mapping = list(range(len(labels)))
    sites = set(frozenset(e) for e in run.edges)
    index = 0
    prev_coordinate = 0
    for t in sorted(run.frames.keys() | run.rows.keys() | set(RESTARTS if exact else ())):
        boundary = t * SITES if exact else float(run.rows[t]["actual_mcs"])
        while index < len(events):
            e = events[index]
            coordinate = int(e["attempt"]) if exact else float(e["mcs"])
            if coordinate > boundary + (0 if exact else 1e-11):
                break
            require(e["attempt"] != "" if exact else e["attempt"] == "", "event attempt coordinate")
            require(coordinate >= prev_coordinate and int(e["sequence"]) == index + 1, "event ordering")
            if exact:
                require(coordinate > prev_coordinate and abs(float(e["mcs"]) - coordinate / SITES) < 1e-12,
                        "exact event clock")
            prev_coordinate = coordinate
            first, second = int(e["first_site"]), int(e["second_site"])
            require(frozenset((first, second)) in sites, "event endpoints are not neighbours")
            a, b = labels[first], labels[second]
            require(a != b and (a,b,b,a) == tuple(int(e[key]) for key in
                    ("first_before", "second_before", "first_after", "second_after")), "event labels")
            labels[first], labels[second] = b, a
            mapping[first], mapping[second] = mapping[second], mapping[first]
            index += 1
        if t in run.rows:
            require(index == int(run.rows[t]["accepted_exchanges"]), f"event/counter disagreement at {t}")
        if t in run.frames:
            require(labels == run.frames[t], f"event/frame disagreement at {t}")
        if exact and t in RESTARTS:
            require(labels == checkpoint(run.native, t), f"event/restart occupation at {t}")
            require(mapping == tracked(run.native, t)[1], f"event/restart particle IDs at {t}")
    require(index == len(events) and index > 0, "missing/trailing events")
    return len(events)


def restart(build, root, full):
    cut = next(t for t in RESTARTS[:-1] if tracked(full.native, t)[0]["pending_wait"] > 0)
    targets = sorted(set([cut, 20] + [t for t in FRAMES if t > cut] + [t for t in SCALARS if t > cut]))
    dirname = root / "continued"
    (dirname / BIT).mkdir(parents=True)
    for filename in ["nanokmc.in", "pairs.dat"]:
        if (full.native / filename).exists():
            shutil.copyfile(full.native / filename, dirname / filename)
    for ext in ["zip", "attempt", "row"]:
        filename = f"{cut:08d}.{ext}"
        shutil.copyfile(full.native / BIT / filename, dirname / BIT / filename)
    # Zero initial occupation file is intentionally absent from this fresh process.
    first = (dirname / BIT / f"{cut:08d}.row").read_text().strip()
    (dirname / "output/CalcData.csv").write_text(first + "\n" + "".join(
        f"{t};0;0;0;0;0;0;\n" for t in targets[1:]))
    (dirname / "observations.dat").write_text("".join(
        f"{t} {int(t in SCALARS or t == cut)} {int(t in FRAMES)} {int(t == targets[-1])}\n"
        for t in targets))
    build.run(dirname, "continue")
    expected = b"".join(full.frames[t] for t in targets if t in FRAMES)
    require((dirname / "evaluation/occupations.u8").read_bytes() == expected, "fresh-process frames")
    require(tracked(dirname,20)[0] == tracked(full.native,20)[0], "fresh-process exact sidecar")
    return {"cut_mcs": cut, "pending_wait": tracked(full.native,cut)[0]["pending_wait"],
            "matching_frame_targets": [t for t in targets if t in FRAMES],
            "final_exact_sidecar": tracked(dirname,20)[0]}


def live_state(build, root, prepared):
    probe, identity = build.link(root, "test_observations")
    checks = {}
    for clock in ["exact", "mean"]:
        native = root / ("native-probe-" + clock)
        (native / "output").mkdir(parents=True)
        for name in ("pairs.dat", "initial.u8", "observations.dat"):
            shutil.copyfile(prepared.native / name, native / name)
        config = (prepared.native / "nanokmc.in").read_text().replace(
            'AttemptClock="exact";', f'AttemptClock="{clock}";').replace('EventTracking="accepted";', "")
        (native / "nanokmc.in").write_text(config)
        shutil.copyfile(prepared.native / "output/CalcData.csv", native / "output/CalcData.csv")
        log = root / ("live-" + clock + ".log")
        invoke([probe, native], root, {**build.env, "NANOKMC_CASE_NATIVE": str(native)}, log)
        checks[clock] = log.read_text().strip().splitlines()[-1]
    return {"production_object_probe": identity, "results": checks}


def fresh_raw_with_stale_sidecar(build, root, control):
    native = root / "fresh-raw-with-stale-zero-sidecar"
    (native / BIT).mkdir(parents=True)
    for name in ("pairs.dat", "initial.u8", "nanokmc.in", "observations.dat", "output/CalcData.csv"):
        shutil.copyfile(control.native / name, native / name)
    # Only a positive restart may restore continuation over an explicit raw initial state.
    stale = native / BIT / "00000000.attempt"
    stale.write_bytes(b"invalid continuation from an unrelated old invocation")
    build.run(native, "fresh-raw")
    current = read_rows(native / "evaluation/Benchmark.csv", ";")
    original = list(control.benchmark.values())
    times = {"EvolutionWallSecondsCumulative", "AdvanceWallSecondsCumulative", "TimeMsCumulative"}
    scientific = lambda rows: [{k: v for k, v in row.items() if k not in times} for row in rows]
    require(scientific(current) == scientific(original), "fresh raw run with a stale zero sidecar diverged")
    return {"targets": list(control.rows), "terminal_accepted": int(control.rows[20]["accepted_exchanges"]),
            "stale_sidecar_sha256": sha(stale.read_bytes())}


def run(build, root, receipt):
    scalar = CaseRun(build, root, "scalar-only", clock="exact")
    receipt["fresh_raw_ignores_stale_sidecar"] = fresh_raw_with_stale_sidecar(build, root, scalar)
    mixed = CaseRun(build, root, "mixed", clock="exact", frames=FRAMES,
                    restarts=RESTARTS, identities=True, events=True)
    sparse = CaseRun(build, root, "sparse", clock="exact", frames=(20,), restarts=(20,), identities=True)
    dense = CaseRun(build, root, "dense", clock="exact", scalar=tuple(range(21)), frames=tuple(range(21)))
    compare_rows(scalar, mixed, counters=True)
    compare_rows(sparse, mixed, counters=True)
    compare_rows(dense, mixed, counters=False)
    require(all(dense.frames[t] == frame for t,frame in mixed.frames.items()), "mixed vs dense frames")
    require(tracked(sparse.native,20)[0] == tracked(mixed.native,20)[0], "mixed vs sparse final exact state")
    require(sparse.frames[20] == checkpoint(mixed.native,20), "public frame vs decoded restart")
    receipt["exact"] = {"scalar_targets": list(SCALARS), "frame_targets": list(FRAMES),
                        "restart_targets": list(RESTARTS), "accepted_events_replayed": replay(mixed, True),
                        "matching_frame_sha256": {t:sha(frame) for t,frame in mixed.frames.items()},
                        "mixed_sparse_final_state": tracked(mixed.native,20)[0]}
    receipt["fresh_process"] = restart(build,root,mixed)
    receipt["live_state"] = live_state(build,root,mixed)
    mean_sparse = CaseRun(build,root,"mean-sparse",clock="mean",frames=(20,))
    # Scalar targets at all event verification boundaries expose the achieved fractional MCS.
    mean_dense = CaseRun(build,root,"mean-dense",clock="mean",scalar=tuple(range(21)),
                         frames=FRAMES,events=True)
    compare_rows(mean_sparse,mean_dense,counters=False)
    require(mean_sparse.frames[20] == mean_dense.frames[20], "mean-clock final occupation")
    require(float(mean_sparse.rows[20]["actual_mcs"]) > 20, "fixture did not expose fractional mean remainder")
    invalid = mean_sparse.case / "mean-restart.toml"
    invalid.write_text((mean_sparse.case / "case.toml").read_text().replace(
        "restart_at = []", "restart_at = [7]"), encoding="utf-8")
    adapter = build.exe.parent / "nanokmc_io/nanokmc_case_run.py"
    failed = root / "unsupported-mean-restart"
    cp = subprocess.run([sys.executable, "-B", str(adapter), str(invalid), "--exe", str(build.exe),
                         "--output", str(failed)], env=build.env, capture_output=True, text=True, timeout=20)
    require(cp.returncode != 0 and "exact_mcs" in (cp.stdout + cp.stderr)
            and not (failed / "observations.csv").exists(), "mean restart requires explicit rejection")
    receipt["mean"] = {"matching_final_mcs": float(mean_sparse.rows[20]["actual_mcs"]),
                       "matching_final_sha256": sha(mean_sparse.frames[20]),
                       "accepted_events_replayed": replay(mean_dense,False)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    build = Build(args.build)
    require(build.source == SOURCE, "test and candidate build sources differ")
    root = args.out.resolve()
    root.mkdir(parents=True, exist_ok=False)
    receipt = {"status": "failed", "build": build.identity(), "test_sha256": sha(Path(__file__).read_bytes())}
    try:
        run(build,root,receipt)
        receipt["status"] = "passed"
    finally:
        (root / "observations.json").write_text(json.dumps(receipt,indent=2) + "\n", encoding="utf-8")
    print(root / "observations.json")


if __name__ == "__main__":
    main()
