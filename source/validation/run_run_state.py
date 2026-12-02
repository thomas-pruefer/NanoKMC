# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Check scoped native simulations, historical mean schedules and exact continuation."""
import argparse
import csv
import hashlib
import io
import itertools
import json
import os
from pathlib import Path
import re
import shutil
import struct
import subprocess
import sys
import zipfile

from run_box_geometry import setup


SOURCE = Path(__file__).resolve().parents[1]
SEED = 12345
CELLS = (4, 4, 4)
SITES = 4 * 4**3
SCHEDULE = Path("output/CalcData.csv")
TIME_FIELDS = {"TimeMsCumulative", "EvolutionWallSecondsCumulative"}


def require(value, detail):
    if not value:
        raise ValueError(detail)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def invoke(argv, cwd, env, log):
    with log.open("x") as stream:
        proc = subprocess.run(argv, cwd=cwd, env=env, stdout=stream, stderr=subprocess.STDOUT,
                              timeout=120)
    require(proc.returncode == 0, f"command failed ({proc.returncode}), see {log}")


class Build:
    def __init__(self, path):
        self.path = path.resolve(strict=True)
        cache = (self.path / "CMakeCache.txt").read_text()
        self.compiler = Path(re.search(r"^CMAKE_CXX_COMPILER:[^=]+=(.+)$", cache, re.M)[1])
        self.source = Path(re.search(r"^CMAKE_HOME_DIRECTORY:INTERNAL=(.+)$", cache, re.M)[1]).resolve()
        self.exe = self.path / "install/bin" / ("nanokmc.exe" if os.name == "nt" else "nanokmc")
        self.helpers = self.exe.parent / "nanokmc_io/tools"
        self.env = {**os.environ, "PYTHONDONTWRITEBYTECODE": "1",
                    "PATH": os.pathsep.join(map(str, (self.helpers, self.compiler.parent,
                                                      Path(sys.executable).parent, os.environ["PATH"])))}

    def run(self, case, label):
        invoke([self.exe, case], case.parent, {**self.env, "NANOKMC_CASE_NATIVE": str(case)},
               case / (label + ".log"))

    def identity(self):
        return {"executable": str(self.exe), "executable_sha256": sha(self.exe.read_bytes()),
                "source": str(self.source), "compiler": str(self.compiler),
                "archive_helper_sha256": sha((self.helpers / "archive_adapter.py").read_bytes())}

    def link(self, out, name="test_run_state"):
        require(self.source == SOURCE, "candidate build must match this script's source")
        rows = json.loads((self.path / "compile_commands.json").read_text())
        units = [row for row in rows if Path(row["file"]).resolve().is_relative_to(SOURCE / "src")
                 and Path(row["file"]).name != "main.cpp"
                 and {"nanokmc.dir", "nanokmc_core.dir"}.intersection(Path(row["output"]).parts)]
        require(units, "no production units in build")
        objects = [(Path(row["directory"]) / row["output"]).resolve(strict=True) for row in units]
        flags = [opt for opt in units[0]["command"].split()
                 if opt.startswith(("-std=", "-O", "-g", "-DNDEBUG", "-DNANOKMC_COMPONENT_PROFILE", "-D_GLIBCXX_", "-f", "-m"))]
        probe = out / (name + (".exe" if os.name == "nt" else ""))
        fixture = SOURCE / "validation" / (name + ".cpp")
        argv = [self.compiler, *flags, "-I", SOURCE / "src", fixture, *objects, "-o", probe]
        invoke(argv, out, self.env, out / "compile.log")
        return probe, {"command": list(map(str, argv)), "probe_sha256": sha(probe.read_bytes()),
                       "fixture_sha256": sha(fixture.read_bytes()),
                       "object_sha256": {obj.name: sha(obj.read_bytes()) for obj in objects}}


def fixture(path, targets, *, clock="exact", tracking="off", seed=SEED):
    setup(path, "FCC", "BinaryNN", CELLS)
    cfg = path / "nanokmc.in"
    original, changes = re.subn(r"^Seed=.*;$", f"Seed={seed};", cfg.read_text(), flags=re.M)
    require(changes == 1, "expected one seed in source example")
    cfg.write_text(original + f"\nAttemptClock={clock};\nParticleTracking={tracking};\n")
    (path / SCHEDULE).write_text("".join(row(t) for t in targets))


def row(target):
    return f"{target};0;0;0;0;0;0;\n"


def trace(path):
    rows = []
    for line in path.read_text().splitlines():
        attempt, selected, accepted, eligible, prob, inactive, updates, labels = line.split()
        require(len(labels) == SITES and set(labels) == {"0", "1"}, "invalid native labels")
        rows.append({"attempt": int(attempt), "selected": int(selected), "accepted": int(accepted),
                     "eligible": int(eligible), "probability_evaluations": int(prob),
                     "inactive_rejected": int(inactive), "active_updates": int(updates),
                     "occupation_sha256": sha(bytes(map(int, labels)))})
    require([r["attempt"] for r in rows] == [0, 17, 257, 1024, 1025, 4096]
            and rows[-1]["accepted"] > 0, "incomplete native evolution")
    return rows


def instances(build, probe, out):
    paths = [out / name for name in ("isolated-a", "isolated-b", "shared A & peers", "shared-b",
                                     "shared-a2", "fresh-a")]
    for path, seed in zip(paths, (SEED, 4242, SEED, 4242, SEED, SEED)):
        fixture(path, [0], seed=seed)
    env = {**build.env, "NANOKMC_CASE_NATIVE": str(out / "unrelated-caller-scope")}
    for path in paths[:2]:
        invoke([probe, path], out, env, out / (path.name + ".log"))
    invoke([probe, *paths[2:]], out, env, out / "interleaved.log")
    states = [trace(p / "session.trace") for p in paths]
    require(states[0] == states[2] == states[4] == states[5], "same seed lost independence")
    require(states[1] == states[3], "second seed lost independence")
    require(trace(paths[2] / "restored.trace") == states[0] and
            trace(paths[3] / "restored.trace") == states[1], "instance archive reload differs")
    require(states[0][-1]["occupation_sha256"] != states[1][-1]["occupation_sha256"],
            "different seeds did not distinguish the controls")
    return {"isolated_a": states[0], "isolated_b": states[1],
            "equal_to_controls": [p.name for p in paths[2:]],
            "reopened_initial_checkpoints": [p.name for p in paths[2:4]]}


def sidecar(data):
    header, identity, counters, engine, binary = data.split(b"\n", 4)
    require(header == b"NanoKMC exact attempts 1", "unknown attempt format")
    mcs, seed, fingerprint, active, particles, wait = map(int, identity.split())
    jumps, accepted, evaluated, rejected, updates, wall = counters.split()
    require(float(wall) >= 0 and len(engine.split()) == 313, "invalid clock / mt19937_64 record")
    require(len(binary) == 4 * (active + particles), "invalid checkpoint vector payload")
    keys, mapping = binary[:4 * active], binary[4 * active:]
    active_keys = struct.unpack(f"<{active}I", keys)
    require(len(set(active_keys)) == active and all(k < SITES * 6 for k in active_keys),
            "active list has invalid entries")
    require(particles == SITES and set(struct.unpack(f"<{particles}I", mapping)) == set(range(SITES)),
            "invalid tracked-particle permutation")
    return {"mcs": mcs, "seed": seed, "model_graph_occupation_fingerprint": fingerprint,
            "pending_wait": wait, "active_count": active, "particle_count": particles,
            "rng_sha256": sha(engine), "active_order_sha256": sha(keys), "particle_mapping_sha256": sha(mapping),
            "selected": int(jumps), "accepted": int(accepted), "evaluated": int(evaluated),
            "inactive_rejected": int(rejected), "active_updates": int(updates)}


def decoded_frame(raw):
    # Explicit 4x4x4 conventional FCC box: 8x8x8 packed coordinates, even parity.
    words = struct.unpack("<8Q", raw)
    return bytes((words[(x//4 * 2 + y//4) * 2 + z//4] >> (x%4 + 4*(y%4) + 16*(z%4))) & 1
                 for x, y, z in itertools.product(range(8), repeat=3) if (x+y+z) % 2 == 0)


def observations(case, exact):
    with (case / "evaluation/Benchmark.csv").open(newline="") as stream:
        records = list(csv.DictReader(stream, delimiter=";"))
    with (case / SCHEDULE).open(newline="") as stream:
        schedule = list(csv.reader(stream, delimiter=";"))
    require(len(records) == len(schedule), "schedule and observations have different lengths")
    states = {}
    with zipfile.ZipFile(case / "output/bit/data.zip") as archive:
        for fields, metadata in zip(records, schedule):
            t = int(fields["StepCount"])
            require(t == int(metadata[0]) and t not in states, "invalid observation target")
            stem = f"{t:08d}"
            with zipfile.ZipFile(io.BytesIO(archive.read(f"output/bit/{stem}.zip"))) as inner:
                frame = decoded_frame(inner.read(stem + ".dat"))
                geometry = inner.read(stem + ".geometry").decode().strip()
            require(frame.count(1) == int(fields["AtomNumber1"]) and len(frame) == SITES,
                    "decoded occupation disagrees with benchmark inventory")
            states[t] = {"frame_sha256": sha(frame), "geometry": geometry,
                         "benchmark": {k: v for k, v in fields.items() if k not in TIME_FIELDS},
                         "schedule": metadata[:3] + metadata[4:]}
            if exact:
                attempt = sidecar(archive.read(f"output/bit/{stem}.attempt"))
                require((attempt["mcs"], attempt["seed"], attempt["active_count"]) ==
                        (t, SEED, int(fields["UnequalBondCount"])), "sidecar identity disagrees")
                states[t]["attempt"] = attempt
    return states


def exact_restart(build, out):
    targets = [0, 1, 2, 3, 5, 8]
    full, split = out / "exact-full", out / "exact-split"
    fixture(full, targets, tracking="on")
    build.run(full, "full")
    expected = observations(full, True)
    require(list(expected) == targets, "uninterrupted exact trajectory missed targets")
    # Select a genuinely pending wait with at least two subsequent observations.
    cut = next(t for t in targets[1:-2] if expected[t]["attempt"]["pending_wait"] > 0)
    fixture(split, [t for t in targets if t <= cut], tracking="on")
    build.run(split, "before")
    require(observations(split, True) == {t: expected[t] for t in targets if t <= cut},
            "prefix scientific state differs before restart")
    with (split / SCHEDULE).open("a") as stream:
        stream.writelines(row(t) for t in targets if t > cut)
    build.run(split, "after")
    require("Restored exact attempt clock" in (split / "after.log").read_text(),
            "expected a fresh-process clock restore")
    require(observations(split, True) == expected, "continuation diverged from uninterrupted run")
    require(expected[8]["attempt"]["accepted"] > 0
            and expected[8]["attempt"]["particle_mapping_sha256"] != expected[cut]["attempt"]["particle_mapping_sha256"],
            "tracked continuation did not move particles")
    return {"split_mcs": cut, "split_pending_wait": expected[cut]["attempt"]["pending_wait"],
            "matching_targets": targets, "states": expected}


def mean_schedule(build, reference, out):
    # A completed middle row forces reconstruction after random draws at MCS 2.
    # The late blank rows must inherit that process's live mean-clock stream.
    prefix = out / "mean-prefix"
    fixture(prefix, [0, 4], clock="mean")
    reference.run(prefix, "prepare")
    recorded = (prefix / SCHEDULE).read_text().splitlines(keepends=True)
    require(len(recorded) == 2 and int(recorded[1].split(";")[2]) > 0, "bad completed prefix")
    targets = [0, 2, 4, 6, 9]
    states = []
    for binary, name in ((reference, "mean-reference"), (build, "mean-candidate")):
        case = out / name
        shutil.copytree(prefix, case)
        (case / SCHEDULE).write_text(recorded[0] + row(2) + recorded[1] + row(6) + row(9))
        binary.run(case, "traverse")
        trajectory = observations(case, False)
        require(list(trajectory) == targets and int(trajectory[2]["benchmark"]["NJumpsRecord"]) > 0
                and int(trajectory[9]["benchmark"]["NAcceptedRecord"]) > 0, "missing schedule evolution")
        states.append(trajectory)
    require(states[0] == states[1], "mean schedule reconstructed a different trajectory")
    return {"recorded_input_rows": [0, 4], "matching_targets": targets, "states": states[1]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", required=True, type=Path)
    parser.add_argument("--reference-build", required=True, type=Path, help="preceding accepted stage build")
    parser.add_argument("--out", required=True, type=Path, help="fresh directory under documentation/runs")
    args = parser.parse_args()
    build, reference = Build(args.build), Build(args.reference_build)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    result = {"status": "failed", "candidate": build.identity(), "reference": reference.identity()}
    try:
        probe, result["native_build"] = build.link(out)
        result["instances"] = instances(build, probe, out)
        result["exact_restart"] = exact_restart(build, out)
        result["mean_schedule"] = mean_schedule(build, reference, out)
        result["status"] = "passed"
    finally:
        (out / "run_state.json").write_text(json.dumps(result, indent=2) + "\n")
    print(f"Run-state checks passed in {out}")


if __name__ == "__main__":
    main()
