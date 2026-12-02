# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Prepare four short case copies, run the accepted worker, and build an independent oracle."""

if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import argparse
import csv
import hashlib
import itertools
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

try:
    import tomllib
except ModuleNotFoundError:
    try:
        import tomli as tomllib
    except ModuleNotFoundError:
        from pip._vendor import tomli as tomllib


# These matrices define the technical fixtures in model_length units. They carry
# no material calibration. The BCC forward (1,1,1) is also a body diagonal.
SPECS = {
    "F1": ("small_fcc/auto.toml", [[0.5, 0, 0], [0, 0.5, 0], [0, 0, 0.5]]),
    "F2": ("case_sc_probability/case.toml", [[1, 0, 0], [0, 1, 0], [0, 0, 1]]),
    "F3": ("case_bcc_vacancy/case.toml", [[-0.5, 0.5, 0.5], [0.5, -0.5, 0.5], [0.5, 0.5, -0.5]]),
    "F4": ("case_sc_probability/case.toml", [[1, 0, 0], [0.375, 1.25, 0], [-0.25, 0.5, 0.75]]),
}
CUSTOM_VECTORS = [[1, 0, 0], [1, 1, 0], [0, 1, 1]]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def inventory(folder):
    return {p.relative_to(folder).as_posix(): digest(p) for p in sorted(folder.rglob("*")) if p.is_file()}


def save(path, obj):
    with path.open("x", encoding="utf-8") as handle:
        json.dump(obj, handle, indent=2)
        handle.write("\n")


def prepare(examples, name, case):
    relative, basis = SPECS[name]
    original = examples / relative
    before = inventory(original.parent)
    manifest = original.read_text(encoding="utf-8")
    with original.open("rb") as handle:
        cfg = tomllib.load(handle)
    case.mkdir(parents=True)
    for asset in (cfg["initial"]["occupations"], cfg["law"].get("values"), cfg["law"].get("stencil")):
        if asset:
            shutil.copyfile(original.parent / asset, case / asset)
    if name == "F4":
        # The SC example's (1,1,0) spectator would be a custom edge endpoint.
        # Reuse the first independent validation spectator (0,0,2) for each direction.
        (case / cfg["law"]["stencil"]).write_text("".join(f"{i} 0 0 2\n" for i in range(3)), encoding="ascii")
    lines = []
    for line in manifest.splitlines():
        key = line.partition("=")[0].strip()
        if key == "lattice":
            line = line.rstrip().removesuffix("}") + ", basis=" + json.dumps(basis) + "}"
            if name == "F4":
                line = line.replace('"sc"', '"custom"').removesuffix("}") + ", vectors=" + json.dumps(CUSTOM_VECTORS) + "}"
        if key == "units":
            line = line.rstrip().removesuffix("}") + ', length="model_length"}'
        if name == "F1" and key == "observe":
            line = "observe = {at=[0,3,5], frames_at=[0,1,5]}"
        if name == "F1" and key == "run":
            line = line.replace("until = 20", "until = 5")
        lines.append(line)
    (case / "case.toml").write_text("\n".join(lines) + "\n", encoding="utf-8")
    assert inventory(original.parent) == before, "supplied example changed"
    return {"example_manifest": relative, "example_files": before, "case_before": inventory(case)}


def read_oracle(case, result):
    with (case / "case.toml").open("rb") as handle:
        cfg = tomllib.load(handle)
    lattice = cfg["lattice"]
    is_fcc = lattice["preset"] == "fcc"
    shape = [2 * n for n in lattice["conventional_cells"]] if is_fcc else lattice["primitive_cells"]
    coordinates = [list(xyz) for xyz in itertools.product(*map(range, shape)) if not is_fcc or sum(xyz) % 2 == 0]
    basis = lattice["basis"]
    positions = [[sum(a * row[j] for a, row in zip(xyz, basis)) for j in range(3)] for xyz in coordinates]
    nsites = len(positions)
    ids = {}
    with (case / cfg["initial"]["occupations"]).open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            ids[int(row["site_id"])] = cfg["species"].index(row["label"])
    assert sorted(ids) == list(range(nsites))
    initial = bytes(ids[i] for i in range(nsites))
    with (result / "observations.csv").open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    targets = cfg["observe"].get("frames_at", cfg["observe"]["at"])
    raw = (result / "occupations.u8").read_bytes()
    assert len(raw) == nsites * len(targets) and raw[:nsites] == initial
    frames = []
    for i, target in enumerate(targets):
        codes = raw[i * nsites:(i + 1) * nsites]
        assert sorted(codes) == sorted(initial)
        matched = [row for row in rows if row["frame_offset_bytes"] == str(i * nsites)]
        assert len(matched) <= 1 and all(int(r["target_mcs"]) == target for r in matched)
        exact = cfg["run"]["clock"] == "exact_mcs"
        actual = target if exact else float(matched[0]["actual_mcs"]) if matched else None
        frames.append(dict(ordinal=i, target_mcs=target, reached_mcs=actual, actual_attempts=target * nsites if exact else None,
                           codes=list(codes), occupancy_sha256=hashlib.sha256(codes).hexdigest()))
    return dict(species=cfg["species"], geometry=lattice["preset"], public_coordinates=coordinates,
                unit=cfg["units"]["length"], basis=basis, positions=positions, pbc=[True] * 3, origin=[0] * 3,
                cell=[[n * value for value in b] for n, b in zip(shape, basis)], clock=cfg["run"]["clock"],
                site_count=nsites, input_sha256=inventory(case), frames=frames, tolerance_absolute=1e-8)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("examples", type=Path)
    parser.add_argument("executable", type=Path)
    parser.add_argument("fresh_directory", type=Path)
    parser.add_argument("--resume", action="store_true", help="verify and reuse completed fixture/receipt pairs")
    args = parser.parse_args()
    result_root = args.fresh_directory.resolve()
    result_root.mkdir(parents=True, exist_ok=args.resume)
    (result_root / "oracle").mkdir(exist_ok=args.resume)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE="1")
    evidence = {}
    for name in SPECS:
        case = result_root / "inputs" / name
        result = result_root / name
        oracle_path = result_root / "oracle" / f"{name}.json"
        if args.resume and oracle_path.exists():
            old = json.loads(oracle_path.read_text(encoding="utf-8"))
            assert old == read_oracle(case, result) and old["input_sha256"] == inventory(case)
            relative = SPECS[name][0]
            original = args.examples / relative
            evidence[name] = dict(example_manifest=relative, example_files=inventory(original.parent),
                                  case_before=old["input_sha256"], result_before=inventory(result), oracle_sha256=digest(oracle_path))
            continue
        evidence[name] = prepare(args.examples, name, case)
        command = [str(args.executable.resolve()), "case", str(case), "--output", str(result)]
        cp = subprocess.run(command, env=env, capture_output=True, text=True, timeout=120)
        save(result_root / f"{name}-launch.json", dict(command=command, returncode=cp.returncode,
                                                        stdout=cp.stdout, stderr=cp.stderr))
        if cp.returncode:
            raise RuntimeError(f"{name}: {cp.stdout}\n{cp.stderr}")
        assert evidence[name]["case_before"] == inventory(case)
        oracle = read_oracle(case, result)
        assert oracle["frames"][0]["codes"] != oracle["frames"][-1]["codes"]
        save(oracle_path, oracle)
        evidence[name].update(result_before=inventory(result), oracle_sha256=digest(oracle_path))
    # A controller edit at a saved boundary creates two states at the same attempt.
    # The closing row has a blank requested target. Its occupation differs by one code.
    sys.path.insert(0, str(args.executable.resolve().parent / "nanokmc_io"))
    from nanokmc_case_session import CaseSession
    with CaseSession(args.executable.resolve(), result_root / "inputs/F2", result_root / "session",
                     controller={"name": "Stage12 frame disambiguation"}) as session:
        session.advance_to(210)
        current = session.read([0])[0]
        session.apply([(0, (current + 1) % 3)])
    evidence["session"] = {"result_before": inventory(result_root / "session")}
    save(result_root / "fixture-inventory.json", evidence)
    print("Prepared F1-F4 and stopped exact-clock session with two frames at attempt 210.")


if __name__ == "__main__":
    main()
