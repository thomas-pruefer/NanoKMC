# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Check Stage12 from a chosen installed reader against independent saved-frame expectations.

Run with python -B -S. The four oracle files come from make_fixtures.py, which does
not use any reader implementation. All corruptions/derived exports use a fresh directory.
"""

if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import platform
import shlex
import shutil
import subprocess
import sys


def load(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def save(path, value):
    path.write_text(json.dumps(value, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for piece in iter(lambda: stream.read(1 << 20), b""):
            h.update(piece)
        return h.hexdigest()


def tree(path):
    return {f.relative_to(path).as_posix(): sha(f) for f in sorted(path.rglob("*")) if f.is_file()}


def close_vectors(actual, expected, tol=1e-8):
    assert len(actual) == len(expected), (len(actual), len(expected))
    for row, want in zip(actual, expected, strict=True):
        assert len(row) == len(want) and all(math.isclose(a, b, abs_tol=tol, rel_tol=0)
                                             for a, b in zip(row, want)), (row, want)


def verify_export(xyz, oracle, ordinals, codes, mode):
    manifest = load(Path(str(xyz) + ".json"))
    assert manifest["xyz_sha256"] == sha(xyz)
    assert manifest["clock"] == oracle["clock"] and manifest["time_unit"] == "MCS"
    assert manifest["geometry"]["unit"] == oracle["unit"] and manifest["geometry"]["mapping"] == "physical"
    assert manifest["geometry"]["origin"] == oracle["origin"] and manifest["geometry"]["pbc"] == oracle["pbc"]
    close_vectors(manifest["geometry"]["cell"], oracle["cell"])
    close_vectors(manifest["geometry"]["basis"], oracle["basis"])
    assert manifest["source_site_count"] == oracle["site_count"]
    assert manifest["selection"] == {"mode": mode, "species": [oracle["species"][i] for i in codes]}
    assert [(r["code"], r["model_label"]) for r in manifest["legend"]] == list(enumerate(oracle["species"]))
    assert len(ordinals) == len(manifest["frames"])
    with xyz.open(encoding="utf-8") as stream:
        for ordinal, entry in zip(ordinals, manifest["frames"]):
            want = oracle["frames"][ordinal]
            ids = [i for i, code in enumerate(want["codes"]) if code in codes]
            assert int(stream.readline()) == len(ids) == entry["exported_count"]
            header = dict(pair.split("=", 1) for pair in shlex.split(stream.readline()))
            assert header["Properties"] == "species:S:1:pos:R:3:site_id:I:1:species_code:I:1"
            assert header["pbc"] == "T T T" and header["clock"] == oracle["clock"] and header["length_unit"] == oracle["unit"]
            close_vectors([list(map(float, header["Lattice"].split()))], [[v for r in oracle["cell"] for v in r]])
            assert entry["source_counts_by_code"] == [want["codes"].count(i) for i in range(len(oracle["species"]))]
            assert entry["occupations_sha256"] == want["occupancy_sha256"]
            for key in ("ordinal", "target_mcs", "actual_attempts", "reached_mcs"):
                assert entry[key] == want[key]
                if want[key] is None:
                    assert key not in header, key
                else:
                    assert float(header[key]) == want[key], key
            assert entry["requested_target_mcs"] == want["target_mcs"]
            for site in ids:
                label, x, y, z, site_id, code = stream.readline().split()
                assert int(site_id) == site and int(code) == want["codes"][site]
                assert label == oracle["species"][int(code)]
                close_vectors([[float(x), float(y), float(z)]], [oracle["positions"][site]])
        assert stream.read() == ""
    return {"frames": ordinals, "selection_codes": codes, "rows": sum(r["exported_count"] for r in manifest["frames"]),
            "xyz_sha256": sha(xyz), "manifest_sha256": sha(Path(str(xyz) + ".json"))}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reader", type=Path)
    p.add_argument("fixtures", type=Path)
    p.add_argument("stage11_runs", type=Path, nargs="?", help="optional original multi-worker qualification records")
    p.add_argument("fresh_output", type=Path)
    args = p.parse_args()
    reader, fixtures, out = (getattr(args, n).resolve() for n in ("reader", "fixtures", "fresh_output"))
    out.mkdir(parents=True, exist_ok=False)
    assert sys.flags.no_site and sys.flags.dont_write_bytecode, "use -B -S for the isolation check"
    sys.path.insert(0, str(reader.parent))
    import nanokmc_results as api
    assert Path(api.__file__).resolve() == reader

    names = ("F1", "F2", "F3", "F4")
    oracles = {k: load(fixtures / "oracle" / f"{k}.json") for k in names}
    sources = {k: fixtures / k for k in (*names, "session")}
    variants = {}
    if args.stage11_runs is not None:
        history = args.stage11_runs.resolve() / "stage11-accept-001_interface"
        observations = args.stage11_runs.resolve() / "stage11-accept-001_observations"
        variants = {"BinaryNN": "fcc-run-cli", "Generic": "example-9-run", "Classical": "example-7-run",
                    "ExactClass": "example-8-run", "PartialFilter": "example-10-run", "RateCategory": "example-11-run"}
        sources.update({k: history / v for k, v in variants.items()})
        sources.update(scalar_only=observations / "scalar-only", profile=history / "guide-profile", tracked=observations / "mixed")
    source_paths = dict(sources, **{f"input_{n}": fixtures / "inputs" / n for n in names})
    before = {k: tree(v) for k, v in source_paths.items()}
    recorded = load(fixtures / "fixture-inventory.json")
    for n in (*names, "session"):
        assert recorded[n]["result_before"] == before[n]
        if n != "session":
            assert recorded[n]["case_before"] == before[f"input_{n}"]
    checks = {}
    commands = []

    def command(*arguments, success=True):
        cmd = [sys.executable, "-B", "-S", str(reader), *map(str, arguments)]
        cp = subprocess.run(cmd, text=True, capture_output=True, timeout=90)
        commands.append(dict(argv=cmd, status=cp.returncode, stderr=cp.stderr.strip(),
                             stdout_sha256=hashlib.sha256(cp.stdout.encode()).hexdigest()))
        assert (cp.returncode == 0) == success, (cmd, cp.stderr, cp.stdout[:200])
        return json.loads(cp.stdout) if success else cp.stderr.strip()

    def register(key, expectation, function):
        try:
            actual = function()
            checks[key] = dict(status="pass", expected=expectation, actual=actual)
        except Exception as e:
            import traceback
            checks[key] = dict(status="fail", expected=expectation, actual=traceback.format_exc())

    def metadata():
        report = {}
        for name in (*names, *(k for k in ("scalar_only", "profile", "tracked", "Classical") if k in sources)):
            source = sources[name]
            raw = load(source / "run.json")
            seen = command("inspect", source)
            assert all(seen[k] == raw[k] for k in ("status", "model", "method", "evaluator", "seed", "clock", "worker", "input_sha256", "outputs"))
            for k, decl in raw["outputs"].items():
                paths = ([s for restart in decl for s in restart["files"]] if k == "restarts" else
                         decl if isinstance(decl, list) else [decl])
                assert seen["products"][k] == dict(status="available", paths=paths)
            for k in set(seen["products"]) - set(raw["outputs"]):
                assert seen["products"][k]["status"] in ("absent", "unsupported") and not seen["products"][k]["paths"]
            report[name] = {k: item["status"] for k, item in seen["products"].items()}
        if variants:
            assert report["scalar_only"]["frames"] == "absent" and report["Classical"]["events"] == "unsupported"
        renamed = out / "alternate declared paths"
        shutil.copytree(sources["F1"], renamed)
        receipt = load(renamed / "run.json")
        for k in ("resolved_configuration", "observations", "frames"):
            old = receipt["outputs"][k]
            new = "moved_" + old
            (renamed / old).rename(renamed / new)
            receipt["outputs"][k] = new
            if k == "frames":
                receipt["frames"]["file"] = new
            if k == "resolved_configuration":
                receipt[k] = new
        save(renamed / "run.json", receipt)
        rr = api.RunResult(renamed)
        assert rr.occupations(1) == bytes(oracles["F1"]["frames"][1]["codes"])
        assert rr.resolved["schema"] == 1
        return report

    def scalars():
        summary = {}
        for name in ("F1", "F3", "session", *variants):
            source = sources[name]
            seen = api.RunResult(source).scalars()
            with (source / "observations.csv").open(newline="", encoding="utf-8-sig") as handle:
                native = list(csv.DictReader(handle))
            assert len(seen) == len(native)
            for got, want in zip(seen, native):
                assert list(got) == list(want)
                for col, value in want.items():
                    if value == "":
                        assert got[col] is None
                    elif col == "observation_phase":
                        assert got[col] == value
                    elif col in ("actual_mcs", "advance_seconds", "evolution_seconds"):
                        assert type(got[col]) is float and got[col] == float(value)
                    else:
                        assert type(got[col]) is int and got[col] == int(value)
            summary[name] = {"rows": len(native), "columns": list(native[0]), "terminal": seen[-1]}
        return summary

    def frames():
        report = {}
        for name in names:
            rr, oracle = api.RunResult(sources[name]), oracles[name]
            assert rr.site_count == oracle["site_count"] and rr.species == oracle["species"]
            assert len(rr.frames) == len(oracle["frames"])
            for f, w in zip(rr.frames, oracle["frames"]):
                assert (f.ordinal, f.target_mcs, f.offset) == (w["ordinal"], w["target_mcs"], w["ordinal"] * rr.site_count)
                assert rr.occupations(f.ordinal) == bytes(w["codes"])
                assert rr.frame_at(w["target_mcs"]).ordinal == f.ordinal
            report[name] = [w["occupancy_sha256"] for w in oracle["frames"]]
        return report

    def geometry():
        report = {}
        for n in names:
            oracle = oracles[n]
            geom = api.RunResult(sources[n]).geometry()
            pos = list(geom.positions())
            close_vectors(pos, oracle["positions"])
            close_vectors(geom.cell, oracle["cell"])
            close_vectors(geom.basis, oracle["basis"])
            assert list(geom.origin) == oracle["origin"] and list(geom.pbc) == oracle["pbc"] and geom.unit == oracle["unit"]
            coords = oracle["public_coordinates"]
            picks = [0, 1, len(coords) // 2, len(coords) - 1]
            report[n] = dict(all_positions=len(pos), cell=geom.cell, points={i: [coords[i], pos[i]] for i in picks})
        assert oracles["F1"]["public_coordinates"][4] == [0, 1, 1]
        assert oracles["F3"]["public_coordinates"][7] == [0, 1, 0]
        assert oracles["F4"]["cell"] == [[5,0,0], [2.25,7.5,0], [-1.75,3.5,5.25]]
        return report

    def time_semantics():
        for name in names:
            rr = api.RunResult(sources[name])
            for got, want in zip(rr.frames, oracles[name]["frames"]):
                assert (got.reached_mcs, got.actual_attempts) == (want["reached_mcs"], want["actual_attempts"])
        unknown = api.RunResult(sources["F1"]).frame_at(1)
        crossed = api.RunResult(sources["F1"]).frame_at(5)
        assert unknown.reached_mcs is None and crossed.reached_mcs > 5
        s = api.RunResult(sources["session"])
        assert s.status == "stopped" and s.scalars()[-1]["target_mcs"] is None
        assert [(f.actual_attempts, f.reached_mcs) for f in s.frames] == [(0,0.), (210,1.), (210,1.)]
        assert sum(a != b for a, b in zip(s.occupations(1), s.occupations(2))) == 1
        ambiguity = command("export", s.path, out / "ambiguous.xyz", "--target", 1, "--actual-attempts", 210, success=False)
        assert "ambig" in ambiguity.lower()
        return dict(frame_only=[1, None], crossed=[5, crossed.reached_mcs], exact_F3_terminal=[100,21000],
                    session_ambiguity=ambiguity, final_session_scalar_target=None, same_attempt_distinct_sites=1)

    def corruption():
        errors = {}
        if "scalar_only" in sources:
            assert api.RunResult(sources["scalar_only"]).scalars() and not api.RunResult(sources["scalar_only"]).frames
            errors["scalar_only"] = command("export", sources["scalar_only"], out / "scalar.xyz", "--index-space", success=False)
        base = sources["F1"]
        for kind in ("missing", "truncated", "extra", "bad_code", "frame_order", "frame_schedule", "bad_offset", "unbounded_path",
                     "unknown_schema", "unknown_resolved_schema", "failed", "incomplete", "truncated_scalar", "singular_basis"):
            path = out / ("damaged-" + kind)
            shutil.copytree(base, path)
            m, res = load(path / "run.json"), load(path / "resolved.json")
            data = path / m["outputs"]["frames"]
            if kind == "missing": data.unlink()
            elif kind == "truncated": data.write_bytes(data.read_bytes()[:-1])
            elif kind == "extra": data.write_bytes(data.read_bytes() + b"1")
            elif kind == "bad_code": data.write_bytes(data.read_bytes()[:-1] + bytes([255]))
            elif kind == "frame_order": m["frames"]["order"] = "x-fastest"
            elif kind == "frame_schedule": m["frames"]["targets_mcs"][1] = 2
            elif kind == "bad_offset":
                with (path / "observations.csv").open(newline="", encoding="utf-8") as handle:
                    rows = list(csv.DictReader(handle))
                rows[0]["frame_offset_bytes"] = "2"
                with (path / "observations.csv").open("w", newline="", encoding="utf-8") as h:
                    w = csv.DictWriter(h, fieldnames=list(rows[0]))
                    w.writeheader()
                    w.writerows(rows)
            elif kind == "unbounded_path": m["frames"]["file"] = m["outputs"]["frames"] = "../F1/occupations.u8"
            elif kind == "unknown_schema": m["schema"] = 9
            elif kind == "unknown_resolved_schema": res["schema"] = 9
            elif kind == "failed": m["status"] = "failed"
            elif kind == "incomplete": m["status"] = "running"
            elif kind == "truncated_scalar":
                scalar = path / "observations.csv"
                scalar.write_text(scalar.read_text().splitlines()[0] + "\n", encoding="utf-8")
            elif kind == "singular_basis":
                m["model"]["lattice"]["basis"][2] = [0,0,0]
                res["lattice"]["basis"][2] = [0,0,0]
            save(path / "run.json", m)
            save(path / "resolved.json", res)
            dest = out / ("broken-" + kind + ".xyz")
            errors[kind] = command("export", path, dest, success=False)
            assert not dest.exists() and not Path(str(dest)+".json").exists()
        for suffix, options in {"ordinal": ["--frames","3"], "target": ["--target","10"],
                                "label": ["--species","unlisted"]}.items():
            errors[suffix] = command("export", base, out / (suffix + ".xyz"), *options, success=False)
        return errors

    def basis():
        path = out / "no-unit"
        shutil.copytree(sources["F1"], path)
        run, resolved = load(path / "run.json"), load(path / "resolved.json")
        for units in (run["units"], run["model"]["units"], resolved["units"]): units.pop("length")
        save(path / "run.json", run)
        save(path / "resolved.json", resolved)
        missing = command("export", path, out / "no_unit.xyz", success=False)
        no_basis = sources.get("Generic")
        if no_basis is None:
            no_basis = out / "no-basis"
            shutil.copytree(sources["F1"], no_basis)
            run, resolved = load(no_basis / "run.json"), load(no_basis / "resolved.json")
            del run["model"]["lattice"]["basis"], resolved["lattice"]["basis"]
            save(no_basis / "run.json", run)
            save(no_basis / "resolved.json", resolved)
        missing_basis = command("export", no_basis, out / "no_basis.xyz", success=False)
        command("export", no_basis, out / "indices.xyz", "--index-space", "--frames", 0)
        m = load(out / "indices.xyz.json")["geometry"]
        assert m["mapping"] == "index-space" and m["unit"] == "dimensionless"
        mapping = {"basis": [[2,0,0],[.25,3,0],[0,.25,2]], "unit": "display_step"}
        save(out / "display.json", mapping)
        command("export", path, out / "display.xyz", "--display-map", out / "display.json", "--frames", 1)
        display = load(out / "display.xyz.json")["geometry"]
        assert (display["basis"], display["unit"], display["mapping"]) == (mapping["basis"], mapping["unit"], "display-map")
        return dict(missing_unit=missing, missing_basis=missing_basis, explicit_index=m, explicit_map=display)

    def xyz():
        result = {}
        for n in names:
            oracle = oracles[n]
            file = out / (n + ".xyz")
            command("export", sources[n], file)
            record = verify_export(file, oracle, list(range(len(oracle["frames"]))),
                                   list(range(len(oracle["species"]))), "all_sites")
            manifest = load(Path(str(file) + ".json"))
            assert manifest["run_json_sha256"] == sha(sources[n] / "run.json")
            assert manifest["worker"]["sha256"] == load(sources[n] / "run.json")["executable_sha256"]
            viewer = fixtures / "exports-v2" / (n + ".xyz")
            if viewer.exists():
                assert sha(viewer) == sha(file), "Published reader export differs from viewer input"
                assert sha(Path(str(viewer) + ".json")) == sha(Path(str(file) + ".json"))
            result[n] = record
        return result

    def subset():
        spec = [("F3", [2,0], ["V","A"], ["--frames",2,0]), ("F1", [1], ["A"], ["--target",1])]
        result = {}
        for n, order, labels, flags in spec:
            file = out / ("selected-" + n + ".xyz")
            command("export", sources[n], file, *flags, "--species", *labels)
            original = oracles[n]
            result[n] = verify_export(file, original, order, [original["species"].index(q) for q in labels], "named_species")
        return result

    def output_safety():
        file = out / "existing.xyz"
        file.write_bytes(b"disposable-existing-output")
        errors = {}
        for key, dest in [("existing", file), ("result", sources["F1"] / "derived.xyz"),
                          ("case", fixtures / "inputs/F3/derive.xyz")]:
            errors[key] = command("export", sources["F1"], dest, success=False)
            assert not Path(str(dest) + ".json").exists()
        assert file.read_bytes() == b"disposable-existing-output"
        sidecar = out / "occupied.xyz.json"
        sidecar.write_bytes(b"existing-manifest")
        errors["existing_manifest"] = command("export", sources["F1"], out / "occupied.xyz", success=False)
        assert sidecar.read_bytes() == b"existing-manifest" and not (out / "occupied.xyz").exists()
        damaged = out / "late-invalid-code"
        shutil.copytree(sources["F1"], damaged)
        data = damaged / "occupations.u8"
        data.write_bytes(data.read_bytes()[:-1] + bytes([255]))
        errors["failure_after_first_frame"] = command("export", damaged, out / "partial.xyz", success=False)
        assert not any(out.glob("partial.xyz*")) and not any(out.glob(".nanokmc-xyz-*"))
        return errors

    def six():
        summary = {}
        for name in variants:
            result = api.RunResult(sources[name])
            info = result.inspect()
            assert info["status"] == "completed" and info["worker"]["sha256"] == load(sources["F1"] / "run.json")["executable_sha256"]
            frames = result.frames
            scalar = result.scalars()
            assert len(frames) >= 2 and len(result.occupations(frames[-1].ordinal)) == result.site_count
            if name == "Classical":
                assert "actual_attempts" in scalar[-1] and "selected_proposals" not in scalar[-1]
            if name in ("BinaryNN", "Generic"):
                assert "selected_proposals" in scalar[-1]
            summary[name] = dict(model=info["method"], variation=info["variation"], evaluator=info["evaluator"],
                                 clock=info["clock"], frames=len(frames), columns=list(scalar[-1]))
        assert len({(v["model"],v["variation"]) for v in summary.values()}) == 6
        return summary

    register("R01", "Recorded metadata and all declared products, including relative-path relocation", metadata)
    register("R02", "Every recorded scalar, type, missing value and counter name matches the corresponding CSV", scalars)
    register("R03", "All F1–F4 per-site bytes, ordinals, targets and offsets exactly match the independent oracle", frames)
    register("R04", "All fixed sites, basis and cell vectors, origin and PBC match the independent oracle within 1e-8", geometry)
    register("R05", "Preserve exact attempts, crossed/unknown mean-clock time and disambiguate duplicate exact-boundary records", time_semantics)
    register("R06", "Detect missing, corrupt, mismatched, out-of-range and unsupported products", corruption)
    register("R07", "Physical output requires declared metric and unit; explicit index/display modes record their basis and units", basis)
    register("X01", "Full-site multi-frame XYZ fields, metadata, hashes and coordinates match all four independent oracles", xyz)
    register("X02", "Preserve requested order, subset labels and original site IDs in selected and single-state exports", subset)
    register("X03", "Refuse existing destinations, case/result locations and partial outputs; preserve all source inputs and runs", output_safety)
    if variants:
        register("U05", "Read frames and actual counters from all six real Stage11 solver routes", six)
    else:
        checks["U05"] = dict(status="not_run", actual="Optional archived six-worker records were not supplied.")
    after = {k: tree(v) for k, v in source_paths.items()}
    integrity = {"match": before == after, "paths": {k:str(v) for k,v in source_paths.items()}, "before": before, "after": after}
    save(out / "fixtures_integrity.json", integrity)
    assert integrity["match"], "Input or source result changed"
    versions = dict(python=platform.python_version(), platform=platform.platform(), reader_version=api.VERSION,
                    reader_sha256=sha(reader), isolated_sys_flags=str(sys.flags))
    save(out / "fixtures_checks.json", dict(environment=versions, argv=sys.argv, checks=checks,
         commands=commands, oracle_sha256={k: sha(fixtures/"oracle"/f"{k}.json") for k in names},
         inherited_fixture_baseline_sha256=sha(fixtures/"fixture-inventory.json"), integrity_sha256=sha(out/"fixtures_integrity.json")))
    for key, entry in checks.items():
        print(key, entry["status"], entry["actual"] if entry["status"] != "pass" else "")
    return int(any(e["status"] == "fail" for e in checks.values()))


if __name__ == "__main__":
    raise SystemExit(main())
