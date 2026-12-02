"""Exercise the case manifest as an editable FCC reservoir with timed observations."""

if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import argparse
import csv
import json
from pathlib import Path
import sys
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from nanokmc_case_session import CaseSession


def check_masked_edits(exe, directory, settings):
    case = directory / "masked"
    case.mkdir()
    settings = (settings.replace('species = ["A", "B"]', 'species = ["A", "B", "V"]')
                .replace('"all_unlike"', '[["A","V"],["B","V"]]')
                .replace('[[-0.5, 0.0], [0.0, -0.5]]', '[[0,0,0],[0,0,0],[0,0,0]]'))
    (case / "case.toml").write_text(settings, encoding="utf-8")
    ids = range(32)
    (case / "seed.csv").write_text("site_id,species\n" + "".join(
        f"{i},{i % 2}\n" for i in ids), encoding="ascii")

    with CaseSession(exe, case, directory / "forward") as a, CaseSession(exe, case, directory / "reverse") as b:
        coords = a.coordinates(ids)
        # Rebuild the physical edges independently from periodic half-cell coordinates.
        def distance_squared(i, j):
            differences = [abs(x - y) for x, y in zip(coords[i], coords[j])]
            return sum(min(d, 4 - d)**2 for d in differences)

        edges = [(i, j) for i in ids for j in range(i) if distance_squared(i, j) == 2]
        assert len(edges) == len(ids) * 12 // 2

        def compare():
            labels = a.read(ids)
            assert labels == b.read(ids) and a.stats() == b.stats()
            assert a.inventory() == b.inventory() == [labels.count(i) for i in range(3)]
            assert a.stats()["eligible"] == sum((labels[i] == 2) != (labels[j] == 2) for i, j in edges)
            # Check every key and reverse row, including edges changed at both ends.
            a.validate()
            b.validate()

        for session in (a, b):
            session.advance_to(7)
            assert session.stats()["selected"] == session.stats()["eligible"] == 0
        edits = [(0, 2), (2, 2), (3, 0), (4, 1)]
        a.apply(edits)
        b.apply(reversed(edits))
        compare()
        assert a.stats()["eligible"] > 0
        # Stop inside a skipped-trial interval with a positive remaining wait.
        for t in range(8, 64):
            selected = a.stats()["selected"]
            a.advance_to(t)
            b.advance_to(t)
            if a.stats()["selected"] == selected:
                break
        else:
            raise AssertionError("fixture did not reach a pending wait")
        old = a.read(ids)
        changed = (old[1] + 1) % 3
        for invalid in ([(1, changed), (32, 0)], [(1, changed), (2, 3)], [(1, changed), (1, old[1])]):
            try:
                a.apply(invalid)
            except ValueError:
                compare()
            else:
                raise AssertionError(f"accepted invalid edit batch {invalid}")
        a.apply([])
        a.apply([(i, old[i]) for i in reversed(ids)])
        # An ineffective/invalid batch must preserve the wait, RNG and dense-row order.
        for t in range(t + 1, 65):
            a.advance_to(t)
            b.advance_to(t)
            compare()
        assert a.stats()["accepted"] > 0


def check_configured_binary_cache(exe, directory, settings):
    case = directory / "sc"
    case.mkdir()
    settings = (settings.replace('preset = "fcc", conventional_cells = [2, 2, 2]',
                                 'preset = "sc", primitive_cells = [3, 3, 3]')
                .replace('[[-0.5, 0.0], [0.0, -0.5]]', '[[0,0],[0,0]]')
                .replace('clock = "exact_mcs"', 'variation = "binary_nn", clock = "exact_mcs"'))
    (case / "case.toml").write_text(settings, encoding="utf-8")
    (case / "seed.csv").write_text("site_id,species\n" + "".join(
        f"{i},0\n" for i in range(27)), encoding="ascii")
    with CaseSession(exe, case, directory / "sc-edits") as session:
        session.apply([(3, 1), (0, 1), (1, 1)])
        session.validate()  # Full species-1 neighbour recount after adjacent edits.
        session.advance_to(54)
        session.validate()
        assert session.stats()["accepted"] > 0 and session.inventory() == [24, 3]


def check_independent_schedules(exe, case, directory, settings, sites):
    manifest = case / "independent.toml"
    settings = (settings.replace("until = 2", "until = 2, accepted_events = true")
                .replace('at = [0, 1, 2], fields = ["occupations"]',
                         'at = [0, 2], frames_at = [1, 2]'))
    manifest.write_text(settings, encoding="utf-8")
    out = directory / "independent-session"
    with CaseSession(exe, manifest, out) as run:
        run.advance_to(sites)  # Frame only. No eligible exchange before the controller edit.
        before = run.stats()
        run.apply([(0, 1)])
        assert run.stats()["accepted"] == before["accepted"] == 0 and run.inventory() == [sites-1, 1]
        run.advance_to(2 * sites)
        previous = bytes(run.read(range(sites)))
        accepted = run.stats()["accepted"]
        run.apply((i, 1) for i in range(sites))  # Same attempt index as the scheduled observation.
    with (out / "observations.csv").open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert [(r["actual_attempts"], r["frame_offset_bytes"]) for r in rows] == [
        ("0", ""), (str(2 * sites), str(sites)), (str(2 * sites), str(2 * sites))]
    assert [r["observation_phase"] for r in rows] == ["scheduled", "scheduled", "controller_close"]
    assert previous.count(1) == 1
    assert (out / "occupations.u8").read_bytes() == bytes(sites) + previous + bytes([1]) * sites
    with (out / "accepted_events.csv").open(encoding="utf-8", newline="") as stream:
        events = list(csv.DictReader(stream))
    assert len(events) == accepted and accepted > 0
    assert all(sites < int(e["attempt"]) <= 2 * sites for e in events)
    receipt = json.loads((out / "run.json").read_text(encoding="utf-8"))
    assert receipt["frames"]["actual_attempts"] == [sites, 2 * sites, 2 * sites]


def check(exe, directory):
    case = directory / "case"
    case.mkdir()
    settings = '''schema = 1
species = ["A", "B"]
units = { energy = "model_energy" }
lattice = { preset = "fcc", conventional_cells = [2, 2, 2], boundary = "periodic" }
initial = { occupations = "seed.csv" }
exchange = { neighbours = "first", allowed = "all_unlike" }
law = { kind = "physical", pair_matrix = [[-0.5, 0.0], [0.0, -0.5]] }
run = { method = "newman_barkema", clock = "exact_mcs", until = 2, seed = 31, kBT = 0.5 }
observe = { at = [0, 1, 2], fields = ["occupations"] }
'''
    (case / "case.toml").write_text(settings, encoding="utf-8")
    count = 32
    (case / "seed.csv").write_text("site_id,species\n" + "".join(
        f"{i},0\n" for i in range(count)), encoding="ascii")
    result = directory / "reservoir result"
    with CaseSession(exe, case, result, controller={"name": "reservoir"}) as run:
        assert run.coordinates([0, 1]) == [(0, 0, 0), (0, 0, 2)]
        assert run.inventory() == [count, 0]
        run.advance_to(7)
        assert run.stats()["selected"] == 0
        before = run.stats()
        try:
            run.apply([(0, 1), (count + 1, 1)])
            raise AssertionError("Partly invalid edit batch was accepted")
        except ValueError:
            assert before == run.stats() and run.read([0]) == [0]
        run.apply([(0, 1)])
        assert run.inventory() == [count - 1, 1] and run.stats()["eligible"] == 12
        run.advance_to(2 * count)
        prior = bytes(run.read(range(count)))
        run.apply((i, 1) for i in range(count))
        run.validate()
    with (result / "observations.csv").open(newline="", encoding="utf-8") as stream:
        observations = list(csv.DictReader(stream))
    assert [int(row["actual_attempts"]) for row in observations] == [0, count, 2 * count, 2 * count]
    assert [int(row["count_1"]) for row in observations] == [0, 1, 1, count]
    assert observations[-1]["observation_phase"] == "controller_close"
    frames = (result / "occupations.u8").read_bytes()
    assert len(frames) == 4 * count and frames[:count] == bytes(count)
    assert frames[2 * count:3 * count] == prior and frames[3 * count:] == bytes([1]) * count
    receipt = json.loads((result / "run.json").read_text())
    assert receipt["status"] == "completed" and receipt["observation_count"] == 4
    assert receipt["controller"] == {"name": "reservoir"}

    early = directory / "partial"
    (case / "without_frames.toml").write_text(settings.replace('["occupations"]', '[]'), encoding="utf-8")
    with CaseSession(exe, case / "without_frames.toml", early) as run:
        run.advance_to(3)
    partial = json.loads((early / "run.json").read_text())
    assert partial["status"] == "stopped" and partial["terminal_observation"]["actual_attempts"] == 3
    assert not (early / "occupations.u8").exists()
    check_independent_schedules(exe, case, directory, settings, count)
    check_masked_edits(exe, directory, settings)
    check_configured_binary_cache(exe, directory, settings)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--work-dir", type=Path)
    options = parser.parse_args()
    with tempfile.TemporaryDirectory(prefix="case_session_", dir=options.work_dir) as tmp:
        check(options.exe, Path(tmp))
    print("Reservoir, masked edit order, invalid and no-op batches, binary caches and observations passed.")
