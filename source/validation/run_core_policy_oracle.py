"""Replay small CLI runs using canonical periodic geometry and whole-system energies."""

if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import argparse
import csv
import hashlib
import io
import json
import math
import os
import shutil
import subprocess
import zipfile
from collections import Counter
from itertools import product
from pathlib import Path

from fcc_trajectory_oracle import DIRECTIONS, mt19937_64, site_rows


HERE = Path(__file__).resolve().parent
XYZ = [(x, y, z) for x in range(8) for y in range(8) for z in range((x + y) % 2, 8, 2)]
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
CUSTOM = AXES + ((1, 1, 0),)
FULL = 1 << 64
TARGETS = (0, 1, 3, 6)
BINARY = ((-0.875, 0.25), (0.25, 0.125))
TERNARY = ((-0.75, 1.25, -0.5), (1.25, -0.25, 0.625), (-0.5, 0.625, 0.125))


def graph(topology):
    """Construct ordered proposal keys, then validate against Cartesian NN geometry."""
    if topology in ("FCC", "Packed"):
        directions = DIRECTIONS
        coords, extents = XYZ, (8, 8, 8)
    else:
        forward = {"SC": AXES, "BCC": AXES + ((1, 1, 1),), "Custom": CUSTOM}[topology]
        directions = forward + tuple(tuple(-v for v in r) for r in forward)
        coords, extents = [(x, y, z // 2) for x, y, z in XYZ], (8, 8, 4)
    ids = {p: i for i, p in enumerate(coords)}

    def translate(p, delta):
        return ids[tuple((x + dx) % n for x, dx, n in zip(p, delta, extents))]

    neighbors = [[translate(p, d) for d in directions] for p in coords]
    if topology == "BCC":
        # All eight body diagonals in Cartesian half-unit-cell coordinates,
        # transformed to integer coefficients of (1,1,-1), (1,-1,1), (-1,1,1).
        physical_offsets = [((x+y)//2, (x+z)//2, (y+z)//2)
                            for x, y, z in product((-1, 1), repeat=3)]
    else:
        def is_neighbor(dx, dy, dz):
            squared = dx*dx + dy*dy + dz*dz
            if topology in ("FCC", "Packed"):
                return squared == 2
            return squared == 1 or (topology == "Custom" and dx == dy != 0 and dz == 0)
        physical_offsets = [d for d in product((-1, 0, 1), repeat=3) if is_neighbor(*d)]
    physical = [set(translate(p, off) for off in physical_offsets) for p in coords]
    half = len(directions) // 2
    for i, row in enumerate(neighbors):
        assert i not in row and len(set(row)) == len(row) == 2*half
        assert set(row) == physical[i]
        assert all(i in physical[j] for j in row)
    seen, pending = {0}, [0]
    while pending:
        for j in physical[pending.pop()]:
            if j not in seen:
                seen.add(j)
                pending.append(j)
    assert len(seen) == len(coords)
    # Independent unordered bonds used to sum H and audit structural eligibility.
    bonds = [(i, j) for i, row in enumerate(physical) for j in sorted(row) if i < j]
    assert len(bonds) == half*len(coords)
    opposite = [directions.index(tuple(-v for v in r)) for r in directions]
    return neighbors, bonds, opposite


def prepare(run, topology, engine, matrix, mask, edge_models, neighbors):
    shutil.copytree(HERE.parent / "examples/ternary_pair_energies", run)
    cfg = run / "nanokmc.in"
    settings = cfg.read_text().replace("KMCActiveFilteredGeneric", "KMCActiveFiltered" + engine)
    if len(matrix) == 2:
        settings = "\n".join(row for row in settings.splitlines() if "(3)" not in row)
        settings = settings.replace("NSpecies=3;", "NSpecies=2;")
        settings = settings.replace("0.375 0.25 0.375", "0.375 0.625")
    if topology != "FCC":
        settings += f'\nCoreTopology="{topology}";\n'
    if topology == "Custom":
        settings += 'CoreVectorsFile="vectors.txt";\n'
        (run / "vectors.txt").write_text("".join(f"{x} {y} {z}\n" for x, y, z in CUSTOM))
    if topology == "Packed":
        settings += 'CoreVectorsFile="vectors.txt";\n'
        (run / "vectors.txt").write_text("".join(f"{x} {y} {z}\n" for x, y, z in DIRECTIONS[:6]))
    if mask:
        settings += '\nExchangeMaskFile="mask.txt";\n'
        (run / "mask.txt").write_text("0 0 1\n0 0 1\n1 1 0\n")
    (run / "pair_energies.txt").write_text("".join(" ".join(map(str, row))+"\n" for row in matrix))
    overrides = {}
    if edge_models:
        settings += '\nEdgePairEnergyFile="edges.txt";\n'
        lines = []
        half = len(neighbors[0])//2
        for key in range(0, half*len(XYZ), 5):
            i, direction = divmod(key, half)
            j = neighbors[i][direction]
            a, b = (key//5) % len(matrix), (key//11) % len(matrix)
            edge_matrix = [list(row) for row in matrix]
            value = matrix[a][b] + (2 if key % 2 else -1.75)
            edge_matrix[a][b] = edge_matrix[b][a] = value
            overrides[min(i,j), max(i,j)] = edge_matrix
            x, y, z = XYZ[i]
            lines.append(f"{x} {y} {z} {direction} {a} {b} {value}\n")
        (run / "edges.txt").write_text("".join(lines))
    fields = []
    if edge_models:
        settings += '\nSiteEnergiesFile="field.txt";\n'
        lines = []
        for site in range(2, len(XYZ), 3):
            x, y, z = XYZ[site]
            species = (site//3) % len(matrix)
            field = 2.125 if site % 2 else -1.875
            fields.append((site,species,field))
            lines.append(f"{x} {y} {z} {species} {field}\n")
        (run / "field.txt").write_text("".join(lines))
    cfg.write_text(settings)
    (run / "output/CalcData.csv").write_text("".join(f"{t};"+"0;"*(4+len(matrix))+"\n" for t in TARGETS))
    (run / "output/bit").mkdir(exist_ok=True)
    (run / "evaluation").mkdir(exist_ok=True)
    return overrides, fields


def replay(run, topology, engine, matrix, mask, edge_models, exe, env, probe=None):
    grid, bonds, opposite = graph(topology)
    half = len(grid[0]) // 2
    overrides, fields = prepare(run, topology, engine, matrix, mask, edge_models, grid)
    if probe is not None:
        probe_run = run/"probe"
        probe_run.mkdir()
        for config in run.iterdir():
            if config.is_file():
                shutil.copy2(config,probe_run/config.name)
        shutil.copytree(run/"output",probe_run/"output")
        (probe_run/"evaluation").mkdir()
        with (probe_run/"console.log").open("w") as log:
            p = subprocess.run([str(probe)], cwd=probe_run, env=env, stdout=log, stderr=log)
        assert not p.returncode, (probe_run/"console.log").read_text()[-1500:]
    with (run / "console.log").open("w") as log:
        status = subprocess.run([str(exe), str(run)], cwd=run, env=env, stdout=log, stderr=log)
    if status.returncode:
        raise RuntimeError(f"{run.name}: exit {status.returncode}\n" + (run/"console.log").read_text()[-3000:])
    with (run/"evaluation/Benchmark.csv").open() as f:
        records = list(csv.DictReader(f, delimiter=";"))
    assert len(records) == len(TARGETS)
    occupations = run/"evaluation/CSV"
    initial = site_rows(occupations/"00000000.csv")
    assert [row[:3] for row in initial] == XYZ
    rng = mt19937_64(1)
    labels = []
    for _ in XYZ:
        value = next(rng)
        labels.append(0 if value < 3*FULL//8 else (2 if len(matrix)==3 and value >= 5*FULL//8 else 1))
    assert labels == [row[3] for row in initial]
    populations = Counter(labels)
    physical_edges = [(i, j, overrides.get((i, j), matrix)) for i, j in bonds]

    def energy_parts():
        total = homogeneous = forbidden_energy = 0.0
        for i, j, interaction in physical_edges:
            a, b = labels[i], labels[j]
            e = interaction[a][b]
            total += e
            homogeneous += matrix[a][b]
            if mask and {a,b} == {0,1}:
                forbidden_energy += e
        field = sum(value for i, species, value in fields if labels[i] == species)
        return total + field, homogeneous + field, forbidden_energy, field

    def eligible(a, b):
        return a != b and (not mask or a == 2 or b == 2)

    active = [i*half+d for i, row in enumerate(grid) for d, j in enumerate(row[:half])
              if eligible(labels[i], labels[j])]
    index = {key: slot for slot, key in enumerate(active)}
    energy, uniform_energy, forbidden_energy, field = energy_parts()
    audited = 0
    if probe is not None:
        data = (probe_run/"probe.tsv").read_text().splitlines()
        assert len(data) == len(bonds)
        for key, row in enumerate(data):
            fi, fd, fj, fa, fb, member, delta = row.split()
            i, d = divmod(key, half)
            j = grid[i][d]
            a, b = labels[i], labels[j]
            assert [int(fi),int(fd),int(fj),int(fa),int(fb),int(member)] == [i,d,j,a,b,int(eligible(a,b))]
            labels[i],labels[j] = b,a
            trial = energy_parts()[0]
            labels[i],labels[j] = a,b
            assert float(delta) == trial - energy, (run.name,i,d,delta,trial-energy)
            audited += 1
    included = {tuple(sorted((labels[i], labels[j]))) for i,j in bonds}
    if mask:
        assert (0,1) in included and forbidden_energy != 0
    wall_steps = 0
    frac = 0.0
    accepted_types = Counter()
    affecting_overrides = affecting_forbidden_contacts = shared_override_effects = 0
    affecting_fields = 0
    signs = Counter()
    results = []
    for target, record in zip(TARGETS, records):
        attempts = accepts = 0
        while wall_steps < target:
            dt = half / len(active)
            word = next(rng)
            while word < FULL % len(active):
                word = next(rng)
            i, direction = divmod(active[word % len(active)], half)
            j = grid[i][direction]
            a, b = labels[i], labels[j]
            assert eligible(a, b)
            labels[i], labels[j] = b, a
            total, uniform, forbidden, site_field = energy_parts()
            delta = total - energy
            affects = delta != uniform - uniform_energy
            affecting_overrides += affects
            affecting_forbidden_contacts += forbidden != forbidden_energy
            affecting_fields += site_field != field
            if affects and set(grid[i]) & set(grid[j]):
                shared_override_effects += 1
            signs[(delta > 0) - (delta < 0)] += 1
            p = 1.0 if delta <= 0 else math.exp(-delta/.75)
            if p == 1.0 or next(rng) < int(FULL*p):
                accepts += 1
                energy, uniform_energy, forbidden_energy, field = total, uniform, forbidden, site_field
                accepted_types[tuple(sorted((a,b)))] += 1
                for site, partner, old, new in ((i,j,a,b), (j,i,b,a)):
                    for d, k in enumerate(grid[site]):
                        if k == partner:
                            continue
                        old_member = eligible(old, labels[k])
                        member = eligible(new, labels[k])
                        if member == old_member:
                            continue
                        key = site*half+d if d < half else k*half+opposite[d]
                        if member:
                            assert key not in index
                            index[key] = len(active)
                            active.append(key)
                        else:
                            slot = index.pop(key)
                            last = active.pop()
                            if slot < len(active):
                                active[slot] = last
                                index[last] = slot
            else:
                labels[i], labels[j] = a, b
            attempts += 1
            frac += dt
            if frac >= 1:
                wall_steps += 1
                frac -= 1
        measured = site_rows(occupations/f"{target:08}.csv")
        assert measured == [(*p,s) for p,s in zip(XYZ,labels)], (run.name,target,"occupations")
        unequal = sum(labels[i] != labels[j] for i,j in bonds)
        assert len(active) == sum(eligible(labels[i],labels[j]) for i,j in bonds)
        expected = dict(CalcDataStep=target, TotalAtoms=len(XYZ), CoordinationNumber=2*half,
                        TotalUndirectedBonds=len(bonds), UnequalBondCount=unequal,
                        NJumpsRecord=attempts, NAcceptedRecord=accepts, BondNumberInternal=len(active))
        for s in range(len(matrix)):
            expected[f"AtomNumber{s}"] = populations[s]
        for k, v in expected.items():
            assert int(record[k]) == v, (run.name,target,k,record[k],v)
        assert math.isclose(float(record["CommonMCSExact"]), wall_steps+frac, abs_tol=1e-12)
        results.append(dict(target=target, attempts=attempts, accepts=accepts, eligible=len(active),
                            unequal=unequal, hamiltonian=energy, mcs=wall_steps+frac))
    assert signs[-1] and signs[1]
    if edge_models:
        assert affecting_overrides
        assert affecting_fields
    if edge_models and topology in ("FCC","Custom"):
        assert shared_override_effects
    if mask:
        assert affecting_forbidden_contacts
        assert set(accepted_types) == {(0,2),(1,2)}
    return dict(topology=topology, engine=engine, species=len(matrix), forbidden_AB=mask,
                exact_frozen_incident_energy_differences=audited,
                bonds=len(bonds), sites=len(XYZ), edge_specific_overrides=len(overrides),
                proposals_changing_AB_contact_energy=affecting_forbidden_contacts,
                proposals_with_edge_specific_energy_change=affecting_overrides,
                proposals_changing_site_field_energy=affecting_fields,
                proposals_with_shared_neighbors_and_override_effect=shared_override_effects,
                accepted_by_pair={f"{a}-{b}":v for (a,b),v in accepted_types.items()},
                checkpoints=results)


def archive_snapshots(run):
    snapshots = {}
    with zipfile.ZipFile(run/"output/bit/data.zip") as archive:
        for name in archive.namelist():
            if name.endswith(".zip"):
                with zipfile.ZipFile(io.BytesIO(archive.read(name))) as inner:
                    for member in inner.namelist():
                        if member.endswith(".dat"):
                            snapshots[Path(member).name] = inner.read(member)
    assert set(snapshots) == {f"{target:08}.dat" for target in TARGETS}
    return snapshots


def validate_boundaries(out, exe, env):
    results = {}
    fixtures = (
        ("asymmetric_mask", "FCC", "ExchangeMaskFile", "0 1 1\n0 0 1\n1 1 0\n", "symmetric"),
        ("periodic_self_edge", "Custom", "CoreVectorsFile", "8 0 0\n", "wraps onto the origin"),
        ("duplicate_physical_pair", "FCC", "EdgePairEnergyFile",
         "0 0 0 0 0 1 3\n0 0 0 0 1 0 3\n", "repeated"),
        ("field_on_unsupported_solver", "FCC", "SiteEnergiesFile", "0 0 0 0 2\n", "Active-Filtered"),
        ("absorbing_mask", "FCC", "ExchangeMaskFile", "0 0 0\n0 0 0\n0 0 0\n", None),
    )
    for name, topology, option, content, expected in fixtures:
        run = out/name
        prepare(run, topology, "Generic", TERNARY, False, False, graph(topology)[0])
        cfg = run/"nanokmc.in"
        settings = cfg.read_text()
        if option == "CoreVectorsFile":
            (run/"vectors.txt").write_text(content)
        else:
            settings += f'\n{option}="test.txt";\n'
            (run/"test.txt").write_text(content)
        if name == "field_on_unsupported_solver":
            settings = "\n".join(row for row in settings.splitlines()
                                 if not row.startswith(("PairEnergiesFile", "ParticleTracking")))
            settings = settings.replace("KMCActiveFilteredGeneric", "KMCClassical")
        cfg.write_text(settings)
        with (run/"console.log").open("w") as log:
            process = subprocess.run([str(exe), str(run)], cwd=run, env=env, stdout=log, stderr=log)
        output = (run/"console.log").read_text()
        if expected is not None:
            assert process.returncode == 2 and expected.lower() in output.lower(), (name,output[-1200:])
            assert "RunMC - StepCount" not in output
        else:
            assert process.returncode == 0, output[-1200:]
            with (run/"evaluation/Benchmark.csv").open() as f:
                records = list(csv.DictReader(f, delimiter=";"))
            assert len(records) == len(TARGETS)
            initial = (run/"evaluation/CSV/00000000.csv").read_bytes()
            for target, record in zip(TARGETS,records):
                assert all(int(record[k]) == 0 for k in ("BondNumberInternal","NJumpsRecord","NAcceptedRecord"))
                assert int(record["UnequalBondCount"]) > 0
                assert (run/f"evaluation/CSV/{target:08}.csv").read_bytes() == initial
        results[name] = process.returncode
        print(f"PASS {name}", flush=True)
    results["absorbing_restart_changed_seed"] = verify_absorbing_restart(out, exe, env)
    return results


def verify_absorbing_restart(out, exe, env):
    source = out/"absorbing_mask"
    run = out/"absorbing_restart_changed_seed"
    initial = (source/"evaluation/CSV/00000000.csv").read_bytes()
    shutil.copytree(source,run)
    config = run/"nanokmc.in"
    config.write_text(config.read_text().replace("Seed=1;", "Seed=2;"))
    with (run/"output/CalcData.csv").open("a") as sched:
        sched.write("7;" + "0;"*7 + "\n")
    with (run/"console.log").open("w") as log:
        process = subprocess.run([str(exe), str(run)], cwd=run, env=env, stdout=log, stderr=log)
    assert process.returncode == 0, (run/"console.log").read_text()[-1800:]
    with (run/"evaluation/Benchmark.csv").open() as f:
        records = list(csv.DictReader(f, delimiter=";"))
    assert [int(r["CalcDataStep"]) for r in records] == list(TARGETS) + [7]
    assert all(int(r["BondNumberInternal"]) == int(r["NJumpsRecord"]) == int(r["NAcceptedRecord"]) == 0
               for r in records)
    for target in (*TARGETS, 7):
        assert (run/f"evaluation/CSV/{target:08}.csv").read_bytes() == initial
    print("PASS absorbing_restart_changed_seed", flush=True)
    return process.returncode


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True, help="New or empty directory")
    parser.add_argument("--tools", type=Path, help="Optional directory with zip/unzip adapters")
    parser.add_argument("--legacy-exe", type=Path, help="Optional archived optimized FCC executable")
    parser.add_argument("--energy-probe", type=Path, help="Optional validation-only core_policy_probe executable")
    parser.add_argument("--reference-only", action="store_true", help="Run only two standard FCC fixtures")
    args = parser.parse_args()
    out, exe = args.out.resolve(), args.exe.resolve()
    out.mkdir(parents=True, exist_ok=True)
    if any(out.iterdir()):
        raise ValueError(f"Expected an empty directory: {out}")
    env = os.environ.copy()
    if args.tools:
        env["PATH"] = os.pathsep.join((str(args.tools.resolve()), env["PATH"]))
    scenarios = [
        ("fcc_generic", "FCC", "Generic", TERNARY, False, False),
        ("fcc_binary", "FCC", "BinaryNN", BINARY, False, False),
        ("packed_generic", "Packed", "Generic", TERNARY, False, False),
        ("packed_binary", "Packed", "BinaryNN", BINARY, False, False),
        ("fcc_masked_edges", "FCC", "Generic", TERNARY, True, True),
        ("sc_binary", "SC", "BinaryNN", BINARY, False, False),
        ("bcc_generic_edges", "BCC", "Generic", BINARY, False, True),
        ("bcc_binary_edges", "BCC", "BinaryNN", BINARY, False, True),
        ("custom_binary", "Custom", "BinaryNN", BINARY, False, False),
        ("custom_masked_edges", "Custom", "Generic", TERNARY, True, True),
    ]
    details = {}
    if args.reference_only:
        scenarios = scenarios[:2]
    for name, *model in scenarios:
        probe = args.energy_probe.resolve() if args.energy_probe else None
        details[name] = replay(out/name, *model, exe, env, probe)
        print(f"PASS {name}", flush=True)
    matching_bits = []
    if not args.reference_only:
        for name in ("generic", "binary"):
            assert archive_snapshots(out/f"fcc_{name}") == archive_snapshots(out/f"packed_{name}")
            matching_bits.append([f"fcc_{name}", f"packed_{name}"])
    if args.legacy_exe:
        legacy = args.legacy_exe.resolve()
        for case, *model in scenarios[:2]:
            archived = replay(out/("archived_"+case), *model, legacy, env)
            assert archived["checkpoints"] == details[case]["checkpoints"]
            assert archive_snapshots(out/("archived_"+case)) == archive_snapshots(out/case)
            matching_bits.append(["archived_"+case, case])
    summary = dict(executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(), scenarios=details,
                   matching_checkpoint_payloads=matching_bits)
    if not args.reference_only:
        summary["boundary_fixtures"] = validate_boundaries(out, exe, env)
    if args.legacy_exe:
        summary["archived_executable_sha256"] = hashlib.sha256(legacy.read_bytes()).hexdigest()
    (out/"oracle.json").write_text(json.dumps(summary, indent=2)+"\n")


if __name__ == "__main__":
    main()
