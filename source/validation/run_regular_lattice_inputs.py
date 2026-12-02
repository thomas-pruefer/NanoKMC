"""Exercise three exchange inputs for a ternary Hamiltonian on three periodic lattices."""
if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import argparse
import csv
import hashlib
import itertools
import json
import math
import os
import re
import subprocess
import tempfile
from collections import Counter
from pathlib import Path


SOURCE = Path(__file__).resolve().parents[1]
CASES = {
    "BCC": [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)],
    "Custom": [(1, 0, 0), (1, 1, 0), (0, 1, 1)],
    "FCC": [(1, 0, 1), (0, -1, 1), (-1, 0, 1), (0, 1, 1), (1, 1, 0), (-1, 1, 0)],
}
MATRIX = ((-1, 0.25, 0), (0.25, -0.5, 0.5), (0, 0.5, -0.75))
TARGETS = (0, 1, 4, 10)


def write_model(run, topology, mode):
    run.mkdir()
    (run / "output").mkdir()
    (run / "output/CalcData.csv").write_text("".join(f"{t};" + "0;" * 7 + "\n" for t in TARGETS))
    settings = (SOURCE / "examples/ternary_pair_energies/nanokmc.in").read_text()
    settings = re.sub(r"^(?:PairEnergiesFile|Ea|kn[xyz])=.*;\s*$", "", settings, flags=re.MULTILINE)
    settings += f"\nEa=0;\nCoreTopology={topology};\nCoreBoxCells="
    settings += "5 6 7;\n" if topology == "FCC" else "7 9 11;\n"
    settings += "AttemptClock=exact;\nLocalStencilFile=stencil.dat;\n"
    vectors = CASES[topology]
    if topology == "Custom":
        settings += "CoreVectorsFile=exchanges.dat;\n"
        (run / "exchanges.dat").write_text("".join(f"{x} {y} {z}\n" for x, y, z in vectors))

    # Each endpoint interacts with just the two sites at +/-h along z.
    h = 4 if topology == "FCC" else 2
    rows = []
    for direction, (dx, dy, dz) in enumerate(vectors):
        for x, y, z in [(0, 0, h), (0, 0, -h), (dx, dy, dz+h), (dx, dy, dz-h)]:
            rows.append(f"{direction} {x} {y} {z}\n")
    (run / "stencil.dat").write_text("".join(rows))
    deltas, probabilities, mobilities = [], [], []
    for a, b, u, v, w, t in itertools.product(range(3), repeat=6):
        before = MATRIX[a][u] + MATRIX[a][v] + MATRIX[b][w] + MATRIX[b][t]
        after = MATRIX[b][u] + MATRIX[b][v] + MATRIX[a][w] + MATRIX[a][t]
        mobility = (1 + (u + 2*w) % 4) / 4
        deltas.append(after - before)
        mobilities.append(mobility)
        probabilities.append(mobility * min(1, math.exp(-(after-before) / 0.75)))
    if mode != "probability":
        settings += "LocalMobilityFile=mobility.dat;\n"
        (run / "mobility.dat").write_text(" ".join(map(str, mobilities)))
    if mode == "physical":
        settings += "EnergyShellsFile=shell.dat;\n"
        upper = [MATRIX[i][j] for i in range(3) for j in range(i, 3)]
        (run / "shell.dat").write_text(f"0 0 {h} " + " ".join(map(str, upper)) + "\n")
    elif mode == "delta":
        settings += "ExchangeEnergyChangesFile=delta.dat;\nExchangeTableLayout=local-positions;\n"
        (run / "delta.dat").write_text(" ".join(map(str, deltas)))
    else:
        settings += "LocalPositionProbabilitiesFile=probability.dat;\n"
        (run / "probability.dat").write_text(" ".join(map(str, probabilities)))
    (run / "nanokmc.in").write_text(settings)


def result(run, topology):
    dims = (10, 12, 14) if topology == "FCC" else (7, 9, 11)
    sites = math.prod(dims) // (2 if topology == "FCC" else 1)
    with (run / "evaluation/Benchmark.csv").open() as f:
        records = list(csv.DictReader(f, delimiter=";"))
    assert [int(r["CalcDataStep"]) for r in records] == list(TARGETS)
    checked = []
    for target, record in zip(TARGETS, records):
        path = run / f"evaluation/CSV/{target:08}.csv"
        state = {}
        for row in path.read_text().splitlines():
            x, y, z, species = map(int, row.split(";")[:4])
            key = (x, y, z if topology == "FCC" else z//2)
            assert key not in state
            state[key] = species
        assert len(state) == sites
        edges = 0
        for (x, y, z), label in state.items():
            for dx, dy, dz in CASES[topology]:
                destination = ((x+dx)%dims[0], (y+dy)%dims[1], (z+dz)%dims[2])
                edges += label != state[destination]
        assert int(record["BondNumberInternal"]) == int(record["UnequalBondCount"]) == edges
        counts = Counter(state.values())
        assert all(int(record[f"AtomNumber{i}"]) == counts[i] > 0 for i in range(3))
        assert float(record["CommonMCSExact"]) == target
        checked.append([target, hashlib.sha256(path.read_bytes()).hexdigest(), edges,
                        int(record["NJumpsRecord"]), int(record["NAcceptedRecord"])])
    assert all(r[3] > r[4] > 0 for r in checked[1:])
    return checked


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    args = parser.parse_args()
    exe = args.exe.resolve()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    dest = Path(tempfile.mkdtemp(prefix="ternary_", dir=args.work_dir)).resolve()
    print(dest, flush=True)
    report = {"executable_sha256": hashlib.sha256(exe.read_bytes()).hexdigest(), "cases": {}}
    for topology in CASES:
        for mode in ("physical", "delta", "probability"):
            run = dest / f"{topology}_{mode}"
            write_model(run, topology, mode)
            with (run / "console.log").open("w") as log:
                subprocess.run([str(exe), str(run)], check=True, stdout=log,
                               stderr=subprocess.STDOUT, cwd=run, env=os.environ.copy())
            checked = result(run, topology)
            if mode == "physical":
                report["cases"][topology] = checked
            else:
                assert checked == report["cases"][topology], (topology, mode, checked)
    (dest / "results.json").write_text(json.dumps(report, indent=2) + "\n")
    print("Matched all three inputs for ternary FCC, BCC and custom vectors at four exact-clock checkpoints.")


if __name__ == "__main__":
    main()
