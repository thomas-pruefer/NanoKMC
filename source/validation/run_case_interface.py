"""Exercise the public case entry point and independently recount saved occupations."""

if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import argparse
import csv
import itertools
import json
import random
import subprocess
import tempfile
from pathlib import Path


FORWARD = {
    "fcc": ((1, 0, 1), (0, -1, 1), (-1, 0, 1), (0, 1, 1), (1, 1, 0), (-1, 1, 0)),
    "bcc": ((1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 1)),
    "sc": ((1, 0, 0), (0, 1, 0), (0, 0, 1)),
}
PHYSICAL = '{ kind = "physical", pair_matrix = [[-0.5, 0.0], [0.0, -0.5]] }'
POSITIONAL = ('{ kind = "probability", layout = "fcc_binary_positions18_v1", '
              'values = "table.dat", applies_at_kBT = 0.5 }')
DELTA = '{ kind = "delta_h", layout = "fcc_binary_counts_v1", values = "table.dat" }'
TERNARY = '{ kind = "physical", pair_matrix = [[0,0,0], [0,0,0], [0,0,0]] }'
TARGETS = (0, 2, 20)


def example(path, *, grid="fcc", method="newman_barkema", variation=None, law=PHYSICAL,
            species=("A", "B"), minority=None, allowed="all_unlike", frames=True):
    path.mkdir()
    cells = (4, 4, 4) if grid == "fcc" else (5, 6, 7)
    shape = tuple(2 * n for n in cells) if grid == "fcc" else cells
    coords = [c for c in itertools.product(*(range(n) for n in shape))
              if grid != "fcc" or sum(c) % 2 == 0]
    rng = random.Random(10)
    labels = bytes(rng.randrange(len(species)) for _ in coords)
    if minority is not None:
        labels = bytes([minority]) + bytes([1 - minority]) * (len(coords) - 1)
    with (path / "occupations.csv").open("w", newline="", encoding="utf-8") as fout:
        w = csv.writer(fout)
        w.writerow(("site_id", "x", "y", "z", "species", "label"))
        # The mapping is explicit; file row order can change.
        for i in reversed(range(len(coords))):
            w.writerow((i, *coords[i], labels[i], species[labels[i]]))
    dims = "conventional_cells" if grid == "fcc" else "primitive_cells"
    clock = "mean_mcs" if method != "newman_barkema" else "exact_mcs"
    variation_field = f', variation = "{variation}"' if variation else ""
    fields = ["occupations"] if frames else []
    (path / "case.toml").write_text(
        f'schema = 1\nspecies = {json.dumps(species)}\nunits = {{ energy = "model_energy" }}\n'
        f'lattice = {{ preset = "{grid}", {dims} = {json.dumps(cells)}, boundary = "periodic" }}\n'
        'initial = { occupations = "occupations.csv" }\n'
        f'exchange = {{ neighbours = "first", allowed = {json.dumps(allowed)} }}\n'
        f'law = {law}\n'
        f'run = {{ method = "{method}", clock = "{clock}", seed = 11, '
        f'kBT = 0.5, until = {TARGETS[-1]}{variation_field} }}\n'
        f'observe = {{ at = {json.dumps(TARGETS)}, fields = {json.dumps(fields)} }}\n',
        encoding="utf-8")
    index = {c: i for i, c in enumerate(coords)}
    edges = [(i, index[tuple((pos + step) % extent for pos, step, extent in zip(c, v, shape))])
             for i, c in enumerate(coords) for v in FORWARD[grid]]
    return labels, edges


def launch(exe, case, result):
    return subprocess.run([str(exe), "case", str(case), "--output", str(result)],
                          capture_output=True, text=True, errors="replace", timeout=90)


def run_model(exe, work, name, *, table=None, **options):
    case, output = work / name, work / (name + "_results")
    initial, edges = example(case, **options)
    if table is not None:
        (case / "table.dat").write_text(table, encoding="ascii")
    before = {f.name: f.read_bytes() for f in case.iterdir()}
    cp = launch(exe, case, output)
    assert cp.returncode == 0, (name, cp.stdout, cp.stderr)
    assert before == {f.name: f.read_bytes() for f in case.iterdir()}, name
    info = json.loads((output / "run.json").read_text(encoding="utf-8"))
    assert info["status"] == "completed" and info["site_count"] == len(initial), (name, info)
    with (output / "observations.csv").open(encoding="utf-8", newline="") as fin:
        rows = list(csv.DictReader(fin))
    assert tuple(float(r["target_mcs"]) for r in rows) == TARGETS, (name, rows)
    assert all(float(r["actual_mcs"]) >= t for t, r in zip(TARGETS, rows))
    if info["clock"] == "exact_mcs":
        assert [int(r["actual_attempts"]) for r in rows] == [t * len(initial) for t in TARGETS]
    if not options.get("frames", True):
        assert not (output / "occupations.u8").exists(), name
        return info, rows, []
    data = (output / "occupations.u8").read_bytes()
    assert len(data) == len(initial) * len(rows), name
    frames = []
    for row in rows:
        offset = int(row["frame_offset_bytes"])
        frame = data[offset:offset + len(initial)]
        frames.append(frame)
        assert offset == (len(frames) - 1) * len(initial)
        for s in set(initial):
            assert frame.count(s) == initial.count(s) == int(row[f"count_{s}"]), name
        unlike = sum(frame[i] != frame[j] for i, j in edges)
        assert int(row["unlike_edges"]) == unlike, (name, unlike, row)
        if "eligible_edges" in row and row["eligible_edges"]:
            eligible = unlike
            if options.get("allowed", "all_unlike") != "all_unlike":
                codes = {label: i for i, label in enumerate(options["species"])}
                pairs = {frozenset(codes[x] for x in pair) for pair in options["allowed"]}
                eligible = sum(frozenset((frame[i], frame[j])) in pairs for i, j in edges)
            assert int(row["eligible_edges"]) == eligible, (name, eligible, row)
    assert frames[0] == initial, name
    return info, rows, frames


def check_cases(exe, work):
    native, native_rows, baseline = run_model(exe, work, "fcc default")
    assert native["variation"] == "binary_nn" and "cached" in native["evaluator"]
    generic, rows, frames = run_model(exe, work, "fcc_generic", variation="generic")
    assert generic["variation"] == "generic" and frames == baseline
    assert [r["selected_proposals"] for r in rows] == [r["selected_proposals"] for r in native_rows]
    _, scalar, _ = run_model(exe, work, "fcc_scalars", frames=False)
    for row, reference in zip(scalar, native_rows):
        for field in ("actual_mcs", "selected_proposals", "accepted_exchanges", "unlike_edges"):
            assert row[field] == reference[field], field
    _, _, delta = run_model(exe, work, "fcc_delta", law=DELTA, table=" ".join(map(str, range(-7, 8))))
    assert delta == baseline

    bcc, rows, frames = run_model(exe, work, "bcc", grid="bcc")
    assert int(rows[-1]["accepted_exchanges"]) > 0 and frames[0] != frames[-1]
    _, _, reference = run_model(exe, work, "bcc_generic", grid="bcc", variation="generic")
    assert frames == reference, bcc
    masked, rows, frames = run_model(exe, work, "ternary", grid="sc", species=("A", "B", "V"),
                                     allowed=[["A", "V"]], law=TERNARY)
    assert masked["variation"] == "generic" and int(rows[-1]["accepted_exchanges"]) > 0
    assert frames[0] != frames[-1]
    assert all((a == 1) == (b == 1) for frame in frames for a, b in zip(frames[0], frame))

    # With just one minority atom on FCC, every eligible bond has the same spectator key.
    # Choose opposite responses at key 0 and key 262143 under one explicitly ordered law.
    table = "0\n" * (2**18 - 1) + "1\n"
    for minority in (0, 1):
        info, rows, frames = run_model(exe, work, f"positional_{minority}", minority=minority,
                                       law=POSITIONAL, table=table)
        assert "position" in info["evaluator"] and info["layout"] == "fcc_binary_positions18_v1"
        selected, accepted = int(rows[-1]["selected_proposals"]), int(rows[-1]["accepted_exchanges"])
        assert selected > 0 and accepted == (selected if minority == 0 else 0), (minority, rows)
        if minority == 1:
            assert all(frame == frames[0] for frame in frames)
    for method in ("classical", "partial_filter", "rate_category", "exact_class"):
        info, _, _ = run_model(exe, work, method, method=method)
        assert info["method"] == method
    bad, output = work / "unsupported", work / "unsupported_results"
    example(bad, method="exact_class", law=POSITIONAL)
    (bad / "table.dat").write_text(table, encoding="ascii")
    cp = launch(exe, bad, output)
    assert cp.returncode != 0 and "exact_class" in (cp.stdout + cp.stderr).lower(), (cp.stdout, cp.stderr)
    assert not (output / "observations.csv").exists()
    result = work / "fcc default_results"
    before = (result / "run.json").read_bytes()
    assert launch(exe, work / "fcc default", result).returncode != 0
    assert (result / "run.json").read_bytes() == before


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path)
    args = parser.parse_args()
    if args.work_dir:
        args.work_dir.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="case_interface_", dir=args.work_dir) as tmp:
        check_cases(args.exe.resolve(), Path(tmp).resolve())
    print("Public case input, solver dispatch, output frames and independent bond counts passed.")


if __name__ == "__main__":
    main()
