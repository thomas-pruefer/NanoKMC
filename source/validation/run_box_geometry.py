"""Check explicit geometry through public solver runs and packed checkpoints."""
if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import argparse
import csv
import io
import itertools
import json
import math
import re
import shutil
import subprocess
import zipfile
from collections import Counter
from pathlib import Path

EXAMPLE = Path(__file__).resolve().parents[1] / "examples/active_filtered_generic"
AXES = ((1,0,0), (0,1,0), (0,0,1))
FCC = ((1,0,1), (0,-1,1), (-1,0,1), (0,1,1), (1,1,0), (-1,1,0))


def run(exe, path, expected_error=None):
    result = subprocess.run([str(exe), str(path)], capture_output=True, text=True, encoding="utf-8", errors="replace")
    (path / "transcript.txt").write_text(result.stdout + result.stderr, encoding="utf-8")
    if expected_error:
        assert result.returncode and expected_error in result.stderr, (path, result.stderr)
    else:
        assert result.returncode == 0, (path, result.stderr)


def setup(path, topology, solver, cells, species=2, final=1):
    shutil.copytree(EXAMPLE, path)
    cfg = path / "nanokmc.in"
    original = re.sub(r"^(SystemID|knx|kny|knz|NSpecies)=.*\n", "", cfg.read_text(), flags=re.M)
    if species > 2:
        original += "SpeciesFractions=\"" + " ".join(str(1 / species) for _ in range(species)) + "\";\n"
    cfg.write_text(original + f"SystemID=KMCActiveFiltered{solver};\nNSpecies={species};\n"
                   + f"CoreTopology={topology};\nCoreBoxCells={' '.join(map(str,cells))};\n")
    if topology == "Custom":
        with cfg.open("a") as f:
            f.write("CoreVectorsFile=vectors.dat;\n")
        (path / "vectors.dat").write_text("1 0 0\n0 1 0\n1 0 1\n")
    schedule = [0,final] if final else [0]
    (path / "output/CalcData.csv").write_text("".join(f"{t};" + "0;"*(4+species) + "\n" for t in schedule))


def snapshot(path, step):
    name = f"{step:08d}"
    with zipfile.ZipFile(path / "output/bit/data.zip") as outer:
        with zipfile.ZipFile(io.BytesIO(outer.read(f"output/bit/{name}.zip"))) as inner:
            metadata = f"{name}.geometry"
            return inner.read(f"{name}.dat"), inner.read(metadata).decode().strip() if metadata in inner.namelist() else None


def verify(path, topology, cells, species):
    fcc = topology == "FCC"
    px, py, pz = tuple(2*v for v in cells) if fcc else (*cells[:2], 2*cells[2])
    offsets = (FCC if fcc else AXES if topology == "SC" else
               AXES+((1,1,1),) if topology == "BCC" else ((1,0,0), (0,1,0), (1,0,1)))
    coords = [(x,y,z) for x,y,z in itertools.product(range(px),range(py),range(pz)) if not (x+y+z)%2]
    bits = 1 if species <= 2 else 2 if species <= 4 else 4
    tile_x = 2 if bits == 4 else 4
    rows = list(csv.DictReader((path / "evaluation/Benchmark.csv").open(), delimiter=";"))
    for row in rows:
        data, signature = snapshot(path, int(row["StepCount"]))
        assert f"{topology} "+("conventional" if fcc else "primitive")+" "+" ".join(map(str,cells)) in signature
        assert len(data) == 8*math.ceil(px/tile_x)*math.ceil(py/4)*math.ceil(pz/4)
        labels = {}
        for x,y,z in coords:
            index = ((x//tile_x)*math.ceil(py/4)+y//4)*math.ceil(pz/4)+z//4
            x_shift = (x%4 if bits == 1 else x%4 - (x%2) if bits == 2 else 0)
            shift = x_shift + 4*(y%4) + 16*(z%4)
            word = int.from_bytes(data[8*index:8*(index+1)], "little")
            site = (x,y,z if fcc else z//2)
            labels[site] = (word >> shift) & ((1<<bits)-1)
        hist = Counter(labels.values())
        assert all(hist[a] == int(row[f"AtomNumber{a}"]) for a in range(species))
        shape = (px,py,pz) if fcc else cells
        unequal = sum(a != labels[tuple((x+d) % period for x,d,period in zip(pt,delta,shape))]
                      for pt,a in labels.items() for delta in offsets)
        assert int(row["UnequalBondCount"]) == int(row["BondNumberInternal"]) == unequal, (path,row)
    return {"checkpoints": len(rows), "sites": len(coords), "exchange_edges": len(coords)*len(offsets)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    args = parser.parse_args()
    out, exe = args.output.resolve(), args.exe.resolve()
    out.mkdir(parents=True, exist_ok=False)
    checks = {}
    for topology, shape in [("SC",(7,9,11)), ("BCC",(7,9,11)), ("FCC",(3,4,5)), ("Custom",(7,9,11))]:
        for solver in ("Generic", "BinaryNN"):
            name = f"{topology}_{solver}"
            path = out / name
            setup(path, topology, solver, shape)
            run(exe,path)
            checks[name] = verify(path,topology,shape,2)
            fresh = [snapshot(path,t) for t in (0,1)]
            # Reading an all-recorded schedule exercises restoration of both stored states.
            run(exe,path)
            assert [snapshot(path,t) for t in (0,1)] == fresh
            assert verify(path,topology,shape,2) == checks[name]
    for species in (3,5):
        name = f"SC_species{species}"
        path = out / name
        setup(path,"SC","Generic",(7,9,11),species=species)
        run(exe,path)
        checks[name] = verify(path,"SC",(7,9,11),species)

    cases = [("nonpositive",(0,9,11),"positive repeats"),("overflow",(99999,99999,9),"index range"),
             ("duplicate",(2,9,11),"duplicates a periodic neighbour"),("syntax",(2,3),"three integer")]
    for name,shape,reason in cases:
        path=out/name
        setup(path,"SC","Generic",shape)
        run(exe,path,reason)
        checks[name]="rejected"

    mismatch = out/"mismatched_restart"
    shutil.copytree(out/"SC_Generic",mismatch)
    cfg = mismatch/"nanokmc.in"
    cfg.write_text(cfg.read_text().replace("7 9 11","8 9 11"))
    run(exe,mismatch,"checkpoint topology, repeats, species or site order differ")
    checks["mismatched_restart"]="rejected"

    # A pre-existing, headerless occupation may be imported when legacy
    # exponents in the input certify the same extents. The next snapshot
    # carries explicit geometry metadata.
    old = out/"legacy_FCC"
    setup(old,"FCC","BinaryNN",(4,4,4),final=0)
    cfg = old/"nanokmc.in"
    cfg.write_text(re.sub(r"^CoreBoxCells=.*\n", "", cfg.read_text(), flags=re.M) + "knx=3;\nkny=3;\nknz=3;\n")
    run(exe,old)
    old_bits, metadata = snapshot(old,0)
    assert metadata is None
    imported = out/"import_FCC"
    shutil.copytree(old,imported)
    with (imported/"nanokmc.in").open("a") as f:
        f.write("CoreBoxCells=4 4 4;\n")
    with (imported/"output/CalcData.csv").open("a") as f:
        f.write("1;0;0;0;0;0;0;\n")
    run(exe,imported)
    assert snapshot(imported,0)[0] == old_bits
    assert snapshot(imported,1)[1] is not None
    checks["legacy_FCC_import"] = "same packed initial state"

    large = out/"FCC62"
    setup(large,"FCC","BinaryNN",(62,62,62),final=0)
    run(exe,large)
    rows = list(csv.DictReader((large/"evaluation/Benchmark.csv").open(), delimiter=";"))
    row, = rows
    sites = int(row["AtomNumber0"])+int(row["AtomNumber1"])
    edges = round(int(row["UnequalBondCount"])/float(row["InterfaceDensityFCC"]))
    assert (sites,edges) == (953312,5719872)
    checks["FCC62"] = {"sites": sites, "exchange_edges": edges, "construction_only": True}
    (out/"results.json").write_text(json.dumps(checks,indent=2)+"\n")
    print(json.dumps(checks,indent=2))


if __name__ == "__main__":
    main()

