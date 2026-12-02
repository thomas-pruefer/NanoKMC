"""Compare fresh 16-species Generic output against a full-bond-energy FCC trajectory."""
if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import random
import shutil
import struct
import subprocess
import tempfile
import zipfile
from collections import Counter

from fcc_trajectory_oracle import mt19937_64, simulate, site_rows

HERE = Path(__file__).resolve().parent
TARGETS = (0, 1, 6, 16)


def packed_sites(rows):
    words = [0] * 16
    for x,y,z,species in rows:
        index = 4*(x//2) + 2*(y//4) + z//4
        bit = 4*(y%4) + 16*(z%4)
        words[index] |= species << bit
    return struct.pack("<16Q", *words)


def smoke(exe, run):
    shutil.copytree(HERE.parent/"examples/ternary_pair_energies", run)
    (run/"output/bit").mkdir(exist_ok=True)
    (run/"evaluation").mkdir(exist_ok=True)
    cfg = run/"nanokmc.in"
    settings = cfg.read_text().replace("NSpecies=3;", "NSpecies=16;")
    settings = settings.replace("0.375 0.25 0.375", " ".join(["0.0625"]*16))
    for n in range(4,17):
        settings += f'\nSpeciesName({n})="S{n}";\nSpeciesColor({n})="[0,0,0]";\nRasmolSpeciesPlot({n})=1;\n'
    cfg.write_text(settings)
    coefficients = random.Random(163)
    upper = [[coefficients.randrange(-7,8)/8 for _ in range(16)] for _ in range(16)]
    matrix = [[upper[min(i,j)][max(i,j)] for j in range(16)] for i in range(16)]
    (run/"pair_energies.txt").write_text("\n".join(" ".join(map(str,row)) for row in matrix)+"\n")
    (run/"output/CalcData.csv").write_text("".join(f"{t};"+"0;"*20+"\n" for t in TARGETS))
    with (run/"console.log").open("w") as output:
        subprocess.run([str(exe),str(run)],cwd=run,stdout=output,stderr=subprocess.STDOUT,check=True)

    # A uniform fraction 1/16 gives each site the value of the upper four random bits.
    coordinates = [(x,y,z) for x in range(8) for y in range(8) for z in range((x+y)%2,8,2)]
    generator = mt19937_64(1)
    initial = [next(generator)>>60 for _ in coordinates]
    populations = Counter(initial)
    assert len(populations)==16
    output_csv = run/"evaluation/CSV"
    start_file = output_csv/"00000000.csv"
    assert site_rows(start_file)==[(*c,s) for c,s in zip(coordinates,initial)]
    with (run/"evaluation/Benchmark.csv").open() as f:
        bench = list(csv.DictReader(f,delimiter=";"))
    assert len(bench)==len(TARGETS)
    results = []
    pairs = set()
    with zipfile.ZipFile(run/"output/bit/data.zip") as archive:
        oracle = simulate(start_file,matrix,TARGETS,initialization_draws=len(initial))
        for record, expected in zip(bench,oracle):
            target = expected["target"]
            assert int(record["CalcDataStep"])==target
            if target:
                assert int(record["NJumpsRecord"])==expected["attempts"]
                assert int(record["NAcceptedRecord"])==expected["accepted"]
            assert int(record["UnequalBondCount"])==expected["active"]
            assert math.isclose(float(record["CommonMCSExact"]),expected["common_mcs"],rel_tol=1e-13)
            assert [int(record[f"AtomNumber{s}"]) for s in range(16)]==[populations[s] for s in range(16)]
            rows = [(*c,s) for c,s in zip(coordinates,expected["occupation"])]
            assert site_rows(output_csv/f"{target:08}.csv")==rows
            member = next(n for n in archive.namelist() if Path(n).stem==f"{target:08}")
            with zipfile.ZipFile(io.BytesIO(archive.read(member))) as inner:
                assert inner.read(f"{target:08}.dat")==packed_sites(rows)
            pairs.update(expected["pair_types"])
            results.append({k:v for k,v in expected.items() if k not in ("occupation","pair_types")})
    assert len(pairs)==120 and sum(r["uphill"] for r in results)>0 and sum(r["downhill"] for r in results)>0
    summary = dict(executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),sites=256,bonds=1536,
                   populations=[populations[s] for s in range(16)],distinct_species_pairs_proposed=len(pairs),
                   checkpoints=results,checks="Full-lattice energies, all occupations, independently packed 4-bit words, counts and clocks")
    (run/"validation.json").write_text(json.dumps(summary,indent=2)+"\n")
    print(json.dumps(summary))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe",type=Path,required=True)
    parser.add_argument("--work-dir",type=Path,help="Retain this test in a fresh subdirectory")
    args = parser.parse_args()
    exe = args.exe.resolve()
    if args.work_dir is None:
        with tempfile.TemporaryDirectory(prefix="nanokmc-pair-oracle-") as folder:
            smoke(exe,Path(folder)/"run")
    else:
        args.work_dir.mkdir(parents=True,exist_ok=True)
        folder = Path(tempfile.mkdtemp(prefix="nanokmc-pair-oracle-",dir=args.work_dir)).resolve()
        print(folder/"run",flush=True)
        smoke(exe,folder/"run")


if __name__=="__main__":
    main()
