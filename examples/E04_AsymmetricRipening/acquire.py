"""Generate E04 cases and run a fixed, serial, bounded acquisition group."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import subprocess
import time

from model import make_plan, prepare


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda:stream.read(1<<20), b""):
            h.update(chunk)
    return h.hexdigest()


def acquire(worker, output, group):
    worker = worker.resolve(strict=True)
    identity = sha(worker)
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    for spec in make_plan(group):
        case = output/spec["id"]
        prepare(case/"input",spec)
        run = case/"run"
        started = time.perf_counter()
        env = dict(os.environ,PYTHONDONTWRITEBYTECODE="1")
        with (case/"console.txt").open("wb") as log:
            result = subprocess.run([worker,"case",case/"input"/"case.toml","--output",run],
                                    env=env, stdout=log, stderr=subprocess.STDOUT,
                                    timeout=720 if group=="oxide_clock" else 180)
        wall = time.perf_counter()-started
        if result.returncode:
            raise RuntimeError(f"Worker failed. See {case/'console.txt'}")
        meta=json.loads((run/"run.json").read_bytes())
        with (run/"observations.csv").open(newline="") as stream:
            obs=list(csv.DictReader(stream))
        if (meta["evaluator"]!="fcc_union_counts" or meta["clock"]!="exact_mcs" or
                [int(r["target_mcs"]) for r in obs] != spec["times"]):
            raise ValueError((meta["evaluator"],meta["clock"],obs))
        n=4*spec["cells"]**3
        for row,t in zip(obs,spec["times"]):
            if (float(row["actual_mcs"])!=t or int(row["actual_attempts"])!=t*n or
                    int(row["count_1"])!=(spec["count"] if spec["minority"]=="Si" else n-spec["count"])
                    or int(row["count_0"])+int(row["count_1"])!=n):
                raise ValueError("Observation failed clock or mass conservation check")
        if meta["executable_sha256"] != identity:
            raise ValueError("Selected executable differs from receipt")
        receipt=dict(spec=spec,worker=identity,backend=meta["evaluator"],clock=meta["clock"],
                     wall_s=wall,native_s=meta["evolution_seconds"],observations=obs,
                     inputs={p.name:sha(p) for p in (case/"input").iterdir()},
                     outputs={p.name:sha(p) for p in run.iterdir() if p.name in
                              ("accepted_events.csv","occupations.u8")})
        (case/"receipt.json").write_text(json.dumps(receipt,indent=2)+"\n")
        print(group, spec["id"], obs[-1]["selected_proposals"],obs[-1]["accepted_exchanges"],f"{wall:.2f} s", flush=True)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("group",choices=["controls","pilot","geometry","extended","events","box","oxide_clock"])
    parser.add_argument("--worker",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args=parser.parse_args()
    acquire(args.worker,args.out,args.group)
