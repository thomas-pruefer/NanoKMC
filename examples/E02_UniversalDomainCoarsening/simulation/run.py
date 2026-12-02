"""Generate and run the fixed-composition periodic simple-cubic Kawasaki study."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import time

import numpy as np

HERE = Path(__file__).resolve().parent
TARGETS = (0,1,3,10,20,30,50,100,200,300,500,1000,2000,3000,5000,10000,
           15000,20000,30000,50000,75000,100000)

def digest(path):
    with path.open("rb") as stream:
        h = hashlib.sha256()
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()

def prepare(folder, length, replica, until):
    folder.mkdir(parents=True, exist_ok=False)
    n = length**3
    if n%2 or length<4 or until<1:
        raise ValueError("An even box length of at least four and a positive horizon are required")
    # Unique deterministic starting and evolution seeds for each L and replicate.
    offset = 1000*length + replica
    initial_seed, kinetic_seed = 1100000 + offset, 2200000 + offset
    rng = random.Random(initial_seed)
    labels = bytearray(b"\x01" * n)
    for i in rng.sample(range(n), n//2):
        labels[i] = 0
    with (folder/"sites.csv").open("w", encoding="ascii", newline="\n") as f:
        f.write("site_id,label\n")
        for i,k in enumerate(labels):
            f.write(f"{i},{'AB'[k]}\n")
    times = sorted({t for t in TARGETS if t<=until} | {until})
    template = (HERE / "case.toml.in").read_text(encoding="utf-8")
    fields = {"L":length,"UNTIL":until,"SEED":kinetic_seed,"TIMES":json.dumps(times)}
    for k,v in fields.items():
        template = template.replace("@"+k+"@", str(v))
    (folder/"case.toml").write_text(template,encoding="utf-8",newline="\n")
    return initial_seed, kinetic_seed, hashlib.sha256(labels).hexdigest(), times

def validate(data, length, times, initial_hash):
    n = length**3
    with (data/"observations.csv").open(encoding="utf-8-sig",newline="") as f:
        rows=list(csv.DictReader(f))
    if [int(r["target_mcs"]) for r in rows]!=times or (data/"occupations.u8").stat().st_size!=n*len(times):
        raise ValueError("Observation schedule or frame length differs")
    science=[]
    with (data/"occupations.u8").open("rb") as f:
        for i,(r,t) in enumerate(zip(rows,times)):
            payload=f.read(n)
            cube=np.frombuffer(payload,dtype=np.uint8).reshape((length,)*3)
            bonds=sum(np.count_nonzero(cube!=np.roll(cube,1,axis=j)) for j in range(3))
            if (not np.all(cube<=1) or np.count_nonzero(cube)!=n//2 or
                int(r["actual_attempts"])!=t*n or float(r["actual_mcs"])!=t or
                int(r["frame_offset_bytes"])!=i*n or int(r["eligible_edges"])!=bonds or
                int(r["unlike_edges"])!=bonds or int(r["count_0"])!=n//2 or int(r["count_1"])!=n//2):
                raise ValueError(f"Periodic geometry, clock or inventory mismatch at {t}")
            science.append({"mcs":t,"frame_sha256":hashlib.sha256(payload).hexdigest(),
                            "attempts":int(r["actual_attempts"]),"accepted":int(r["accepted_exchanges"]),
                            "eligible_proposals":int(r["selected_proposals"]),"unlike_bonds":int(bonds)})
    if science[0]["frame_sha256"]!=initial_hash:
        raise ValueError("Generated initial state differs in native reader")
    return science

def run(worker, dest, length, replica, until):
    name=f"L{length:03d}_r{replica:02d}"
    inputs=dest/"inputs"/name
    data=dest/"runs"/name
    if data.exists() or inputs.exists():
        raise FileExistsError(name)
    start=time.perf_counter()
    init,kinetic,sha,times=prepare(inputs,length,replica,until)
    before=time.perf_counter()
    result=subprocess.run([str(worker),"case",str(inputs/"case.toml"),"--output",str(data)],
        capture_output=True,text=True,errors="replace",env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1"))
    wall=time.perf_counter()-before
    (dest/"logs").mkdir(exist_ok=True)
    (dest/"logs"/(name+".log")).write_text(result.stdout+"\n"+result.stderr,encoding="utf-8")
    if result.returncode:
        raise RuntimeError(f"{name} failed: {result.stderr[-1200:]}")
    science=validate(data,length,times,sha)
    meta=json.loads((data/"run.json").read_bytes())
    expected = {"clock": "exact_mcs", "status": "completed", "method": "newman_barkema",
                "variation": "binary_nn", "evaluator": "regular_cached_binary_counts",
                "seed": kinetic, "executable_sha256": digest(worker)}
    if any(meta.get(key) != value for key, value in expected.items()):
        raise ValueError("Worker mode, seed, evaluator or identity differs")
    receipt=dict(run=name,L=length,replica=replica,initial_seed=init,kinetic_seed=kinetic,
        worker_sha256=digest(worker),site_count=length**3,case_sha256=digest(inputs/"case.toml"),
        sites_file_sha256=digest(inputs/"sites.csv"),occupations_sha256=digest(data/"occupations.u8"),
        profile="off",solver=meta["system_id"],evaluator=meta["evaluator"],frames=science,
        native_timing={k:meta[k] for k in ("evolution_seconds","advance_seconds","process_seconds","prepare_seconds","export_seconds","end_to_end_seconds")},public_command_seconds=wall,
        generation_command_validation_seconds=time.perf_counter()-start)
    (dest/"receipts").mkdir(exist_ok=True)
    (dest/"receipts"/(name+".json")).write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print(f"{name}: {until} MCS, {wall:.3f}s public, {science[-1]['accepted']} accepts",flush=True)
    return receipt

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    parser.add_argument("--plan",type=Path,default=HERE/"production.json")
    args=parser.parse_args()
    worker=args.worker.resolve(strict=True)
    dest=args.output.resolve()
    dest.mkdir(parents=True,exist_ok=True)
    plan=json.loads(args.plan.read_text(encoding="utf-8"))
    receipts=[]
    for group in plan["groups"]:
        for replica in group["replicas"]:
            receipts.append(run(worker,dest,group["L"],replica,group["until"]))
    print(f"Finished {len(receipts)} trajectories",flush=True)

if __name__=="__main__":
    main()
