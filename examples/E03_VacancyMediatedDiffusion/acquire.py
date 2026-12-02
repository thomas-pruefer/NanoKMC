"""Prepare and run E03 FCC vacancy-exchange cases with an installed ordinary worker."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import random
import subprocess
import time

HERE = Path(__file__).resolve().parent


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for data in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(data)
    return h.hexdigest()


def prepare(case, spec):
    case.mkdir(parents=True)
    c, nb, nv = (spec[k] for k in ("cells", "B", "V"))
    n = 4*c**3
    labels = ["A"]*(n-nb-nv) + ["B"]*nb + ["V"]*nv
    if len(labels) != n or nv <= 0 or nb < 0:
        raise ValueError("Invalid fixed populations")
    random.Random(spec["initial_seed"]).shuffle(labels)
    with (case/"sites.csv").open("w", newline="", encoding="ascii") as out:
        out.write("site_id,label\n")
        out.writelines(f"{i},{x}\n" for i,x in enumerate(labels))
    # Pure boxes may use unity for the sole mobile species; this sets the common rate unit.
    pa = 1.0 / spec["ratio"] if nb else 1.0
    (case/"stencil.dat").write_bytes(b"")
    (case/"probabilities.dat").write_bytes(f"0 0 {pa:.17g}\n0 0 1\n{pa:.17g} 1 0\n".encode("ascii"))
    t = spec["mcs"]
    times = sorted({0,1,t//4,t//2,t})
    text = (HERE/"case.toml.in").read_text(encoding="utf-8")
    replacements = {"C": c, "SEED": spec["seed"], "MCS": t, "TIMES": json.dumps(times),
                    "RESTART": f",restart_at=[{t}]" if spec.get("checkpoint") else ""}
    for label, value in replacements.items():
        text = text.replace("@"+label+"@", str(value))
    (case/"case.toml").write_bytes(text.encode("utf-8"))
    return {p.name: sha(p) for p in sorted(case.iterdir())}


def run_plan(worker, plan, output):
    worker = worker.resolve(strict=True)
    identity = sha(worker)
    output = output.resolve()
    output.mkdir(parents=True, exist_ok=False)
    rows = []
    for sp in plan:
        case = output/"inputs"/sp["id"]
        inp = prepare(case, sp)
        run = output/"runs"/sp["id"]
        run.parent.mkdir(exist_ok=True)
        start = time.perf_counter()
        proc = subprocess.run([str(worker),"case",str(case/"case.toml"),"--output",str(run)],
                              capture_output=True, env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1"))
        wall = time.perf_counter()-start
        log = output/"logs"
        log.mkdir(exist_ok=True)
        (log/(sp["id"]+".txt")).write_bytes(proc.stdout+proc.stderr)
        if proc.returncode:
            raise RuntimeError(f"{sp['id']}: {proc.stderr[-1200:]!r} {proc.stdout[-600:]!r}")
        meta = json.loads((run/"run.json").read_bytes())
        if meta["executable_sha256"] != identity:
            raise ValueError("Selected worker differs from receipt")
        with (run/"observations.csv").open(encoding="utf-8-sig",newline="") as stream:
            obs = list(csv.DictReader(stream))
        hashes = {name:sha(run/name) for name in ("accepted_events.csv","occupations.u8")}
        rows.append(dict(spec=sp, inputs=inp, outputs=hashes, worker_sha256=identity,
                         native_seconds=meta["evolution_seconds"],public_seconds=wall,
                         accepted=int(obs[-1]["accepted_exchanges"]),selected=int(obs[-1]["selected_proposals"]),
                         attempts=int(obs[-1]["actual_attempts"]),event_bytes=(run/"accepted_events.csv").stat().st_size))
        (output/"acquisition.json").write_text(json.dumps(rows,indent=2)+"\n",encoding="utf-8")
        print(f"{sp['id']}  {rows[-1]['accepted']} hops, {wall:.3f}s",flush=True)
    return rows


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker",type=Path,required=True)
    parser.add_argument("--plan",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True)
    a=parser.parse_args()
    run_plan(a.worker,json.loads(a.plan.read_bytes()),a.output)
