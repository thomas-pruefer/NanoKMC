"""Run one pair of larger BinaryNN trajectories serially with an installed public worker."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import subprocess
import sys
import time

from memory_probe import Monitor, host_memory
from prepare import CASES, FULL, PILOT



def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as stream:
        for buf in iter(lambda: stream.read(1024*1024),b""):
            h.update(buf)
    return h.hexdigest()


def write(path, data):
    path.write_text(json.dumps(data, indent=2)+"\n", encoding="utf-8")


def inspect(out, init, schedule):
    info=json.loads((out/"run.json").read_bytes())
    require(info["status"]=="completed" and info["evaluator"]=="fcc_cached_binary_counts","Worker incomplete or non-BinaryNN")
    require(info["clock"]=="mean_mcs" and info["seed"]==1 and info["site_count"]==init["sites"],"Wrong clock/seed/cell")
    with (out/"observations.csv").open(newline="",encoding="utf-8-sig") as stream:
        rows=list(csv.DictReader(stream))
    raw=out/"occupations.u8"
    require(raw.stat().st_size==len(schedule)*init["sites"], "Occupation byte length")
    require(tuple(int(r["target_mcs"]) for r in rows)==schedule, "Target sequence")
    frames=[]
    with raw.open("rb") as stream:
        for i,(target,row) in enumerate(zip(schedule,rows)):
            pixels=stream.read(init["sites"])
            require(int(row["frame_offset_bytes"])==i*init["sites"],"Frame offset")
            require(pixels.count(0)==int(row["count_0"])==init["A"] and pixels.count(1)==int(row["count_1"])==init["B"],"Population")
            require(int(row["eligible_edges"])==int(row["unlike_edges"]) and float(row["actual_mcs"])>=target,"Reached time or eligible count")
            frames.append(dict(target=target,reached=float(row["actual_mcs"]),sha256=hashlib.sha256(pixels).hexdigest(),
                               accepted=int(row["accepted_exchanges"]),proposals=int(row["selected_proposals"]),
                               unlike_edges=int(row["unlike_edges"])))
    require(frames[0]["sha256"]==init["initial_u8_sha256"],"Wrong common initial occupations")
    return info,frames


def acquire(worker,input_folder,out,case_key,profile,init):
    schedule = PILOT if profile=="pilot" else FULL
    case = input_folder/f"{case_key}_{profile}.toml"
    require(case.is_file(),"Missing case")
    require(not out.exists(),"Choose a new case output")
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1")
    env["PATH"]=str(Path(sys.executable).parent)+os.pathsep+env.get("PATH","")
    host_at_start=host_memory()
    started=time.perf_counter()
    monitor=Monitor()
    with subprocess.Popen([str(worker),"case",str(case),"--output",str(out)],env=env,stdout=subprocess.PIPE,stderr=subprocess.STDOUT) as proc:
        while proc.poll() is None:
            monitor.observe(proc.pid)
            try:
                proc.wait(timeout=0.25)
            except subprocess.TimeoutExpired:
                pass
        console=proc.stdout.read().decode(errors="replace")
        elapsed=time.perf_counter()-started
    require(proc.returncode==0, f"Native workflow failed: {console}")
    info,frames=inspect(out,init,schedule)
    original={}
    for filename in ("resolved.json","run.json"):
        path=out/filename
        metadata=json.loads(path.read_bytes())
        require(metadata["worker"]["sha256"]==digest(worker),"Worker-bound identity")
        original[filename]=digest(path)
    return dict(case=case.name, case_sha256=digest(case), ordinary_worker_sha256=digest(worker),
                timing_seconds={**{k:info[k] for k in ("advance_seconds","evolution_seconds","prepare_seconds","export_seconds","process_seconds","end_to_end_seconds")},
                                "outer_cli_seconds":elapsed},host_at_start=host_at_start,
                memory=monitor.result(), frames=frames, byte_count=sum(p.stat().st_size for p in out.rglob("*") if p.is_file()),
                native_receipt_sha256=original, occupation_u8_sha256=digest(out/"occupations.u8"))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--distribution",type=Path,required=True,help="NanoKMC installation prefix")
    parser.add_argument("--inputs",type=Path,required=True)
    parser.add_argument("--profile",choices=["pilot","full"],required=True,help="Length only; instrumented profiling is disabled")
    parser.add_argument("--output",type=Path,required=True,help="Fresh result collection directory")
    args=parser.parse_args()
    worker=(args.distribution/"bin"/("nanokmc.exe" if os.name=="nt" else "nanokmc")).resolve(strict=True)
    input_folder=args.inputs.resolve(strict=True)
    init=json.loads((input_folder/"initial.json").read_bytes())
    require(digest(input_folder/"sites.csv")==init["sites_csv_sha256"],"Worker or input integrity")
    info=json.loads(subprocess.check_output([str(worker),"--worker-info"]))
    require(info["profiling"] is False and info["public_case_protocol"]==1,"Expected ordinary case worker")
    dest=args.output.resolve()
    require(not dest.is_relative_to(input_folder) and not dest.is_relative_to(args.distribution.resolve()),"Choose a fresh independent output")
    dest.mkdir(parents=True,exist_ok=False)
    report=dict(complete=False, generation=init, environment=dict(os=platform.platform(),cpu=platform.processor(),
                logical_cpus=os.cpu_count(),python=platform.python_version(),free_disk_bytes=shutil.disk_usage(dest).free,
                affinity="Inherited; no affinity was imposed",native_policy=info["compiler_policy"]),
                worker_info=info,worker_sha256=digest(worker),host_memory=host_memory(),profile=args.profile,results={})
    write(dest/"acquisition.json", report)
    for key in CASES:
        print("Starting",key,flush=True)
        report["results"][key]=acquire(worker,input_folder,dest/key,key,args.profile,init)
        write(dest/"acquisition.json", report)
        print("Finished",key,report["results"][key]["timing_seconds"],flush=True)
    report["complete"]=True
    write(dest/"acquisition.json",report)


if __name__=="__main__":
    main()
