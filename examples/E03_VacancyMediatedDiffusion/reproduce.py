"""Reproduce the E03 example, including checks against the accepted worker output."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import csv

from acquire import run_plan,sha
from verify import verify_pilots

HERE=Path(__file__).resolve().parent
GROUPS=(("pilots","pilot",""),("production","production","main"),("long_checks","long_checks","long"))


def load(f):
    return json.loads(f.read_bytes())


def verify_archive(data,name):
    expected=load(HERE/"reference"/(name+"_hashes.json"))
    got=load(data/"acquisition.json")
    if len(expected)!=len(got) or set(expected)!={r["spec"]["id"] for r in got}:
        raise ValueError(f"{name}: wrong ensemble membership")
    for row in got:
        key=row["spec"]["id"]
        ex=expected[key]
        for k in ("spec","accepted","attempts","selected"):
            if row[k]!=ex[k]:
                raise ValueError(f"{key}: {k} differs")
        for group,folder in (("inputs","inputs"),("outputs","runs")):
            for file,digest in ex[group].items():
                if sha(data/folder/key/file)!=digest:
                    raise ValueError(f"{key}: {file} differs")


def verify_analysis(out,ref):
    for f in ref.iterdir():
        fresh=out/f.name
        if f.name=="checks.csv":
            def stable(path):
                with path.open(newline="") as src:
                    return [{k:v for k,v in row.items() if not k.endswith("_seconds")} for row in csv.DictReader(src)]
            same=stable(f)==stable(fresh)
        else:
            same=sha(f)==sha(fresh)
        if not same:
            raise ValueError(f"Scientific reference differs: {ref.name}/{f.name}")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--mode",choices=("quick","figures","full","replay"),required=True)
    p.add_argument("--output",type=Path,required=True,help="Fresh working directory")
    p.add_argument("--worker",type=Path,help="Installed ordinary NanoKMC executable for quick/full")
    p.add_argument("--data",type=Path,help="Extracted E03_ResearchData directory for replay")
    p.add_argument("--check-reference", action="store_true", help="Compare the seeded trajectory with the archived reference")
    args=p.parse_args()
    if args.mode in ("quick","full") and not args.worker:
        p.error("A simulation requires --worker.")
    if args.mode=="replay" and not args.data:
        p.error("Replay requires the extracted research archive via --data.")
    out=args.output.resolve()
    out.mkdir(parents=True,exist_ok=False)
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1",MPLBACKEND="Agg",MPLCONFIGDIR=str(out/".mpl-cache"))
    timing={}
    def call(key,script,*arguments):
        begin=time.perf_counter()
        subprocess.run([sys.executable,"-B",str(HERE/script),*map(str,arguments)],env=env,check=True)
        timing[key]=time.perf_counter()-begin
    where={k:HERE/"reference"/k for k in ("main","long")}
    checked={}
    if args.mode!="figures":
        for folder,plan,group in GROUPS:
            data=(args.data.resolve() if args.mode=="replay" else out)/folder
            if args.mode!="replay":
                begin=time.perf_counter()
                run_plan(args.worker,load(HERE/(plan+".json")),data)
                timing["acquire_"+folder]=time.perf_counter()-begin
            if args.check_reference or args.mode=="replay":
                verify_archive(data,folder)
            checked[folder]=len(load(data/"acquisition.json"))
            if not group:
                details=verify_pilots(data)
                (out/"pilot_checks.json").write_text(json.dumps(details,indent=2)+"\n",encoding="utf-8")
                if args.mode=="quick":
                    break
            else:
                where[group]=out/("measurement_"+group)
                call("analysis_"+group,"analyze.py","--data",data,"--output",where[group],
                     *(["--long"] if group=="long" else []))
                if args.check_reference or args.mode=="replay":
                    verify_analysis(where[group],HERE/"reference"/group)
    if args.mode!="quick":
        call("window_review","window_review.py","--main",where["main"],"--long",where["long"],
             "--output",out/"WINDOW_CONVERGENCE.md")
        if (args.check_reference or args.mode in ("figures","replay")) and sha(out/"WINDOW_CONVERGENCE.md") != sha(HERE/"WINDOW_CONVERGENCE.md"):
            raise ValueError("Window review differs from the distributed reference")
        call("figures","figures.py","--data",where["main"],"--long-data",where["long"],"--output",out/"figures")
    receipt=dict(mode=args.mode,cases_verified=checked,elapsed_seconds=timing)
    (out/"reproduction.json").write_text(json.dumps(receipt,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(receipt,indent=2))


if __name__=="__main__":
    main()
