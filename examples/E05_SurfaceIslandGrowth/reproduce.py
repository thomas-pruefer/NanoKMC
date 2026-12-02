"""Recreate the E05 figures, repeat its bounded study, or check an archived acquisition."""
import argparse
import csv
import json
import os
from pathlib import Path
import time
import numpy as np
from analysis import analyze,csv_rows,recount
from controller import grow
from ensemble import plan,run
from native_witness import witness
from surface import HERE,require,write_json
from timing import measure_ipc
from trace import acquire_trace
from validate import validate


def compare(reference,actual):
    expected={(int(r["key"]),r["group"]):r for r in reference}
    for r in actual:
        s=expected[(int(r["key"]),r["group"])]
        for field in ("status","frame_sha256","table_sha256","timeline_sha256"):
            require(r[field]==s[field],f"{field} at {r['key']}")
        for field in ("hits","blocked","accepted","selected","native_attempts","monomers","islands",
                      "pre_monomers","pre_islands","last_neighbours"):
            require(int(r[field])==int(s[field]),f"{field} at {r['key']}")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("figures","quick","validate","study","replay"))
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--worker",type=Path)
    parser.add_argument("--data",type=Path)
    parser.add_argument("--jobs",type=int,default=1)
    parser.add_argument("--check-reference", action="store_true", help="Compare the seeded trajectory with the archived reference")
    args=parser.parse_args()
    require(args.mode in ("figures","replay") or args.worker is not None,"Supply --worker")
    require(args.mode!="replay" or args.data is not None,"Supply --data")
    out=args.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    os.environ.setdefault("MPLCONFIGDIR",str(out/"plot-cache"))
    from figures import figures
    ref=HERE/"reference"
    started=time.perf_counter()
    if args.mode=="figures":
        figures(ref,out/"figures")
    elif args.mode=="validate":
        validate(args.worker.resolve(),out/"controls")
        witness(args.worker.resolve(),out/"orientation")
        measure_ipc(args.worker.resolve(),out/"ipc")
    elif args.mode=="quick":
        L,r,key=plan("pilots")[0]
        grow(args.worker.resolve(),out/"pilot",L,r,key,save_path=True)
        measured=dict(group="pilots",**recount(out/"pilot"))
        if args.check_reference:
            compare(csv_rows(ref/"paths.csv"),[measured])
    else:
        if args.mode=="study":
            root=out/"data"
            for group in ("pilots","primary","finite","published_size","morphology"):
                run(args.worker,root/group,group,args.jobs)
            acquire_trace(args.worker.resolve(),root/"physical_trace")
        else:
            root=args.data.resolve(strict=True)
        analyze(root,out/"analysis")
        measured=csv_rows(out/"analysis"/"paths.csv")
        expected=csv_rows(ref/"paths.csv")
        require(len(measured)==len(expected),"Missing acquisition")
        if args.check_reference or args.mode=="replay":
            compare(expected,measured)
            for name in ("densities","slopes","precision"):
                old=csv_rows(ref/(name+".csv"))
                new=csv_rows(out/"analysis"/(name+".csv"))
                require(len(old)==len(new),"Different row count: "+name)
                for x,y in zip(old,new):
                    for key in x:
                        if x[key]!=y[key]:
                            require(np.isclose(float(x[key]),float(y[key]),rtol=1.e-10,atol=1.e-15),
                                    f"{name} {key} mismatch")
            with np.load(ref/"surfaces.npz") as x,np.load(out/"analysis"/"surfaces.npz") as y:
                require(set(x)==set(y) and all(np.array_equal(x[k],y[k]) for k in x),"Snapshot mismatch")
            require(json.loads((ref/"event_study.json").read_bytes())==
                    json.loads((out/"analysis"/"event_study.json").read_bytes()),"Event replay differs")
        import shutil
        shutil.copyfile(ref/"figure2a.csv",out/"analysis"/"figure2a.csv")
        figures(out/"analysis",out/"figures")
    write_json(out/"verification.json",dict(mode=args.mode,seconds=time.perf_counter()-started,status="passed"))


if __name__=="__main__":
    main()
