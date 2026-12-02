"""Reproduce the E04 bounded material-model study using an installed worker."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import time

from acquire import acquire, sha
from model import HERE, make_plan
from measure import GROUPS, measure, run_data
from checks import checks, event_check
from verify_law import geometry_checks, check


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def compare_records(fresh,reference):
    left,right=rows(fresh),rows(reference)
    check(len(left)==len(right),f"Different row counts in {fresh.name}")
    for a,b in zip(left,right):
        check(a.keys()==b.keys(),"Different columns")
        for key in a:
            if a[key]!=b[key]:
                try:
                    close=math.isclose(float(a[key]),float(b[key]),rel_tol=1e-12,abs_tol=1e-17)
                except ValueError:
                    close=False
                check(close,f"{fresh.name} differs at {key}")


def scientific_identity(root,groups,reference):
    expected={(r["group"],r["case"]):r for r in rows(reference/"runs.csv")}
    for group in groups:
        for s in make_plan(group):
            case,receipt,frames,obs=run_data(root,group,s)
            r=expected[group,s["id"]]
            last=obs[-1]
            check(receipt["outputs"]["occupations.u8"]==r["frames_sha256"]
                  and receipt["outputs"].get("accepted_events.csv","")==r["events_sha256"]
                  and sha(case/"input"/"table.dat")==r["table_sha256"]
                  and sha(case/"input"/"sites.csv")==r["sites_sha256"],"Scientific hash mismatch")
            check([int(last[k]) for k in ("actual_attempts","selected_proposals","accepted_exchanges")]
                  ==[int(r[k]) for k in ("attempts","selected","accepted")],"Terminal counters differ")


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode",choices=("figures","quick","study","replay"))
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--worker",type=Path)
    parser.add_argument("--data",type=Path)
    parser.add_argument("--probe",type=Path,help="Optional independently built production-header probe")
    parser.add_argument("--check-reference", action="store_true", help="Compare the seeded trajectory with the archived reference")
    a=parser.parse_args()
    if a.mode in ("quick","study") and not a.worker:
        parser.error("this mode requires --worker")
    if a.mode=="replay" and not a.data:
        parser.error("replay requires --data pointing to the acquisition groups")
    out=a.out.resolve()
    out.mkdir(parents=True,exist_ok=False)
    os.environ.setdefault("MPLCONFIGDIR",str(out/"plot-cache"))
    from figures import figures
    ref=HERE/"reference"
    started=time.perf_counter()
    if a.mode=="figures":
        figures(ref,out/"figures")
    else:
        groups=("controls","pilot") if a.mode=="quick" else GROUPS
        root=a.data.resolve(strict=True) if a.mode=="replay" else out/"data"
        if a.mode!="replay":
            for group in groups:
                acquire(a.worker,root/group,group)
        if a.check_reference or a.mode=="replay":
            scientific_identity(root,groups,ref)
        if a.mode=="quick":
            geometry_checks()
            for s in make_plan("controls"):
                event_check(root,"controls",s)
            # Present measurements from the newly acquired early-kinetics cases.
            measure(root,out/"analysis",groups)
        else:
            measure(root,out/"analysis")
            report=checks(root,out/"analysis",a.probe)
            if a.check_reference or a.mode=="replay":
                for name in ("series","cluster_counts","scaled_radius","passage","thresholds","initial_hazards"):
                    compare_records(out/"analysis"/(name+".csv"),ref/(name+".csv"))
                historical=json.loads((ref/"checks.json").read_bytes())
                for key in ("common_starts","matched_prefix_frames","reachable_per_table","table_entries","event_tests"):
                    check(report[key]==historical[key],f"Independent check differs: {key}")
                import numpy as np
                with np.load(ref/"morphology.npz") as x,np.load(out/"analysis"/"morphology.npz") as y:
                    check(set(x)==set(y) and all(np.array_equal(x[k],y[k]) for k in x),"Rendering positions differ")
            figures(out/"analysis",out/"figures")
    record=dict(mode=a.mode,elapsed_seconds=time.perf_counter()-started,status="passed")
    (out/"verification.json").write_text(json.dumps(record,indent=2)+"\n")
    print(record)


if __name__=="__main__":
    main()
