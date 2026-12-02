"""Count and compare signed estimates at the public figure's coordinates."""
import csv
import hashlib
import json
from pathlib import Path
import numpy as np
from analysis import rows
from file_model import require


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f))


def assess(folder,literature):
    bins=read(folder/"profile_bins.csv")
    published=read(literature)
    comparison=[]
    for rho,order in ((.5,1),(.5,3),(.25,2),(.5,2),(.75,2)):
        g=f"N1024_r{int(100*rho)}"
        observed={int(r["r0"]):r for r in bins if r["group"]==g and r["origin"]=="all_origins"
                  and float(r["t"])==3000 and int(r["order"])==order}
        for s in published:
            if float(s["rho"])!=rho or int(s["order"])!=order: continue
            r=observed[int(s["r0"])]
            comparison.append(dict(group=g,order=order,r0=r["r0"],r1=r["r1"],v=r["v"],estimate=r["cumulant"],
                se=r["se"],analytic=r["theory"],published=s["published_solid"]))
    rows(folder/"figure2_comparison.csv",comparison)
    h=read(folder/"distributions.csv")
    transport=read(folder/"transport.csv")
    hist={}
    for s in h:
        key=(s["group"],s["origin"],s["t"])
        h0=hist.setdefault(key,np.zeros(3))
        x=int(s["x"]); mass=float(s["mass"])
        h0+=mass*np.array([1,x,x*x])
    for s in transport:
        h0=hist[s["group"],s["origin"],s["t"]]
        require(np.allclose(h0,[1,float(s["mean"]),float(s["msd"])],atol=1.e-10),"Histogram moments")
        require(abs(h0[2]-h0[1]**2-float(s["variance"]))<1.e-8,"Centered variance")
    report={}
    for rho,k in ((.5,1),(.5,3),(.25,2),(.5,2),(.75,2)):
        rr=[r for r in comparison if r["order"]==k and r["group"]==f"N1024_r{int(rho*100)}"]
        err=np.array([float(r["estimate"])-float(r["published"]) for r in rr])
        report[f"rho{rho}_C{k}"]=dict(matched_bins=len(rr),rmse_to_drawn_solid=float(np.sqrt((err**2).mean())))
    (folder/"comparison.json").write_text(json.dumps(report,indent=2)+"\n")


def block_hashes(path):
    return {p.relative_to(path).as_posix():hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(path.glob("*/*.npz"))}
