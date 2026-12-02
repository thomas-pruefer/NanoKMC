"""Quantify agreement against fixed analytical targets using independent paths."""
import csv
import json
import math
from pathlib import Path
import numpy as np
from model import require


def checks(folder):
    folder=Path(folder)
    with (folder/"relaxation.csv").open() as f:
        rows=list(csv.DictReader(f))
    out={}
    for group,key in [("ring64","m"),("ring256","m"),("independent","m"),("fourier","mode")]:
        g=[r for r in rows if r["group"]==group and float(r["time"])>0]
        errors=np.array([float(r[key])-float(r[key+"_exact"]) for r in g])
        ses=np.array([float(r[key+"_se"]) for r in g])
        z=np.abs(errors/ses)
        require(float(z.max())<5,"Large kinetic residual: "+group)
        out[group]=dict(max_abs_error=float(abs(errors).max()),max_abs_z=float(z.max()),
                        worst_z_time=float(g[int(z.argmax())]["time"]))
    equilibrium=[r for r in rows if r["group"]=="equilibrium"]
    u=math.tanh(.5)
    exact=(u+u**7)/(1+u**8)
    out["equilibrium"]=dict(exact=exact,states=[dict(time=float(r["time"]),mean=float(r["c1"]),
                                 se=float(r["c1_se"])) for r in equilibrium])
    require(all(abs(float(r["c1"])-exact)<5*float(r["c1_se"]) for r in equilibrium),"Equilibrium")
    tests=json.loads((folder/"binomial.json").read_text())
    require(all(b["mc_p"]>.001 for b in tests),"Independent-spin distribution")
    out["binomial_mc_p"]=[b["mc_p"] for b in tests]
    with (folder/"work.csv").open() as f:
        work=list(csv.DictReader(f))
    grand=lambda key:sum(int(r[key]) for r in work)
    count=grand("attempts")
    mean=sum(3*int(r["n"])*int(r["paths"])*(4 if r["group"] in ("equilibrium","independent") else 16)
             for r in work)
    out["clock"]=dict(expected=mean,observed=count,poisson_z=(count-mean)/math.sqrt(mean),
        selected=grand("selected"),accepted=grand("flips"))
    require(abs(out["clock"]["poisson_z"])<5,"Poisson envelope")
    return out
