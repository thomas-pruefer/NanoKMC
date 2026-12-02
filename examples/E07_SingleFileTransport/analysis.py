"""Pool integer block totals before centering. Errors delete whole independent path blocks."""
import csv
import gzip
import json
import math
from pathlib import Path
import numpy as np
from blocks import OFFSETS
from file_model import PROFILE_TIMES,TIMES,require


def theory(order,r,t,rho):
    v=np.asarray(r)/np.sqrt(2*t)
    a=np.abs(v)
    erfc=np.vectorize(math.erfc,otypes=[float])
    if order==1:
        return (1-rho)/2*np.sign(v)*erfc(a)
    if order==2:
        return (1-rho)*(1-2*rho)/(2*rho)*erfc(a)-2*(1-rho)**2/(np.pi*rho)*np.exp(-a*a)
    require(rho==.5,"Third-order comparator specified at half filling")
    return np.sign(v)*((.25+1.5/np.pi)*erfc(a)+3*a*np.exp(-a*a)/np.pi**1.5-.375*erfc(a/np.sqrt(2))**2)


def statistics(mom,mix):
    # Leading dimensions can index full or delete-one-block estimates and origin type.
    p=mom/mom[...,:1]
    x=p[...,1]
    var=p[...,2]-x*x
    slopes=np.full_like(var,np.nan)
    with np.errstate(divide="ignore",invalid="ignore"):
        slopes[...,2:]=np.diff(np.log(var[...,1:]),axis=-1)/np.diff(np.log(TIMES[1:]))
        long_slope=np.log(var[...,-1]/var[...,-4])/np.log(TIMES[-1]/TIMES[-4])
    idx=[np.flatnonzero(TIMES==t).item() for t in PROFILE_TIMES]
    norm=mix/mom[...,idx,0][...,None,None]
    x1,x2,x3=[p[...,idx,k,None] for k in (1,2,3)]
    eta,ex,ex2,ex3=[norm[...,k,:] for k in range(4)]
    c1=ex-eta*x1
    c2=ex2-eta*x2-2*x1*c1
    c3=ex3-eta*x3-3*x1*(ex2-eta*x2)+3*x1*x1*c1-3*c1*(x2-x1*x1)
    return dict(mean=x,msd=p[...,2],variance=var,slope=slopes,late_slope=long_slope,
                profiles=np.stack([c1,c2,c3],axis=-2))


def block_result(folder,limit=None):
    files=sorted(folder.glob("*.npz"))
    if limit is not None:
        files=files[:limit]
    moments=[]; mixed=[]; hist={}
    for p in files:
        with np.load(p) as data:
            moments.append(data["moments"])
            mixed.append(data["mixed"])
            for a,j,x,count in data["hist"]:
                key=(int(a),int(j),int(x))
                hist[key]=hist.get(key,0)+int(count)
    m=np.array(moments); c=np.array(mixed)
    require(len(m)>=2 and np.all(m[:,0,0,0]==m[0,0,0,0]),"Equal size independent blocks required")
    total=m.sum(axis=0); joint=c.sum(axis=0)
    full=statistics(total,joint)
    leave=statistics(total-m,joint-c)
    return full,leave,hist,len(files)


def jk(leave):
    return np.sqrt((len(leave)-1)*np.mean((leave-leave.mean(axis=0))**2,axis=0))


def rows(path,items):
    with path.open("w",newline="",encoding="utf-8") as f:
        writer=csv.DictWriter(f,fieldnames=items[0].keys(),lineterminator="\n")
        writer.writeheader()
        writer.writerows(items)


def analyse(data,out):
    out.mkdir(parents=True,exist_ok=False)
    transport=[]; profiles=[]; binned=[]; histogram=[]; work=[]; hashes=[]; convergence=[]
    for group in json.loads((data/"design.json").read_text()):
        name,n,rho,paths=(group[k] for k in ("name","n","rho","paths"))
        folder=data/name
        f,l,h,blocks=block_result(folder)
        for used in sorted({b for b in (blocks//4,blocks//2,blocks) if b>=2}):
            part,part_loo=(f,l) if used==blocks else block_result(folder,used)[:2]
            for a,label in enumerate(("tag","all_origins")):
                v=part["profiles"][a,-1,:,192:204].mean(axis=-1)
                se=jk(part_loo["profiles"][:,a,-1,:,192:204].mean(axis=-1))
                convergence.append(dict(group=name,origin=label,paths=used*group["block_size"],
                    variance=part["variance"][a,-1],variance_se=jk(part_loo["variance"][:,a,-1]),
                    C1=v[0],C1_se=se[0],C2=v[1],C2_se=se[1],C3=v[2],C3_se=se[2]))
        # Exclude r=0 and keep the two signs independent even for wide spatial bins.
        for a,label in enumerate(("tag","all_origins")):
            norm=paths*(1 if a==0 else int(n*rho))
            for j,t in enumerate(TIMES):
                row=dict(group=name,origin=label,n=n,rho=rho,paths=paths,t=t)
                for k in ("mean","msd","variance","slope"):
                    val=f[k][a,j]
                    row[k]=float(val) if np.isfinite(val) else ""
                    row[k+"_se"]=float(jk(l[k][:,a,j])) if np.all(np.isfinite(l[k][:,a,j])) else ""
                row.update(asymptote=(1-rho)/rho*np.sqrt(2*t/np.pi),
                           slope_300_3000=float(f["late_slope"][a]),
                           slope_300_3000_se=float(jk(l["late_slope"][:,a])))
                transport.append(row)
                for (aa,jj,x),count in sorted(h.items()):
                    if aa==a and jj==j:
                        histogram.append(dict(group=name,origin=label,t=t,x=x,count=count,mass=count/norm))
            for j,t in enumerate(PROFILE_TIMES):
                width=12 if t==3000 else 4
                for k in range(1,4):
                    pred=theory(k,OFFSETS,t,rho) if k<3 or rho==.5 else None
                    y=f["profiles"][a,j,k-1]
                    loo=l["profiles"][:,a,j,k-1]
                    error=jk(loo)
                    for i,r in enumerate(OFFSETS):
                        profiles.append(dict(group=name,origin=label,t=t,order=k,r=int(r),
                            cumulant=y[i],se=error[i],theory=pred[i] if pred is not None else ""))
                    for begin in range(0,len(OFFSETS),width):
                        sl=slice(begin,begin+width)
                        r=OFFSETS[sl]
                        binned.append(dict(group=name,origin=label,t=t,order=k,r0=r[0],r1=r[-1],
                            v=r.mean()/np.sqrt(2*t),cumulant=y[sl].mean(),se=jk(loo[:,sl].mean(axis=-1)),
                            theory=pred[sl].mean() if pred is not None else ""))
        pathrows=[]
        for p in sorted(folder.glob("*.csv")):
            with p.open() as stream: pathrows.extend(csv.DictReader(stream))
        require(len(pathrows)==paths,"Missing path receipts")
        for r in pathrows:
            hashes.append(dict(group=name,replica=r["replica"],seed=r["seed"],sha256=r["hash"]))
        work.append(dict(group=name,n=n,rho=rho,paths=paths,blocks=blocks,
            attempts=sum(int(r["attempts"]) for r in pathrows),hops=sum(int(r["hops"]) for r in pathrows),
            **{k:sum(float(r[k]) for r in pathrows) for k in ("wall_s","advance_s","read_lift_s","startup_s","analysis_s")}))
    for filename,items in [("transport.csv",transport),("profiles.csv",profiles),("profile_bins.csv",binned),
                           ("distributions.csv",histogram),("work.csv",work),("path_hashes.csv",hashes),
                           ("convergence.csv",convergence)]:
        rows(out/filename,items)
    # Keep every signed raw offset while making the public example portable.
    raw=out/"profiles.csv"
    (out/"profiles.csv.gz").write_bytes(gzip.compress(raw.read_bytes(),mtime=0))
    raw.unlink()
