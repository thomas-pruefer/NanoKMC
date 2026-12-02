"""Reconstruct the pooled tracer and vacancy factors and compare Figure 7."""
import argparse
import csv
import json
from pathlib import Path
import time

import numpy as np
from transport import block_totals, check, coordinates, replay
from sensitivity import fixed_hops

HERE=Path(__file__).resolve().parent
WINDOWS=(64,256,1024,4096,16384,32768)


def write_rows(path,rows):
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=rows[0],lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def make_trace(out,atom,vac,ds,labels,s):
    start=256
    a=atom[start:start+192]
    d=ds[start:start+192]
    # First immediate reversal involving B in this fixed interval.
    h=next(i for i in range(len(a)-1) if a[i]==a[i+1] and labels[a[i]]==1 and np.array_equal(d[i],-d[i+1]))
    tagged=a[h]
    vp=np.vstack((np.zeros(3,dtype=int),np.cumsum(-d,axis=0)))
    tp=np.vstack((np.zeros(3,dtype=int),np.cumsum(d*(a==tagged)[:,None],axis=0)))
    tp+=vp[h+1]-tp[h]
    write_rows(out/"paths.csv",[dict(hop=i,vx=v[0]/2,vy=v[1]/2,vz=v[2]/2,
                 bx=b[0]/2,by=b[1]/2,bz=b[2]/2) for i,(v,b) in enumerate(zip(vp,tp))])
    upto=start+h
    pos=coordinates(s["cells"])
    np.add.at(pos,atom[:upto],ds[:upto])
    np.add.at(pos,vac[:upto],-ds[:upto])
    side=2*s["cells"]
    rel=(pos-pos[vac[upto]]+side//2)%side-side//2
    shell=np.flatnonzero((rel**2).sum(axis=1)<=2)
    check(len(shell)==13,"Witness must have exactly twelve neighbours")
    write_rows(out/"shell.csv",[dict(id=int(i),species="ABV"[labels[i]],x=rel[i,0]/2,
           y=rel[i,1]/2,z=rel[i,2]/2,exchanges=int(i==tagged)) for i in shell])
    (out/"witness.json").write_text(json.dumps(dict(case=s["id"],initial_hops=start,
       displayed_hops=len(a),frame_before=h,atom_id=int(tagged),vacancy_id=int(vac[upto]),
       global_event_indices_one_based=[int(upto+1),int(upto+2)]),indent=2)+"\n",encoding="utf-8")


def summarize(per, group, s, windows):
    N=4*s["cells"]**3
    results=[]
    for window in windows:
        for split in (("all","early","late") if window==1024 else ("all",)):
            for sp in "ABV":
                rows=[r for r in per if (r["group"],r["window"],r["split"],r["species"])==(group,window,split,sp)]
                num=sum(r["sum_d2_halfcell"] for r in rows)
                den=sum(r["hops"] for r in rows)
                f=num/(2*den) if den else None
                err=None
                if f is not None and len(rows)>1 and all(den>r["hops"] for r in rows):
                    loo=np.array([(num-r["sum_d2_halfcell"])/(2*(den-r["hops"])) for r in rows])
                    err=float(np.sqrt((len(rows)-1)*np.mean((loo-loo.mean())**2)))
                fmt=lambda x:"" if x is None else format(x,".8g")
                results.append(dict(group=group,ratio=s["ratio"],x_B=s["B"]/N,x_V=s["V"]/N,sites=N,
                     species=sp,window=window,split=split,replicas=len(rows),blocks=sum(r["blocks"] for r in rows),
                     hops=den,factor=fmt(f),replica_se=fmt(err)))
    return results


def analyze(data,out,long_run=False):
    out.mkdir(parents=True,exist_ok=False)
    per,totals,checks,groups=[],[],[],{}
    identity=[]
    t=time.perf_counter()
    windows=(1024,16384,65536,262144) if long_run else WINDOWS
    for rec in json.loads((data/"acquisition.json").read_bytes()):
        s=rec["spec"]
        g=s.get("group",s["id"])
        groups[g]=s
        atom,vac,d,labels,metrics=replay(data/"runs"/s["id"],s)
        metrics.update(id=s["id"],group=g,native_seconds=rec["native_seconds"],public_seconds=rec["public_seconds"])
        # Fractions count immediate reversals in each persistent vacancy's own event sequence.
        nback=ntest=0
        for vid in np.unique(vac):
            vd=d[vac==vid]
            nback+=int((vd[1:]==-vd[:-1]).all(axis=1).sum())
            ntest+=len(vd)-1
        metrics.update(reversed_pairs=nback,consecutive_pairs=ntest)
        checks.append(metrics)
        if s["id"]=="r100_B025_s01":
            make_trace(out,atom,vac,d,labels,s)
        skip=256*s["V"]
        at,va,dd=atom[skip:],vac[skip:],d[skip:]
        for lab,h,num,den,qualifying,population in fixed_hops(at,va,dd,labels):
            identity.append(dict(id=s["id"],group=g,species="ABV"[lab],identity_hops=h,
                                 sum_d2_halfcell=num,window_hops=den,identities=qualifying,population=population))
        for window in windows:
            length=window*s["V"]
            nblocks=len(at)//length
            startmid=(nblocks//2)*length
            segments=[("all",0,len(at))]
            if window==1024:
                segments.extend([("early",0,startmid),("late",startmid,nblocks*length)])
            for split,lo,hi in segments:
                stats=block_totals(at[lo:hi],va[lo:hi],dd[lo:hi],labels,length)
                for species,(num,den,b) in zip("ABV",stats):
                    per.append(dict(id=s["id"],group=g,window=window,split=split,species=species,
                                    sum_d2_halfcell=num,hops=den,blocks=b))
    for group,s in groups.items():
        totals.extend(summarize(per,group,s,windows))
    write_rows(out/"replicas.csv",per)
    write_rows(out/"factors.csv",totals)
    write_rows(out/"checks.csv",checks)
    write_rows(out/"fixed_hops.csv",identity)
    with (HERE/"fig7_readings.csv").open() as f:
        original=list(csv.DictReader(f))
    pairs=[]
    for r in totals:
        if r["window"]!=1024 or r["split"]!="all" or not r["group"].startswith("r"):
            continue
        pts=[q for q in original if int(q["ratio"])==r["ratio"] and q["species"]==r["species"]]
        q=min(pts,key=lambda v:abs(float(v["x_B"])-r["x_B"]))
        # Whole symbol widths are ~0.015 x units. Match only marker centres <0.003 apart.
        if abs(float(q["x_B"])-r["x_B"])>.003:
            continue
        factor=float(r["factor"])
        pairs.append(dict(group=r["group"],ratio=r["ratio"],species=r["species"],x_B=r["x_B"],
                     source_x=q["x_B"],source_factor=q["factor"],factor=factor,
                     difference=round(factor-float(q["factor"]),7),replica_se=r["replica_se"]))
    if pairs:
        write_rows(out/"comparison.csv",pairs)
    print(f"Analyzed {len(checks)} trajectories in {time.perf_counter()-t:.2f} s",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--long",action="store_true",help="Use the targeted long-run windows")
    args=p.parse_args()
    analyze(args.data,args.output,args.long)
