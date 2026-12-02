"""Measure saved E05 endpoints, fit ensemble means and compare unshifted literature readings."""
import csv
import json
from pathlib import Path
import numpy as np
from controller import interval
from ensemble import plan
from surface import F,GRID,HERE,census,physical,represented,require,sha,streams,write_json
from trace import replay as replay_events


def csv_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def csv_out(path,rows):
    with path.open("w",newline="",encoding="utf-8") as file:
        w=csv.DictWriter(file,list(rows[0]),lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def recount(folder):
    receipt=json.loads((folder/"receipt.json").read_bytes())
    L,n=receipt["L"],receipt["sites"]
    native=json.loads((folder/"run"/"run.json").read_bytes())
    require(native["worker"]["sha256"]==receipt["worker"] and native["variation"]=="generic"
            and native["evaluator"]=="regular_local_law" and native["clock"]=="exact_mcs","Wrong native model")
    initial,final=np.fromfile(folder/"run"/"occupations.u8",dtype=np.uint8).reshape(2,L,L)
    require(initial.sum()==0 and final.max()<=1,"Invalid site labels or initial condition")
    a,b,c,seed=streams(receipt["key"])
    require(seed==receipt["seed"],"Native seed mismatch")
    seconds=attempts=success=0
    history=csv_rows(folder/"arrivals.csv")
    for row in history:
        dt,k=interval(a,b,n,receipt["R"]*F)
        seconds+=dt
        attempts+=k
        require(int(c.integers(n))==int(row["target_site"]) and seconds==float(row["seconds"])
                and attempts==int(row["attempt"]),"Arrival RNG or absolute clock mismatch")
        require(success<receipt["target"],"Second arrival past the target")
        success+=int(row["inserted"])
    sizes=census(final)
    term=native["terminal_observation"]
    neighbours=sum(np.roll(final,k,axis=j) for j in (0,1) for k in (-1,1))
    require(int(np.count_nonzero((final==1)&(neighbours==0)))==sizes.count(1) and
            int((4-neighbours[final==1]).sum())==term["eligible_edges"],"Independent endpoint graph count")
    require(term["observation_phase"]=="controller_close" and term["actual_attempts"]==attempts
            and term["count_1"]==success==receipt["hits"]==int(final.sum())
            and term["accepted_exchanges"]==receipt["accepted"] and term["selected_proposals"]==receipt["selected"]
            and sha(folder/"arrivals.csv")==receipt["timeline_sha256"]
            and sha(folder/"run"/"occupations.u8")==receipt["frame_sha256"]
            and sizes==receipt["sizes"] and receipt["monomers"]==sizes.count(1)
            and receipt["islands"]==len(sizes)-sizes.count(1),"Mass, frame, history or native counters differ")
    if receipt["status"]=="coverage":
        require(success==receipt["target"] and int(history[-1]["inserted"])==1,"Invalid terminal arrival")
    # Undo ONLY the final successful insertion on a copy: there is no intervening hop.
    if history and int(history[-1]["inserted"]):
        x,y=divmod(int(history[-1]["target_site"]),L)
        m=sum(int(final[(x+dx)%L,(y+dy)%L]) for dx,dy in ((1,0),(0,1),(-1,0),(0,-1)))
        before=final.copy()
        before[x,y]=0
        was=census(before)
        receipt.update(pre_monomers=was.count(1),pre_islands=len(was)-was.count(1),last_neighbours=m)
    else:
        receipt.update(pre_monomers=None,pre_islands=None,last_neighbours=None)
    return receipt


def density_and_fits(rows,paper,out):
    summaries=[]
    fits=[]
    rng=np.random.default_rng(55013)
    for L,group in ((80,"primary"),(120,"finite"),(512,"published_size")):
        selected=[r for r in rows if r["group"]==group and r["status"]=="coverage"]
        for species in ("islands","monomers"):
            means=[]
            boots=[]
            rs=sorted(set(r["R"] for r in selected))
            for ratio in rs:
                vals=np.array([r[species] for r in selected if r["R"]==ratio])
                b=vals[rng.integers(0,len(vals),size=(10000,len(vals)))].mean(axis=1)/L**2
                mean=vals.mean()/L**2
                bootlo,boothi=np.quantile(b,[.025,.975])
                literature=[r for r in paper if r["series"]==species]
                source=float(np.exp(np.interp(np.log(ratio),np.log([float(r["R"]) for r in literature]),
                                          np.log([float(r["density"]) for r in literature]))))
                summaries.append(dict(group=group,L=L,R=ratio,observable=species,reps=len(vals),
                     total_count=int(vals.sum()),zero_paths=int(np.sum(vals==0)),mean=mean,
                     standard_error=vals.std(ddof=1)/np.sqrt(len(vals))/L**2,lo95=bootlo,hi95=boothi,
                     literature_interpolated=source,relative_difference=mean/source-1))
                means.append(mean)
                boots.append(b)
            if group!="primary":
                continue
            for window,ix in (("all",slice(None)),("drop_low",slice(1,None)),
                              ("drop_high",slice(None,-1)),("middle_three",slice(1,-1))):
                x=np.log(np.array(rs)[ix])
                y=np.array(means)[ix]
                require(np.all(y>0),"A primary ensemble mean is zero; an unmodified log fit is undefined")
                matrix=np.array(boots)[ix,:]
                ok=np.all(matrix>0,axis=0)
                weights=(x-x.mean())/np.sum((x-x.mean())**2)
                slopes=weights@np.log(matrix[:,ok])
                point=float(weights@np.log(y))
                low,high=np.quantile(slopes,[.025,.975])
                fits.append(dict(observable=species,window=window,points=len(x),R_min=rs[ix][0],
                                 R_max=rs[ix][-1],slope=point,lo95=low,hi95=high,
                                 undefined=int((~ok).sum()),bootstrap_reps=matrix.shape[1]))
    csv_out(out/"densities.csv",summaries)
    csv_out(out/"slopes.csv",fits)


def analyze(root,out):
    out.mkdir(parents=True,exist_ok=False)
    records=[]
    surfaces={}
    for group in ("pilots","primary","finite","published_size","morphology","physical_trace"):
        folders=([root/group] if group=="physical_trace" else sorted(p.parent for p in (root/group).glob("*/receipt.json")))
        got=set()
        for folder in folders:
            r=recount(folder)
            got.add((r["L"],r["R"],r["key"]))
            r.pop("sizes")
            records.append(dict(group=group,**r))
            if group=="morphology":
                with np.load(folder/"frames.npz") as frames:
                    for k in frames:
                        surfaces["theta"+k[1:]]=frames[k]
            if group=="primary" and r["key"] in (60000,60400):
                with np.load(folder/"frames.npz") as frames:
                    surfaces[f"primary{r['R']}"]=frames[f"n{r['hits']}"]
        if group!="physical_trace":
            require(got==set(plan(group)),"Incomplete or unexpected assigned cases: "+group)
    np.savez_compressed(out/"surfaces.npz",**surfaces)
    # Earlier serial pilots predate the optional event-trace flag.
    for r in records:
        r.setdefault("EN_eV",1.)
    csv_out(out/"paths.csv",records)
    density_and_fits(records,csv_rows(HERE/"reference"/"figure2a.csv"),out)
    write_json(out/"event_study.json",replay_events(root/"physical_trace"))
    bounds=[]
    for r in (50000,100000,200000,*GRID):
        kt,eps=physical(r)
        for m in range(4):
            p=eps**m
            bounds.append(dict(R=r,T_K=kt/8.617333262e-5,m=m,ideal=p,represented=represented(p),
                               effective_over_ideal=represented(p)/p))
    csv_out(out/"precision.csv",bounds)
