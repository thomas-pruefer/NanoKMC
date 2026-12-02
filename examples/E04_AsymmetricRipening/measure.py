"""Measure periodic minority components from saved public FCC frames."""
import csv
import json
from collections import Counter
from pathlib import Path
import numpy as np
from model import A, make_plan
from acquire import sha

OFFSETS=np.array([(i,j,k) for i in (-1,0,1) for j in (-1,0,1) for k in (-1,0,1)
                  if i*i+j*j+k*k==2],dtype=int)
GROUPS=("controls","pilot","geometry","extended","events","box","oxide_clock")


def xyz(ids,c):
    ids=np.asarray(ids)
    y=(ids//c)%(2*c)
    x=ids//(2*c*c)
    return np.stack((x,y,2*(ids%c)+(x+y)%2),axis=-1)


def site_ids(pos,c):
    x,y,z=np.moveaxis(np.asarray(pos)%(2*c),-1,0)
    return (x*(2*c)+y)*c+z//2


def components(ids,c):
    """Assign one component per occupied site. Inconsistent lifted cycles flag winding."""
    coords=xyz(ids,c)
    dense=np.full(4*c**3,-1,dtype=np.int32)
    dense[ids]=np.arange(len(ids))
    neigh=dense[site_ids(coords[:,None,:]+OFFSETS,c)]
    labels=np.full(len(ids),-1,dtype=int)
    lift=np.empty((len(ids),3),dtype=int)
    sizes=[]
    winds=[]
    for start in range(len(ids)):
        if labels[start]>=0:
            continue
        label=len(sizes)
        labels[start]=label
        lift[start]=coords[start]
        stack=[start]
        size=0
        winding=False
        while stack:
            i=stack.pop()
            size+=1
            for d in np.flatnonzero(neigh[i]>=0):
                j=neigh[i,d]
                if labels[j]<0:
                    labels[j]=label
                    lift[j]=lift[i]+OFFSETS[d]
                    stack.append(j)
                elif not winding and np.any(lift[j]!=lift[i]+OFFSETS[d]):
                    winding=True
        sizes.append(size)
        winds.append(winding)
    return np.array(sizes),labels,np.array(winds)


def radii(n):
    return np.cbrt(np.asarray(n)*3*A**3/(16*np.pi))


def statistics(sizes,c,cut):
    sels=sizes[sizes>=cut]
    unresolved=int(sizes[sizes<cut].sum())
    n=4*c**3
    return dict(cut=cut,resolved=len(sels),largest=int(sizes.max()),
                mean_nm=float(radii(sels).mean()) if len(sels) else None,
                density_nm3=len(sels)/(c*A)**3,unresolved_sites=unresolved,
                matrix_minority_pct=100*unresolved/(n-int(sels.sum())))


def write_csv(path,rows):
    with path.open("w",encoding="utf-8",newline="") as stream:
        writer=csv.DictWriter(stream,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_data(root,group,s):
    case=root/group/s["id"]
    receipt=json.loads((case/"receipt.json").read_bytes())
    run=case/"run"
    meta=json.loads((run/"run.json").read_bytes())
    if (receipt["spec"]!=s or meta["worker"]["sha256"]!=receipt["worker"] or meta["status"]!="completed"
            or meta["variation"]!="binary_nn" or meta["resolved_layout"]!="fcc_binary_union_19x15"):
        raise ValueError(f"Unexpected run identity: {case}")
    n=4*s["cells"]**3
    frames=np.memmap(run/"occupations.u8",mode="r",dtype=np.uint8).reshape(-1,n)
    with (run/"observations.csv").open(newline="") as file:
        observations=list(csv.DictReader(file))
    if len(frames)!=len(s["times"]) or observations!=receipt["observations"]:
        raise ValueError("Missing or inconsistent records")
    for frame,obs,t in zip(frames,observations,s["times"]):
        mass=int((frame==1).sum())
        if (int(obs["actual_attempts"])!=t*n or int(obs["target_mcs"])!=t or
            float(obs["actual_mcs"])!=t or int(obs["count_1"])!=mass or
            int(obs["frame_offset_bytes"])!=int(obs["observation_index"])*n or
            mass!=(s["count"] if s["minority"]=="Si" else n-s["count"]) or frame.max()>1):
            raise ValueError("Frame, mass or clock inconsistent")
    for name,digest in receipt["outputs"].items():
        if sha(run/name)!=digest:
            raise ValueError(f"Changed output: {name}")
    return case,receipt,frames,observations


def measure(root,out,groups=GROUPS):
    out.mkdir(parents=True,exist_ok=False)
    moments,counts,scaled,runs,hits=[],[],[],[],[]
    gallery={}
    for group in groups:
        for s in make_plan(group):
            case,receipt,frames,observations=run_data(root,group,s)
            last=observations[-1]
            runs.append(dict(group=group,case=s["id"],cells=s["cells"],mcs=s["times"][-1],
                         selected=int(last["selected_proposals"]),accepted=int(last["accepted_exchanges"]),
                         attempts=int(last["actual_attempts"]),native_s=receipt["native_s"],
                         wall_s=receipt["wall_s"],frames_sha256=receipt["outputs"]["occupations.u8"],
                         events_sha256=receipt["outputs"].get("accepted_events.csv",""),
                         table_sha256=receipt["inputs"]["table.dat"],sites_sha256=receipt["inputs"]["sites.csv"]))
            if group in ("controls","events"):
                continue
            first=None
            for obs,frame in zip(observations,frames):
                c=s["cells"]
                t=int(obs["target_mcs"])
                ids=np.flatnonzero(frame==int(s["minority"]=="Si"))
                sizes,labels,wind=components(ids,c)
                if sizes.sum()!=len(ids) or not np.array_equal(np.bincount(labels), sizes):
                    raise ValueError("Lost minority mass in components")
                fields=dict(group=group,case=s["id"],mcs=t)
                for cut in (1,2,3,5,10):
                    m=statistics(sizes,c,cut)
                    moments.append(dict(**fields,**m,winding=int(wind[sizes>=cut].sum())))
                    if cut==2 and m["mean_nm"] is not None and m["mean_nm"]>=1.2 and first is None:
                        first=t
                counts.extend(dict(**fields,sites=int(n),clusters=k)
                              for n,k in sorted(Counter(sizes.tolist()).items()))
                rad=radii(sizes[sizes>=2])
                if len(rad):
                    indexes=np.floor(rad/rad.mean()/.05).astype(int).clip(max=60)
                    hist=np.bincount(indexes,minlength=61)
                    for i,k in enumerate(hist):
                        scaled.append(dict(**fields,lower=i/20,upper=(i+1)/20 if i<60 else "",
                                           clusters=int(k),mass=k/len(rad),
                                           density=k/(len(rad)*.05) if i<60 else ""))
                if group=="extended" and t in (0,160000):
                    key=f"{s['minority']}_{t}"
                    gallery[key+"_id"]=ids.astype(np.int32)
                    gallery[key+"_size"]=sizes[labels].astype(np.int16)
            hits.append(dict(group=group,case=s["id"],cap=s["times"][-1],first_saved_hit=first,
                             status="observed" if first is not None else "administrative_nonhit"))
    write_csv(out/"series.csv",moments)
    write_csv(out/"cluster_counts.csv",counts)
    write_csv(out/"scaled_radius.csv",scaled)
    write_csv(out/"runs.csv",runs)
    write_csv(out/"passage.csv",hits)
    if gallery:
        np.savez_compressed(out/"morphology.npz",**gallery)
