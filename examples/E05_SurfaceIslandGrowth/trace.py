"""Count departures by coordination in one reversible, event-resolved surface trajectory."""
import csv
from collections import Counter
import json
import math
from pathlib import Path
import numpy as np
from controller import grow
from surface import D0,ES,KB,F,require,write_json
from validate import near


def replay(folder):
    receipt=json.loads((folder/"receipt.json").read_bytes())
    L=receipt["L"]
    occupancy=set()
    counts=Counter()
    witness=None
    with (folder/"run"/"accepted_events.csv").open(newline="") as ev,(folder/"arrivals.csv").open(newline="") as dep:
        hops=iter(csv.DictReader(ev))
        event=next(hops,None)
        for arrival in csv.DictReader(dep):
            tick=int(arrival["attempt"])
            while event is not None and int(event["attempt"])<=tick:
                a,b=int(event["first_site"]),int(event["second_site"])
                u,v=(a,b) if event["first_before"]=="1" else (b,a)
                require(u in occupancy and v not in occupancy and v in near(u,L),"Impossible physical hop")
                m=len(near(u,L)&occupancy)
                after=len(near(v,L)&occupancy)-1
                counts[m,after]+=1
                if witness is None and m==1 and after==0:
                    x,y=divmod(u,L)
                    points=[]
                    for dx in range(-2,3):
                        for dy in range(-2,3):
                            if ((x+dx)%L)*L+(y+dy)%L in occupancy:
                                points.append([dx,dy])
                    dest=(np.array(divmod(v,L))-[x,y]+L//2)%L-L//2
                    witness=dict(occupied=points,dest=dest.tolist(),attempt=int(event["attempt"]))
                occupancy.remove(u)
                occupancy.add(v)
                event=next(hops,None)
            site=int(arrival["target_site"])
            require((site not in occupancy)==bool(int(arrival["inserted"])),"Wrong arrival in event replay")
            occupancy.add(site)
        require(event is None,"Hops past the stopping insertion")
    last=np.fromfile(folder/"run"/"occupations.u8",dtype="u1")[-L*L:]
    require(occupancy==set(np.flatnonzero(last)) and sum(counts.values())==receipt["accepted"],"Trace terminal state")
    require(witness is not None,"No detached one-bond atom found")
    return dict(accepted=receipt["accepted"],counts={f"{m}_to_{k}":v for (m,k),v in sorted(counts.items())},
                witness=witness,sites=L*L,R=receipt["R"],temperature_K=900,EN_eV=.4)


def acquire_trace(worker,out):
    r=D0*math.exp(-ES/(KB*900))/F
    grow(worker,out,32,r,51501,trace=True)
    write_json(out/"event_study.json",replay(out))


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--worker",type=Path,required=True)
    a=p.parse_args()
    acquire_trace(a.worker.resolve(),a.out)
