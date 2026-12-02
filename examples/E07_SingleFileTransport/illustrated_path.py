"""A prespecified independent 64-site channel for the opening illustration."""
import csv
import json
from pathlib import Path
import numpy as np
from file_model import require
from observe import acquire


def illustrate(worker,folder):
    times=np.linspace(0,64,513)
    pos,c,meta=acquire(worker,folder,64,32,[51,64,32,0],times,events=True)
    loc=pos[0].copy()
    ids={int(i):rank for rank,i in enumerate(loc)}
    with (folder/"run/accepted_events.csv").open() as f:
        events=list(csv.DictReader(f))
    seen=0
    for frame,row in zip(pos,c):
        while seen<int(row[2]):
            e=events[seen]
            a,b=int(e["first_site"]),int(e["second_site"])
            src,dest,step=(a,b,1) if int(e["first_before"]) else (b,a,-1)
            require(dest not in ids and int(e["attempt"])<=row[0],"Illustrated exclusion or observation")
            rank=ids.pop(src)
            ids[dest]=rank
            loc[rank]+=step
            seen+=1
        require(np.array_equal(loc,frame),"Illustrated identity from event log")
    out=folder/"channel.npz"
    np.savez_compressed(out,times=times,positions=pos,n=64)
    (folder/"path.json").write_text(json.dumps(meta,indent=2)+"\n")
    return out
