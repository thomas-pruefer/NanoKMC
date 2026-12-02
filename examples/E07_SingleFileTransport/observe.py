"""Drive an unedited native chain. Persist rich traces only for designated controls."""
import hashlib
import json
from pathlib import Path
from time import perf_counter
import numpy as np
from file_model import lift,prepare,protocol,require,setup


def acquire(worker,folder,n,m,key,times,*,events=False,targets=None):
    begin=perf_counter()
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=False)
    initial,target,seed=protocol(n,m,key,times)
    if targets is not None:
        target=np.asarray(targets,dtype=np.int64)
    cfg=prepare(folder/"input",initial,seed,2+int(target[-1])//n,",accepted_events=true" if events else "")
    last_pos=np.flatnonzero(initial).astype(np.int64)
    origin=last_pos.copy()
    positions=[]; counters=[]
    tick=accepted=0
    advance=read=0.
    guard=(n*m-1)//2
    digest=hashlib.sha256(initial.tobytes())
    with setup(worker)(worker,cfg,folder/"run",controller=dict(name="E07 Poisson bond attempts",key=list(key))) as s:
        startup=perf_counter()-begin
        for wanted in target:
            # At least one read for zero/repeated targets. Intermediate reads
            # bound total possible travel independently of how unlikely winding is.
            while True:
                stop=min(int(wanted),tick+guard)
                a=perf_counter()
                s.advance_to(stop)
                advance+=perf_counter()-a
                a=perf_counter()
                fr=np.array(s.read(range(n)),dtype=np.uint8)
                stats=s.stats()
                last_pos=lift(fr,last_pos,stats["accepted"]-accepted)
                require(stats["attempt"]==stop and stats["selected"]==stats["accepted"]
                        and stats["eligible"]==np.count_nonzero((fr>0)!=np.roll(fr>0,1)),
                        "Native clock, mask or unit acceptance")
                tick,accepted=stop,stats["accepted"]
                read+=perf_counter()-a
                if tick==wanted:
                    break
            positions.append(last_pos.copy())
            counters.append([stop,stats["selected"],accepted])
            digest.update(last_pos.astype("<i8").tobytes())
            digest.update(np.array(counters[-1],dtype="<i8").tobytes())
        s.validate()
        require(s.inventory()==[n-m,m-1,1],"Endpoint inventory")
    receipt=json.loads((folder/"run/run.json").read_text())
    require(receipt["executable_sha256"]==hashlib.sha256(worker.read_bytes()).hexdigest(),
            "Receipt identity")
    meta=dict(worker_sha256=receipt["executable_sha256"],seed=seed,hash=digest.hexdigest(),attempts=tick,hops=accepted,
              startup_s=startup,advance_s=advance,read_lift_s=read,wall_s=perf_counter()-begin)
    return np.array(positions),np.array(counters),meta
