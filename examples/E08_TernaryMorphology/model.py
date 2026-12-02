"""Selected-unlike-proposal observations of a periodic three-label mixture."""
import hashlib
import json
import sys
import time
from pathlib import Path
import numpy as np

HERE=Path(__file__).resolve().parent
def check(ok,message):
    if not ok: raise ValueError(message)
def measure(frame):
    s=frame.astype(np.int32)-1
    norm=int(np.sum(s*s))
    radii=[]
    for axis in range(3):
        radii.append(next((k for k in range(1,len(s)//2+1)
            if 5*int(np.sum(s*np.roll(s,k,axis)))<norm),None))
    counts=np.zeros((3,3),np.int64)
    for axis in range(3):
        other=np.roll(frame,1,axis)
        counts+=np.bincount((3*np.minimum(frame,other)+np.maximum(frame,other)).ravel(),minlength=9).reshape(3,3)
    return dict(axial=radii,R=float(np.linalg.norm(radii)) if None not in radii else None,
                unlike=int(counts[0,1]+counts[0,2]+counts[1,2]),minus_plus=int(counts[0,2]),
                solvent_contacts=int(counts[0,1]+counts[1,2]),H=int(counts[0,1]+4*counts[0,2]+counts[1,2]))
def run(worker,folder,L,c,rep,times,chunk=3000000,budget=180,cap_factor=90):
    worker=Path(worker).resolve(strict=True)
    sys.path.insert(0,str(worker.parent/'nanokmc_io'))
    from nanokmc_case_session import CaseSession
    folder=Path(folder).resolve()
    folder.mkdir(parents=True,exist_ok=False)
    inputs=folder/'input'
    inputs.mkdir()
    n=L**3
    init=8000000+10000*L+100*round(10*c)+rep
    seed=init+4000000
    start=time.perf_counter()
    labels=np.random.default_rng(init).choice(3,n,p=[(1-c)/2,c,(1-c)/2]).astype(np.uint8)
    names=('minus','solvent','plus')
    with (inputs/'sites.csv').open('w',newline='\n') as f:
        f.write('site_id,label\n')
        f.writelines(f'{i},{names[v]}\n' for i,v in enumerate(labels))
    until=int(cap_factor*max(times)+1)
    cfg=(HERE/'case.toml.in').read_text().format(L=L,seed=seed,until=until)
    (inputs/'case.toml').write_text(cfg)
    inv=np.bincount(labels,minlength=3).tolist()
    rows=[];advance=0.;read_s=0.;frames=[]; reason=None
    with CaseSession(worker,inputs/'case.toml',folder/'run',controller={'name':'ternary selected-bond observation'}) as s:
        stats=s.stats()
        check(stats['selected']==stats['attempt']==0,'Clock origin')
        for t in times:
            q=3*n*t
            while stats['selected']<q:
                step=min(q-stats['selected'],until*n-stats['attempt'],chunk)
                if step<=0 or stats['eligible']==0 or time.perf_counter()-start>budget:
                    reason=('empty eligible list' if stats['eligible']==0 else 'original-attempt cap' if step<=0 else 'wall-time budget')
                    break
                tick=time.perf_counter()
                s.advance_to(stats['attempt']+step)
                advance+=time.perf_counter()-tick
                stats=s.stats()
            check(stats['selected']<=q,'Selected clock overshoot')
            tick=time.perf_counter()
            frame=np.concatenate([np.asarray(s.read(range(i,min(i+4096,n))),np.uint8) for i in range(0,n,4096)]).reshape((L,)*3)
            read_s+=time.perf_counter()-tick
            obs=measure(frame)
            check(obs['unlike']==stats['eligible'] and np.bincount(frame.ravel(),minlength=3).tolist()==inv,'Graph and inventory')
            if not rows: check(np.array_equal(labels,frame.ravel()),'Initial labels')
            rows.append(dict(target=t,iteration=stats['selected']/(3*n),**stats,**obs,sha256=hashlib.sha256(frame.tobytes()).hexdigest()))
            frames.append(frame)
            if reason: break
        s.validate()
    np.savez_compressed(folder/'frames.npz',frames=np.array(frames))
    receipt=json.loads((folder/'run/run.json').read_bytes())
    check(receipt["executable_sha256"]==hashlib.sha256(worker.read_bytes()).hexdigest(),'Receipt')
    report=dict(worker_sha256=receipt["executable_sha256"],L=L,c=c,rep=rep,initial_seed=init,worker_seed=seed,inventory=inv,rows=rows,complete=reason is None,
      reason=reason,requested_target=times[-1],achieved_target=rows[-1]['iteration'],advance_s=advance,read_s=read_s,wall_s=time.perf_counter()-start,native_status=receipt['status'],chunk=chunk,cap_attempts=until*n,budget_s=budget)
    (folder/'results.json').write_text(json.dumps(report,indent=2))
    print(folder.name,rows[-1]['iteration'],round(report['wall_s'],3),'s',flush=True)
    return report
