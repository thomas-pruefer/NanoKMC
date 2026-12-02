"""A closed SC liquid ridge with explicit blocked cells and a bottom-wall field."""
import hashlib
import itertools
import json
import os
from pathlib import Path
import subprocess
import time
import numpy as np

HERE=Path(__file__).resolve().parent
VECTORS=[v for v in itertools.product((-1,0,1),repeat=3) if v>(0,0,0)]
WEIGHT={1:1.,2:.3,3:.05}

def check(ok,message):
    if not ok: raise ValueError(message)
def geometry(dims,rough,map_seed,attraction):
    nx,ny,nz=dims
    h=np.ones((nx,ny),int)
    if rough: h+=np.random.default_rng(map_seed).integers(-1,2,h.shape)
    z=np.arange(nz)[None,None,:]
    bottom=z<=h[:,:,None]; wall=bottom | (z==nz-1)
    field=np.zeros(dims)
    for v in VECTORS:
        b=WEIGHT[sum(abs(k) for k in v)]
        for sign in (-1,1):
            field-=attraction*b*np.roll(bottom,tuple(sign*k for k in v),axis=(0,1,2))
    field[wall]=0.
    return h,wall,field
def prepare(folder,dims,rough,attr,rep,area,shape,until,times):
    folder.mkdir(parents=True,exist_ok=False)
    mseed=94100+rep//2
    seed=910000+int(100*attr)*100+int(rough)*20000+rep
    h,wall,field=geometry(dims,rough,mseed,attr)
    x,y,z=np.indices(dims)
    score=((x-(dims[0]-1)/2)/(1.55 if shape=='wide' else .80))**2+(z-1.6)**2
    score=score+np.random.default_rng(seed+4000000).random(dims)*.49
    score[wall]=np.inf
    a=np.where(wall,2,0).astype(np.uint8)
    a.ravel()[np.argsort(score.ravel())[:area*dims[1]]]=1
    with (folder/'sites.csv').open('w',newline='\n') as f:
        f.write('site_id,species\n');f.writelines(f'{i},{v}\n' for i,v in enumerate(a.ravel()))
    with (folder/'site.dat').open('w',newline='\n') as f:
        for i,j,k in np.argwhere(field!=0): f.write(f'{i} {j} {k} 1 {field[i,j,k]:.12g}\n')
    with (folder/'shells.dat').open('w',newline='\n') as f:
        for v in VECTORS:
            s=sum(map(abs,v))
            if s>1: f.write(' '.join(map(str,v))+f' 0 0 0 {-WEIGHT[s]} 0 0\n')
    cfg=(HERE/'case.toml.in').read_text().format(dims=list(dims),times=list(times),seed=seed,until=until)
    (folder/'case.toml').write_text(cfg)
    return a,field,h,dict(native_seed=seed,initial_seed=seed+4000000,map_seed=mseed if rough else None)
def run(worker,folder,dims,rough,attr,rep,area,shape,times,budget=240,checkpoint=False):
    import csv
    worker=Path(worker).resolve(strict=True)
    folder=Path(folder).resolve();folder.mkdir(parents=True,exist_ok=False)
    start=time.perf_counter()
    a,field,h,seeds=prepare(folder/'input',dims,rough,attr,rep,area,shape,times[-1],times)
    if checkpoint:
        cfg=folder/'input/case.toml'
        cfg.write_text(cfg.read_text().replace('fields=["occupations"]',f'fields=["occupations"],restart_at=[{times[-1]}]'))
    t0=time.perf_counter()
    try:
        proc=subprocess.run([str(worker),'case',str(folder/'input/case.toml'),'--output',str(folder/'run')],
            env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1'),capture_output=True,timeout=budget)
    except subprocess.TimeoutExpired:
        (folder/'incomplete.json').write_text(json.dumps({'status':'administrative wall stop','seconds':budget,'requested_mcs':times[-1]}))
        raise
    public=time.perf_counter()-t0
    (folder/'process.log').write_bytes(proc.stdout+proc.stderr)
    check(proc.returncode==0,(proc.stdout+proc.stderr)[-2300:].decode(errors='replace'))
    rec=json.loads((folder/'run/run.json').read_bytes())
    check(rec['status']=='completed' and rec['executable_sha256']==hashlib.sha256(worker.read_bytes()).hexdigest(),'Native receipt')
    frames=np.fromfile(folder/'run/occupations.u8',np.uint8).reshape((-1,*dims))
    with (folder/'run/observations.csv').open() as f: rows=list(csv.DictReader(f))
    check([int(r['target_mcs']) for r in rows]==list(times) and len(frames)==len(rows),'Schedule')
    check(np.array_equal(a,frames[0]),'Input order')
    inventory=int((a==1).sum())
    for fr,r,t in zip(frames,rows,times):
        check(np.array_equal(a==2,fr==2) and (fr==1).sum()==inventory and int(r['actual_attempts'])==a.size*t,'Wall, mass, clock')
        eligible=sum(np.count_nonzero(((fr==0)&(np.roll(fr,1,k)==1))|((fr==1)&(np.roll(fr,1,k)==0))) for k in range(3))
        check(eligible==int(r['eligible_edges']),'Masked SC adjacency')
    report=dict(worker_sha256=rec["executable_sha256"],dims=dims,rough=rough,attr=attr,rep=rep,area=area,inventory=inventory,shape=shape,times=times,
        **seeds,selected=int(rows[-1]['selected_proposals']),accepted=int(rows[-1]['accepted_exchanges']),attempts=int(rows[-1]['actual_attempts']),
        frames_sha256=hashlib.sha256(frames.tobytes()).hexdigest(),native_evolution_s=rec['evolution_seconds'],
        export_s=rec['export_seconds'],public_s=public,wall_s=time.perf_counter()-start)
    (folder/'result.json').write_text(json.dumps(report,indent=2))
    print(folder.name,round(report['wall_s'],2),'s',flush=True)
    return report
