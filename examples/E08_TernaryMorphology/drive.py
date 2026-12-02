import argparse
import concurrent.futures
import json
from pathlib import Path
from model import run
from verify import verify

def campaign(mode,worker,out,wall_budget=None):
    out=Path(out)
    out.mkdir(parents=True,exist_ok=False)
    if mode=='validate':
        verify(worker,out); return True
    cases=[(32,c,r,4800) for c in (.1,.4,.8) for r in range(3)]+[(48,c,0,4800) for c in (.1,.4,.8)]
    if mode=='quick': cases=[(12,c,0,40) for c in (.1,.4,.8)]
    if mode=='paper-target': cases=[(128,c,0,4800) for c in (.1,.4,.8)]
    def one(case):
        l,c,r,end=case
        times=[t for t in (0,40,200,400,800,1200,2000,3200,4800) if t<=end]
        return run(worker,out/f'L{l}_c{int(10*c)}_r{r}',l,c,r,times,budget=wall_budget if wall_budget is not None else (43200 if mode=='paper-target' else 1200 if l==48 else 600))
    with concurrent.futures.ThreadPoolExecutor(max_workers=1 if mode=='paper-target' else 3) as pool:
        results=list(pool.map(one,cases))
    (out/'campaign.json').write_text(json.dumps(results,indent=2))
    complete=all(r['complete'] for r in results)
    (out/'status.json').write_text(json.dumps(dict(complete=complete,trajectories=[
        {k:r[k] for k in ('L','c','rep','requested_target','achieved_target','complete','reason','native_status')} for r in results]),indent=2))
    return complete
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=('quick','full','paper-target','validate'))
    p.add_argument('--worker',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    if not campaign(a.mode,a.worker,a.out): raise SystemExit(2)
