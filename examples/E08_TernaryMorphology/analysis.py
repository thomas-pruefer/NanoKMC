"""Extract paper-clock measurements and the preselected actual frames used for display."""
import csv
import json
from pathlib import Path
import numpy as np

def reduce(raw,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    runs=json.loads((Path(raw)/'campaign.json').read_text())
    rows=[];images={};status=[]
    for run in runs:
        l,c,r=(run[k] for k in ('L','c','rep'))
        base=f'L{l}_c{int(c*10)}_r{r}'
        frames=np.load(Path(raw)/base/'frames.npz')['frames']
        required=run['requested_target']
        achieved=run['rows'][-1]['iteration']
        complete=run['complete'] and achieved==required
        status.append(dict(L=l,c=c,rep=r,requested=required,achieved=achieved,complete=complete,reason=run['reason'],native_status=run['native_status']))
        for i,s in enumerate(run['rows']):
            rows.append(dict(L=l,c=c,rep=r,initial_seed=run['initial_seed'],native_seed=run['worker_seed'],n_minus=run['inventory'][0],n_solvent=run['inventory'][1],n_plus=run['inventory'][2],iteration=s['iteration'],requested_observation=s['target'],target_reached=int(s['selected']==3*l**3*s['target']),attempt=s['attempt'],selected=s['selected'],accepted=s['accepted'],R=s['R'],rx=s['axial'][0],ry=s['axial'][1],rz=s['axial'][2],H=s['H'],polymer_contacts=s['minus_plus'],solvent_contacts=s['solvent_contacts'],sha256=s['sha256']))
        if complete and r==0 and l==min(x['L'] for x in runs):
            images[str(int(c*10))]=frames[-1]
    with (out/'growth.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    complete=all(s['complete'] for s in status)
    (out/'completion.json').write_text(json.dumps(dict(complete=complete,trajectories=status),indent=2))
    if complete:
        np.savez_compressed(out/'specimens.npz',**images)
        with (Path(__file__).parent/'reference/figure14.csv').open() as f:
            paper=list(csv.DictReader(f))
        comparison=[]
        for c in sorted({r['c'] for r in rows}):
            for t in sorted({r['iteration'] for r in rows if r['c']==c}):
                for length in sorted({r['L'] for r in rows}):
                    group=[r for r in rows if r['c']==c and r['iteration']==t and r['L']==length]
                    vals=[r['R'] for r in group if r['R'] is not None]
                    if not group: continue
                    matches=[r for r in paper if float(r['c'])==c and t and abs(float(r['iteration'])-t)<.01*t]
                    comparison.append(dict(c=c,iteration=t,L=length,defined=len(vals),scheduled=len(group),
                        mean_defined=float(np.mean(vals)) if vals else None,
                        minimum_defined=min(vals) if vals else None,maximum_defined=max(vals) if vals else None,
                        published_R=matches[0]['R'] if len(matches)==1 else None))
        with (out/'size_comparison.csv').open('w',newline='') as f:
            w=csv.DictWriter(f,fieldnames=comparison[0]);w.writeheader();w.writerows(comparison)
    (out/'timing.json').write_text(json.dumps([{k:v for k,v in run.items() if k!='rows'} for run in runs],indent=2))
