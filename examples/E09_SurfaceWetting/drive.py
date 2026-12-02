from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path
from wetting import run

def campaign(mode,worker,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    dims=(52,10,26); area=132
    cases=[]
    for rough in (False,True):
        for attr in (.3,.5,.7,.9):
            for rep in range(6 if rough else 4):
                cases.append((f'{"rough" if rough else "smooth"}_{int(10*attr)}_{rep}',dims,rough,attr,rep,area))
    for label,geometry,count in [('baseline',dims,area),('wider',(68,10,26),area),('longer',(52,16,26),area),('higher',(52,10,34),area),('inventory',dims,190)]:
        cases.append((label,geometry,False,.7,10,count))
    until=120000
    if mode=='quick':
        cases=[('smooth',(22,6,16),False,.7,0,30),('rough',(22,6,16),True,.7,1,30)]
        until=300

    def one(case):
        name,box,rough,attr,rep,m=case
        extended=mode=='full' and name.startswith(('smooth_','rough_')) and attr in (.3,.5,.7)
        times=list(range(0,(360000 if extended else until)+1,5000)) if until>300 else [0,50,100,200,300]
        return run(worker,out/name,box,rough,attr,rep,m,'wide' if rep%2 else 'tall',times,budget=600,checkpoint=extended)
    with ThreadPoolExecutor(max_workers=4) as pool:
        results=list(pool.map(one,cases))
    (out/'campaign.json').write_text(json.dumps(results,indent=2))
    catalog={c[0]:out/c[0] for c in cases}
    stages=[]
    if mode=='full':
        from equilibration import screen
        from continue_run import resume
        first=screen(catalog,out/'gate360.json');stages.append(first)
        unresolved={(d['rough'],d['attraction']) for d in first['decisions'] if not d['equilibrium']}
        added=[c[0] for c in cases if c[0].startswith(('smooth_','rough_')) and (c[2],c[3]) in unresolved]
        def extend(name):
            dest=out/'continuations'/name
            resume(worker,catalog[name],dest,list(range(365000,600001,5000)))
            return name,dest
        with ThreadPoolExecutor(max_workers=4) as pool:
            catalog.update(dict(pool.map(extend,added)))
        if added: stages.append(screen({n:catalog[n] for n in added},out/'gate600.json'))
    return catalog,stages
