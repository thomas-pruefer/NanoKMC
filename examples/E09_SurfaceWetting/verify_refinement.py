"""Independent deterministic fixtures for gate decisions and an exact restart witness."""
import csv
import json
from pathlib import Path
import numpy as np
from equilibration import assess
from wetting import run,check
from continue_run import resume

def observations_equal(left,right):
    with (left/'run/observations.csv').open() as f,(right/'run/observations.csv').open() as g:
        a=list(csv.DictReader(f));b=list(csv.DictReader(g))
    check(len(a)<=len(b),'Missing prefix observations')
    for x,y in zip(a,b):
        for k in x:
            if k not in ('evolution_seconds','advance_seconds'):
                check(float(x[k])==float(y[k]),'Scientific observation '+k)
    first=(left/'run/occupations.u8').read_bytes()
    check((right/'run/occupations.u8').read_bytes()[:len(first)]==first,'Occupation prefix')
    return len(a)

def gate_fixtures():
    from copy import deepcopy
    paths=[]
    for rep in range(6):
        paths.append(dict(name=str(rep),rough=True,attr=.7,rep=rep,map_seed=rep//2,shape='wide' if rep%2 else 'tall',
            windows=[dict(angle=60.,end=stop,geometry=True,batches=[60.]*4) for stop in (200000,280000,360000)]))
    check(assess(paths)[0]['equilibrium'],'Constant identical starts')
    opposite=deepcopy(paths)
    for r in opposite:
        shift=(r['map_seed']-1)*5
        for i,w in enumerate(r['windows']):w['angle']+=shift*i
    g=assess(opposite)[0]
    check(not g['temporal'] and g['preparation'] and [m['temporal'] for m in g['maps']]==[False,True,False],'Opposite map drift')
    starts=deepcopy(paths)
    for r in starts:
        if r['shape']=='wide':
            for w in r['windows']:w.update(angle=66.,batches=[66.]*4)
    g=assess(starts)[0]
    check(g['temporal'] and not g['preparation'] and not g['equilibrium'],'Independent start test')
    paths[0]['windows'][0]['geometry']=False
    g=assess(paths)[0]
    check(not g['geometry'] and g['temporal'] and g['preparation'] and not g['equilibrium'],'Separate geometry gate')

def exact_control(worker,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    args=((12,6,12),True,.7,1,16,'wide')
    run(worker,out/'source',*args,[0,10,20],checkpoint=True)
    run(worker,out/'uninterrupted',*args,[0,10,20,30,40])
    resume(worker,out/'source',out/'resumed',[30,40])
    return observations_equal(out/'uninterrupted',out/'resumed')
