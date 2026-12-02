"""Prespecified three-degree finite-cell equivalence screens for E09."""
from collections import defaultdict
import json
from pathlib import Path
import numpy as np
from angles import cap,density,ridge
from wetting import check

MARGIN=3.
WINDOW=80000

def windows(path):
    path=Path(path)
    meta=json.loads((path/'result.json').read_bytes())
    ts=np.array(meta['times'])
    end=int(ts[-1])
    check(end in (360000,600000),'Unknown equilibrium review horizon')
    frames=np.memmap(path/'run/occupations.u8',dtype=np.uint8,mode='r',shape=(len(ts),*meta['dims']))
    out=[]
    for stop in (end-2*WINDOW,end-WINDOW,end):
        idx=np.flatnonzero((ts>stop-WINDOW)&(ts<=stop))
        check(len(idx)==16,'Window schedule')
        ds=[];passed=0
        for j in idx:
            frame=frames[j]
            d,_=density(frame,not meta['rough']);ds.append(d)
            g=ridge(frame)
            passed+=int(g['wrap_y'] and not g['wrap_x'] and g['clear_lid'] and g['wall_contact'] and g['xgap']>1)
        fit=cap(np.mean(ds,axis=0))
        batch=[]
        for i in range(0,len(ds),4):
            part=cap(np.mean(ds[i:i+4],axis=0))
            batch.append(None if part is None or part['rms']>=1.2 else part['angle'])
        out.append(dict(first=int(ts[idx[0]]),end=stop,geometry_frames=passed,n_frames=len(ds),angle=fit['angle'] if fit else None,
                        radial_rms=fit['rms'] if fit else None,geometry=bool(passed==len(ds) and fit and fit['rms']<1.2),batches=batch))
    return dict(name=path.name,rough=bool(meta['rough']),attr=meta['attr'],rep=meta['rep'],shape=meta['shape'],map_seed=meta['map_seed'],windows=out)

def t90(df):
    # Lower integer degrees of freedom conservatively round Welch intervals outward.
    return (6.313752,2.919986,2.353364)[min(3,max(1,int(np.floor(df))))-1]

def paired(values):
    v=np.asarray(values,dtype=float)
    if len(v)<2 or not np.isfinite(v).all():return None
    d=float(v.mean());h=float(t90(len(v)-1)*v.std(ddof=1)/np.sqrt(len(v)))
    return [d-h,d+h]

def welch(tall,wide):
    a,b=np.asarray(tall),np.asarray(wide)
    if len(a)<2 or len(b)<2 or not np.isfinite(a).all() or not np.isfinite(b).all():return None
    v=a.var(ddof=1)/len(a);w=b.var(ddof=1)/len(b);gap=a.mean()-b.mean()
    df=(v+w)**2/(v*v/(len(a)-1)+w*w/(len(b)-1)) if v+w else 3.
    h=t90(df)*np.sqrt(v+w)
    return [float(gap-h),float(gap+h)]

def inside(ci):return ci is not None and ci[0]>=-MARGIN and ci[1]<=MARGIN

def assess(paths):
    """Check each substrate separately before combining three independent rough maps."""
    groups=defaultdict(list)
    for x in paths:groups[(x['rough'],x['attr'])].append(x)
    decisions=[]
    for (rough,attr),histories in sorted(groups.items()):
        maps=defaultdict(list)
        for x in histories:maps[x['map_seed'] if rough else 'smooth'].append(x)
        check(len(maps)==(3 if rough else 1),'Map count')
        checks=[]
        for key,rs in sorted(maps.items()):
            arr=np.array([[w['angle'] if w['angle'] is not None else np.nan for w in x['windows']] for x in rs])
            geom=all(w['geometry'] for r in rs for w in r['windows'])
            span=float(np.max(np.ptp(arr,axis=1))) if np.isfinite(arr).all() else None
            delta=np.diff(arr,axis=1)
            ci=[paired(v) for v in delta.T]
            tall=np.array([i for i,x in enumerate(rs) if x['shape']=='tall'])
            wide=np.array([i for i,x in enumerate(rs) if x['shape']=='wide'])
            check(len(tall)==len(wide)==(1 if rough else 2),'Tall/wide allocation')
            diff=arr[tall].mean(axis=0)-arr[wide].mean(axis=0)
            if rough:
                ta=np.array(rs[tall[0]]['windows'][-1]['batches'],float);wi=np.array(rs[wide[0]]['windows'][-1]['batches'],float)
                prep=paired(ta-wi)
            else:prep=welch(arr[tall,-1],arr[wide,-1])
            temporal=span is not None and span<=MARGIN and all(inside(c) for c in ci)
            agreement=bool(np.all(np.abs(diff[1:])<=MARGIN) and inside(prep))
            checks.append(dict(map=key,histories=len(rs),geometry=geom,temporal=temporal,preparation=agreement,max_history_span=span,
                change_ci=ci,previous_start_gap=float(diff[-2]) if np.isfinite(diff[-2]) else None,
                last_start_gap=float(diff[-1]) if np.isfinite(diff[-1]) else None,preparation_ci=prep))
        decisions.append(dict(rough=rough,attraction=attr,end=histories[0]['windows'][-1]['end'],maps=checks,
            geometry=all(m['geometry'] for m in checks),temporal=all(m['temporal'] for m in checks),
            preparation=all(m['preparation'] for m in checks),equilibrium=all(m['geometry'] and m['temporal'] and m['preparation'] for m in checks)))
    return decisions

def screen(catalog,out):
    evidence=[windows(path) for name,path in sorted(catalog.items()) if name.startswith(('smooth_','rough_')) and name.split('_')[1] in ('3','5','7')]
    decisions=assess(evidence)
    payload=dict(precision_degrees=MARGIN,histories=evidence,decisions=decisions)
    Path(out).write_text(json.dumps(payload,indent=2,allow_nan=False))
    return payload
