"""Evaluate the ridge, cap, stationarity and fit sensitivities for every history."""
import csv
import json
from pathlib import Path
import numpy as np
from angles import cap,density,ridge

def write(path,rows):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)

def reduce(raw,out,stages=()):
    catalog=raw if isinstance(raw,dict) else {p.parent.name:p.parent for p in Path(raw).glob('*/result.json')}
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    decisions={}
    extended=[]
    for stage in stages:
        for d in stage['decisions']:
            decisions[d['rough'],d['attraction']]=d
        extended.extend(stage['histories'])
    evidence_by_name={}
    for history in extended:
        evidence_by_name.setdefault(history['name'],[]).extend(history['windows'])
    results=[];windows=[];sensitivity=[];geom=[];fits={}; images={};timing=[]
    for name,path in sorted(catalog.items()):
        f=Path(path)/'result.json'
        meta=json.loads(f.read_bytes())
        nx,ny,nz=meta['dims'];times=np.array(meta['times'])
        frames=np.fromfile(f.parent/'run/occupations.u8',np.uint8).reshape((-1,nx,ny,nz))
        quick=times[-1]<=300
        masks=[('initial',[0]),('middle',np.flatnonzero((times>=45000)&(times<=80000)) if not quick else [1,2]),
               ('old_late',np.flatnonzero((times>=85000)&(times<=120000)) if not quick else [-2,-1])]
        final_end=int(times[-1])
        if final_end>120000:
            masks.append(('late',np.flatnonzero(times>final_end-80000)))
        else:
            masks[-1]=('late',masks[-1][1])
        d0=[];centers=[]
        for frame in frames:
            d,x=density(frame,not meta['rough']);d0.append(d);centers.append(x)
        scores={}
        for label,idx in masks:
            prof=np.mean(np.array(d0)[idx],axis=0)
            fit=cap(prof)
            scores[label]=fit['angle'] if fit else None
            windows.append(dict(run=name,window=label,first=int(times[idx[0]]),end=int(times[idx[-1]]),angle=scores[label],radial_rms=fit['rms'] if fit else None,
                                n_points=len(fit['points']) if fit else 0))
            if label!='late':continue
            checks=[]
            for j in idx:
                state=ridge(frames[j]);geom.append(dict(run=name,mcs=times[j],center=centers[j],**state))
                checks.append(state['wrap_y'] and not state['wrap_x'] and state['clear_lid'] and state['wall_contact'] and state['xgap']>1)
            good=bool(all(checks) and fit and fit['rms']<1.2)
            for cut,plane,level in [(1,1.5,.5),(3,1.5,.5),(2,1.,.5),(2,2.,.5),(2,1.5,.45),(2,1.5,.55)]:
                alt=cap(prof,plane,cut,level)
                sensitivity.append(dict(run=name,exclusion=cut,wall_plane=plane,level=level,angle=alt['angle'] if alt else None))
            if fit: fits[name]=fit
            if quick or (meta['rep']==0 and meta['attr'] in (.3,.7,.9)):
                images[name+'_density']=prof
                images[name+'_frame']=frames[-1]
        for win in evidence_by_name.get(name,[]):
            if win['end']==final_end:continue
            windows.append(dict(run=name,window='extension',first=win['first'],end=win['end'],angle=win['angle'],
                                radial_rms=win['radial_rms'],n_points=None))
        timing.append(dict(run=name,**meta))
        gate=decisions.get((meta['rough'],meta['attr']),{}) if name.startswith(('smooth_','rough_')) else {}

        results.append(dict(run=name,rough=int(meta['rough']),attraction=meta['attr'],rep=meta['rep'],shape=meta['shape'],map_seed=meta['map_seed'],
            end=final_end,equilibrium=int(gate.get('equilibrium',False)),initial_angle=scores['initial'],middle_angle=scores['middle'],late_angle=scores['late'],valid=int(good),passed_frames=sum(checks),late_frames=len(checks),frames_sha256=meta['frames_sha256']))
    write(out/'results.csv',results);write(out/'window_fits.csv',windows);write(out/'sensitivity.csv',sensitivity);write(out/'geometry.csv',geom)
    (out/'fits.json').write_text(json.dumps(fits,separators=(',',':')))
    (out/'timing.json').write_text(json.dumps(timing,indent=2))
    np.savez_compressed(out/'specimens.npz',**images)

    if stages:
        (out/'equilibrium_checks.json').write_text(json.dumps(list(stages),indent=2,allow_nan=False))
        map_rows=[]
        for stage in stages:
            for d in stage['decisions']:
                for m in d['maps']:
                    c1,c2=m['change_ci']
                    ci=m['preparation_ci']
                    map_rows.append(dict(wall='rough' if d['rough'] else 'smooth',attraction=d['attraction'],mcs=d['end'],map=m['map'],
                        histories=m['histories'],geometry=int(m['geometry']),time_pass=int(m['temporal']),start_pass=int(m['preparation']),
                        max_history_span=m['max_history_span'],time1_low=c1 and c1[0],time1_high=c1 and c1[1],
                        time2_low=c2 and c2[0],time2_high=c2 and c2[1],previous_start_gap=m['previous_start_gap'],
                        final_start_gap=m['last_start_gap'],start_low=ci and ci[0],start_high=ci and ci[1]))
        write(out/'map_checks.csv',map_rows)
        group_rows=[]
        for rough in (False,True):
            for attr in (.3,.5,.7,.9):
                report=summarize(results,rough,attr)
                check=decisions.get((rough,attr),{})
                group_rows.append(dict(wall='rough' if rough else 'smooth',attraction=attr,
                    end=report['end'],late_geometry_valid=report['qualified'],paths=report['total'],independent_units=report['units'],
                    angle=report['angle'] if np.isfinite(report['angle']) else None,se=report['se'] if np.isfinite(report['se']) else None,
                    time_test=check.get('temporal'),preparation_test=check.get('preparation'),all_test_windows_geometry=check.get('geometry'),
                    status='Equilibrium supported at 3 degrees' if report['stable'] else 'No compact-cap estimate' if not report['units'] else 'Geometry-valid finite-time estimate'))
        write(out/'conditions.csv',group_rows)
        baseline=next(r for r in results if r['run']=='baseline')
        controls=[]
        for r in results:
            if r['run'] in ('baseline','higher','wider','longer','inventory'):
                controls.append(dict(run=r['run'],end=r['end'],middle_angle=r['middle_angle'],late_angle=r['late_angle'],
                    late_minus_matched_baseline=r['late_angle']-baseline['late_angle'] if r['late_angle'] and baseline['late_angle'] else None))
        write(out/'matched_controls.csv',controls)

def summarize(rows,rough,attr):
    sub=[r for r in rows if int(r['rough'])==rough and float(r['attraction'])==attr and (r['run'].startswith(('rough','smooth')))]
    qualified=[r for r in sub if int(r['valid'])]
    groups={}
    for s in qualified:
        key=s['map_seed'] if rough else s['run']
        groups.setdefault(key,[]).append(float(s['late_angle']))
    means=np.array([np.mean(v) for v in groups.values()])
    end=max((int(r['end']) for r in sub),default=0)
    # Rough-wall sampling units are complete independently drawn maps.
    if rough: means=np.array([np.mean(v) for v in groups.values() if len(v)==2])
    return dict(angle=np.mean(means) if len(means) else np.nan,
        se=np.std(means,ddof=1)/np.sqrt(len(means)) if len(means)>1 else np.nan,
        qualified=len(qualified),total=len(sub),units=len(means),end=end,
        stable=bool(sub) and all(int(r['equilibrium']) for r in sub))
