"""Offline validation, segment-weighted attribution and technical-repeat summaries."""
from collections import defaultdict
import csv
import importlib.util
import math
from pathlib import Path
from statistics import median
import numpy as np
from measure import HERE,CONDITIONS,SOLVERS,MODES,check,load,save,read_csv,sha,schedule

PHASES=('Selection','StructuralTest','EnergyAcceptance','Exchange','Affected','Refresh','AffectedRefresh','Other')
COUNTERS=('proposals','accepted','energy_evaluations','inactive_rejected','update_batches','rng_words','original_trials',
          'structural_tests','affected_items','incidence_visits','endpoint_incidences','exterior_bonds_tested',
          'active_insertions','active_removals','cache_updates','reclassifications')
def emit(path,rows):
    if not rows:return
    with path.open('x',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)

def progress_trace(trace,seg):
    """Keep actual crossing counts and gaps. Compare both trace endpoints to segment rows."""
    by={int(s['segment']):s for s in seg}
    checks={k:dict(crossings=0,skipped_integer_crossings=0) for k in by}
    previous={};ended=set()
    with (trace/'progress.csv').open() as f:
        for r in csv.DictReader(f):
            k=int(r['segment']);s=by[k];kind=r['kind'];x=float(r['mcs']);ns=int(r['timestamp_ns'])
            check(k not in ended and int(s['start_ns'])<=ns<=int(s['end_ns']),'Progress timestamp')
            if kind=='begin':
                check(k not in previous and x==float(s['start_mcs']),'Progress begin')
            else:
                x0,t0=previous[k];check(x>=x0 and ns>=t0,'Progress order')
                if kind=='cross':
                    checks[k]['crossings']+=1
                    checks[k]['skipped_integer_crossings']+=max(0,math.floor(x)-math.floor(x0)-1)
                else:
                    check(kind=='end' and x==float(s['end_mcs']) and all(r[c]==s[c] for c in COUNTERS),'Progress end/counts')
                    ended.add(k)
            previous[k]=x,ns
    check(ended==set(by),'Incomplete progress records')
    return checks

def validated_profile(path,record,host,estimator,detail):
    rec=load(path/'run.json');trace=path/'native/evaluation/profile'
    expected=['segments','boundaries']+(['samples','progress'] if detail else [])
    files=[f'native/evaluation/profile/{n}.csv' for n in expected]
    check(rec['status']=='completed' and rec['profile']['mode']==record['mode']
          and set(files)==set(rec['profile']['files']),'Trace identity')
    seg=read_csv(trace/'segments.csv')
    check(len(seg)+1==len(record['targets']),'Segment count')
    coverage=progress_trace(trace,seg) if detail else {}
    obs=read_csv(path/'observations.csv')
    for i,s in enumerate(seg):
        check(int(s['segment'])==i+1 and int(s['worker_cpu'])==host['worker_cpu'],'Segment/worker')
        if detail:check(int(s['observer_cpu'])==host['observer_cpu'] and int(s['observer_seed'])==(rec['profile']['base_observer_seed']^record['targets'][i+1]),'Observer CPU / seed')
        for field,index in [('start_mcs',i),('end_mcs',i+1)]:
            check(math.isclose(float(s[field]),float(obs[index]['actual_mcs']),abs_tol=1e-8,rel_tol=0),'Progress scalar')
        for key,field in [('proposals','NJumpsRecord'),('accepted','NAcceptedRecord'),('energy_evaluations','ProbabilityEvaluationCountRecord'),('inactive_rejected','InactiveRejectedCountRecord'),('update_batches','ActiveTableUpdatesRecord')]:
            check(int(s[key])==int(record['science'][i+1][field]),(record['id'],key,'observation counts'))
        check((s['original_trials']!='')==(record['solver']=='classical'),'Original trials availability')
        if record['solver']=='binary_nn':
            for field,multiple in [('endpoint_incidences',24),('exterior_bonds_tested',22),('cache_updates',16)]:
                check(int(s[field])==int(s['accepted'])*multiple,field)
        check(math.isclose((int(s['end_ns'])-int(s['start_ns']))/1e9,float(s['active_seconds']),abs_tol=2e-8),'Segment time unit')
    bounds=read_csv(trace/'boundaries.csv')
    check(all(abs(float(r['wall_seconds'])-float(r['synchronization_seconds'])-float(r['exclusive_seconds']))<2e-8 for r in bounds),'Nested boundary time')
    est=estimator.read_run(path) if detail else None
    if detail:
        check(math.isclose(est['active_seconds'],record['advance_s'],abs_tol=2e-6),'Advancement reconciliation')
    return seg,coverage,est,bounds

def reduce(runs,out,instrumented,kind,check_reference=False):
    out.mkdir(parents=True,exist_ok=False)
    plan=load(runs/'plan.json');host=load(runs/'host.json')
    check(plan==schedule(kind) and load(runs/'complete.json')['completed']==len(plan),'Incomplete cohort')
    sdk=instrumented.parent/'nanokmc_io/nanokmc_profile_estimate.py'
    check(sha(sdk)==host['workers']['instrumented']['files']['nanokmc_io/nanokmc_profile_estimate.py'],'Estimator identity')
    spec=importlib.util.spec_from_file_location('accepted_estimator',sdk)
    estimator=importlib.util.module_from_spec(spec);spec.loader.exec_module(estimator)
    refs=load(HERE/'inputs/historical.json')
    frames={};signature={};counts_by_cell={};seen=set();history_matches=[]
    scientific=[];work=[];boundary_rows=[];individual=[];stages=[];phases=[];aggregate=[];coverage=[];links=[]
    for j in plan:
        folder=runs/j['id'];path=folder/'result';r=load(folder/'measurement.json');rec=load(path/'run.json')
        key=(j['condition'],j['solver'])
        check(j['id'] not in seen and all(r[k]==v for k,v in j.items()) and sha(path/'run.json')==r['run_sha256'] and rec['status']=='completed','Run receipt')
        check(sha(folder/'input/case.toml')==r['input_sha256'],'Input receipt')
        seen.add(j['id'])
        bench=read_csv(path/'native/evaluation/Benchmark.csv',';')
        score=[{k:v for k,v in row.items() if k not in ('TimeMsCumulative','EvolutionWallSecondsCumulative','AdvanceWallSecondsCumulative')} for row in bench]
        check(score==r['science'],'Recorded scientific scalars')
        file=path/'occupations.u8'
        fr=[]
        if j['frames']:
            raw=file.read_bytes()
            import hashlib
            check(len(raw)==16384*len(score),'Native frame count')
            fr=[hashlib.sha256(raw[i:i+16384]).hexdigest() for i in range(0,len(raw),16384)]
        check(fr==r['frames_sha256'],'Frame identity')
        fkey=(key,tuple(j['targets']),j['frames'])
        check(signature.setdefault(fkey,(score,fr))==(score,fr),'Same-method scientific replay')
        ref=refs['K5_'+'_'.join(key)]
        if check_reference and j['group']=='A':check(score==ref['bench'],'Sparse historical reference')
        profile=j['mode'] in ('summary','detailed')
        explanation=(kind=='quick' and j['mode']=='detailed') or j['group']=='B' or (j['group']=='C' and j['mode']=='detailed' and j['block']==1)
        if j['group']!='warm':
            scientific.append(dict(id=j['id'],condition=key[0],solver=key[1],targets=j['targets'],scalar_rows=score,frame_sha256=fr))
        if profile and j['group']!='warm':
            seg,progress,est,bounds=validated_profile(path,r,host,estimator,j['mode']=='detailed')
            boundary_rows.extend(dict(id=j['id'],**b) for b in bounds)
            sig=[{c:s[c] for c in COUNTERS} for s in seg]
            check(counts_by_cell.setdefault(fkey,sig)==sig,'Matched enabled counters/RNG words')
            if explanation:
                prefix=dict(id=j['id'],condition=key[0],solver=key[1])
                for i,(s,piece) in enumerate(zip(seg,est['segments'])):
                    k=int(s['segment'])
                    head=dict(**prefix,segment=k,start_target=j['targets'][i],end_target=j['targets'][i+1],start_mcs=float(s['start_mcs']),end_mcs=float(s['end_mcs']))
                    stages.append(dict(**head,active_seconds=float(s['active_seconds']),hits=int(s['sample_count']),max_gap_us=float(s['max_gap_us']),
                        end_unlike=int(score[i+1]['UnequalBondCount']),**progress[k],**{c:int(s[c]) if s[c]!='' else None for c in COUNTERS}))
                    for phase in PHASES:
                        phases.append(dict(**head,phase=phase,hits=piece['histogram'].get(phase,0),seconds=piece['attributed_seconds'].get(phase),
                            applicable=est['phases'][phase]['status']!='absent_or_folded'))
                    check(math.isclose(sum(piece['attributed_seconds'].values())+(0 if piece['hits'] else piece['seconds']),piece['seconds'],abs_tol=1e-10),'Segment partition')
                totals={c:sum(int(s[c]) for s in seg) if all(s[c]!='' for s in seg) else None for c in COUNTERS}
                work.append(dict(**prefix,reached_mcs=float(seg[-1]['end_mcs']),**totals))
                for phase in PHASES:
                    p=est['phases'][phase]
                    aggregate.append(dict(**prefix,phase=phase,status=p['status'],hits=p['hits'],seconds=None if p['status']=='absent_or_folded' else p['observed_segment_estimate_s'],supported_seconds=p['supported_seconds']))
                coverage.append(dict(**prefix,active_s=est['active_seconds'],unallocated_s=est['unallocated_seconds'],
                    hits=sum(p['hits'] for p in est['segments']),empty_segments=sum(p['hits']==0 for p in est['segments']),
                    min_segment_hits=min(p['hits'] for p in est['segments']),max_gap_us=max(float(s['max_gap_us']) for s in seg)))
                if j['solver']=='binary_nn' and key[0]==CONDITIONS[0]:
                    frames['labels']=np.frombuffer(raw,np.uint8).reshape((-1,16384)).copy()
                    frames['targets']=j['targets']
                if kind=='full':history_matches.append(dict(**prefix,initial=fr[0]==ref['initial'],terminal=fr[-1]==ref['terminal'],terminal_sha256=fr[-1]))
        scalar=read_csv(path/'observations.csv')[-1]
        selected=sum(int(b['NJumpsRecord']) for b in score[1:])
        if 'selected_proposals' in scalar:check(selected==int(scalar['selected_proposals']),'Selected proposal totals')
        individual.append(dict(id=j['id'],group=j['group'],condition=key[0],solver=key[1],mode=j['mode'],block=j['block'],
            native_s=r['native_evolution_s'],end_to_end_s=r['end_to_end_s'],advance_s=r['advance_s'],reached_mcs=scalar['actual_mcs'],
            selected=selected,accepted=scalar['accepted_exchanges'],end_unlike=scalar['unlike_edges'],
            final_frame_sha256=fr[-1] if fr else '',receipt_sha256=r['run_sha256'],input_sha256=r['input_sha256']))
        files=[path/'run.json',path/'observations.csv',path/'native/evaluation/Benchmark.csv',folder/'measurement.json',folder/'input/case.toml']
        if fr:files.append(file)
        if profile:files.extend(path/f for f in rec['profile']['files'])
        links.append(dict(id=j['id'],files={f.relative_to(folder).as_posix():sha(f) for f in files}))
    emit(out/'runs.csv',individual);emit(out/'segments.csv',stages);emit(out/'segment_phases.csv',phases)
    emit(out/'work_totals.csv',work);emit(out/'boundaries.csv',boundary_rows)
    import hashlib,json
    science_hash=hashlib.sha256(json.dumps(scientific,sort_keys=True,separators=(',',':')).encode()).hexdigest()
    save(out/'scientific_identity.json',dict(encoding='Sorted compact JSON of ordered job identity, targets, non-timing native rows and frame SHA-256; excludes warm-ups',sha256=science_hash))
    if check_reference and kind=='full' and (HERE/'reference/scientific_identity.json').is_file():
        check(science_hash==load(HERE/'reference/scientific_identity.json')['sha256'],'Scientific cohort differs from E10 reference')
    emit(out/'phases.csv',aggregate);emit(out/'coverage.csv',coverage)
    np.savez_compressed(out/'specimen.npz',**frames)
    save(out/'evidence_index.json',links)
    if kind=='full':
        production=[];cost=[]
        for cond in CONDITIONS:
            for solver in SOLVERS:
                group=[r for r in individual if r['group']=='A' and (r['condition'],r['solver'])==(cond,solver)]
                check(len(group)==3,'Technical repeat count')
                row=dict(condition=cond,solver=solver)
                for f in ('native_s','end_to_end_s'):
                    vals=[r[f] for r in group]
                    row.update({f+'_median':median(vals),f+'_min':min(vals),f+'_max':max(vals)})
                production.append(row)
        for solver in SOLVERS:
            for b in (1,2,3):
                g={r['mode']:r for r in individual if r['group']=='C' and r['solver']==solver and r['block']==b}
                check(set(g)==set(MODES),'Incomplete matched block')
                for mode,den in [('off','ordinary'),('summary','ordinary'),('detailed','ordinary'),('summary','off'),('detailed','off'),('detailed','summary')]:
                    cost.append(dict(solver=solver,block=b,numerator=mode,denominator=den,
                         native_ratio=g[mode]['native_s']/g[den]['native_s'],end_to_end_ratio=g[mode]['end_to_end_s']/g[den]['end_to_end_s']))
        emit(out/'production.csv',production);emit(out/'matched_cost.csv',cost)
        sums=[]
        for solver,numer,den in sorted({(x['solver'],x['numerator'],x['denominator']) for x in cost}):
            blocks=[x for x in cost if (x['solver'],x['numerator'],x['denominator'])==(solver,numer,den)]
            row=dict(solver=solver,numerator=numer,denominator=den,blocks=len(blocks))
            for field in ('native_ratio','end_to_end_ratio'):
                values=[v[field] for v in blocks]
                row.update({field+'_median':median(values),field+'_min':min(values),field+'_max':max(values)})
            sums.append(row)
        emit(out/'cost_summary.csv',sums)
        check(len(history_matches)==24 and len(coverage)==24,'Six variants times four conditions')
        emit(out/'historical_endpoints.csv',history_matches)
    save(out/'verification.json',dict(mode=kind,completed=len(plan),explanatory_profiles=len(coverage),scientific_groups=len(signature),
         compared_same_protocol=True,enabled_counters_equal=True,checked_progress_and_phase_time=True,host=host))
