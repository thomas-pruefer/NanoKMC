"""Serial measurement of the accepted FCC workload using the installed case adapter."""
import contextlib
import csv
import ctypes
import gzip
import hashlib
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
import time

HERE = Path(__file__).resolve().parent
SOLVERS = ('classical','generic','binary_nn','partial_filter','rate_category','exact_class')
CONDITIONS = ('A20_T050','A20_T100','A40_T050','A40_T100')
MODES = ('ordinary','off','summary','detailed')
SEED = 24681357
PROFILE_TARGETS = [0, 1000, 5000, 15000, 30000]

def check(ok, message):
    if not ok: raise ValueError(message)

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def load(path):
    return json.loads(path.read_bytes())

def save(path, record):
    with path.open('x',encoding='utf-8') as f: json.dump(record,f,indent=2,allow_nan=False)

def read_csv(path, delimiter=','):
    with path.open(newline='') as f: return list(csv.DictReader(f,delimiter=delimiter))

def topology():
    """Windows group 0, one affinity bit per logical CPU, one mask per physical core."""
    check(os.name=='nt' and ctypes.sizeof(ctypes.c_void_p)==8,'Windows x64 is required')
    kernel=ctypes.WinDLL('kernel32',use_last_error=True)
    mask=ctypes.c_size_t(); hardware=ctypes.c_size_t()
    check(kernel.GetProcessAffinityMask(ctypes.c_void_p(-1),ctypes.byref(mask),ctypes.byref(hardware)),'GetProcessAffinityMask')
    class Entry(ctypes.Structure):
        _fields_=[('mask',ctypes.c_size_t),('kind',ctypes.c_int),('union',ctypes.c_uint64*2)]
    size=ctypes.c_ulong(0)
    kernel.GetLogicalProcessorInformation(None,ctypes.byref(size))
    check(size.value and size.value%ctypes.sizeof(Entry)==0,'Processor topology record size')
    entries=(Entry*(size.value//ctypes.sizeof(Entry)))()
    check(kernel.GetLogicalProcessorInformation(entries,ctypes.byref(size)),'Processor topology')
    cores=[[i for i in range(64) if v.mask&(1<<i)] for v in entries if v.kind==0]
    return mask.value,cores

@contextlib.contextmanager
def inherited_mask(mask):
    kernel=ctypes.WinDLL('kernel32',use_last_error=True)
    old,_=topology()
    def assign(v):
        if not kernel.SetProcessAffinityMask(ctypes.c_void_p(-1),ctypes.c_size_t(v)):raise ctypes.WinError()
    assign(mask)
    try:yield
    finally:assign(old)

def identities(workers):
    result={}
    for role,worker in workers.items():
        files = {p.relative_to(worker.parent).as_posix(): sha(p)
                 for p in (worker.parent/'nanokmc_io').rglob('*')
                 if p.is_file() and '__pycache__' not in p.parts}
        info=json.loads(subprocess.check_output([str(worker),'--worker-info']))
        check(info['profiling']==(role=='instrumented') and info['public_case_protocol']==1,'Worker role')
        result[role]=dict(sha256=sha(worker),worker_info=info,files=files)
    check(result['ordinary']['worker_info']['case_bundle_sha256']==result['instrumented']['worker_info']['case_bundle_sha256'],'Bound helper identity')
    for key in ('version', 'compiler_policy'):
        check(result['ordinary']['worker_info'][key] == result['instrumented']['worker_info'][key], key)
    return result

def job(group,condition,solver,mode,block,targets,frames):
    return dict(group=group,condition=condition,solver=solver,mode=mode,block=block,targets=targets,frames=frames,
        id=f'{group}-{condition}-{solver}-{mode}-{block}')

def rotate(items,n):
    n%=len(items)
    return items[n:]+items[:n]

def schedule(kind):
    condition=CONDITIONS[0]
    if kind=='pilot':
        return [job('pilot',condition,'binary_nn','detailed',1,[0,100,1000,5000],True)]
    if kind=='quick':
        return [job('quick',condition,s,m,1,[0,50,300],True) for s in ('binary_nn','exact_class') for m in ('ordinary','detailed')]
    result=[job('warm',condition,'binary_nn',m,0,[0,200],False) for m in ('ordinary','detailed')]
    for b in range(3):
        for j,c in enumerate(rotate(CONDITIONS,b)):
            result.extend(job('A',c,s,'ordinary',b+1,[0,30000],False) for s in rotate(SOLVERS,b+2*j))
    for b in range(3):
        for j,s in enumerate(rotate(SOLVERS,b*2)):
            result.extend(job('C',condition,s,m,b+1,PROFILE_TARGETS,True) for m in rotate(MODES,j+b))
    # C block one's detailed row also supplies B at the prespecified cost condition.
    for j,c in enumerate(CONDITIONS[1:]):
        for s in rotate(SOLVERS,j+1):
            result.append(job('B',c,s,'detailed',1,PROFILE_TARGETS,True))
            result.append(job('check',c,s,'ordinary',1,PROFILE_TARGETS,True))
    return result

def build_input(parent,j):
    name=f"K5_{j['condition']}_{j['solver']}"
    dest=parent/'input';dest.mkdir()
    original=(HERE/'inputs'/(name+'.toml')).read_bytes()
    if j['group']=='A':data=original
    else:
        text=original.decode('utf-8-sig')
        lines=text.splitlines()
        for i,line in enumerate(lines):
            if line.startswith('run ='):
                line=line.replace('until = 30000',f"until = {j['targets'][-1]}")
                if j['mode'] in ('summary','detailed'):
                    line=line[:-2]+f', profile = "{j["mode"]}", profile_seed = {SEED} }}'
                lines[i]=line
            if line.startswith('observe ='):
                fields='["occupations"]' if j['frames'] else '[]'
                lines[i]=f'observe = {{ at = {j["targets"]}, fields = {fields} }}'
        data=('\n'.join(lines)+'\n').encode()
    (dest/'case.toml').write_bytes(data)
    sites=dest/'sites.csv'
    sites.write_bytes(gzip.decompress((HERE/'inputs'/(j['condition'].split('_')[0]+'.csv.gz')).read_bytes()))
    hist=load(HERE/'inputs/historical.json')[name]
    check(sha(sites)==hist['sites'] and hashlib.sha256(original).hexdigest()==hist['manifest'],'Frozen input identity')
    return dest/'case.toml',hist

def launch(out,j,workers,host):
    folder=out/j['id'];folder.mkdir()
    source,hist=build_input(folder,j)
    mode=j['mode'];role='ordinary' if mode=='ordinary' else 'instrumented'
    worker=workers[role]
    a,o=host['worker_cpu'],host['observer_cpu']
    mask=(1<<a)|(1<<o) if mode=='detailed' else 1<<a
    env=dict(os.environ,PYTHONDONTWRITEBYTECODE='1',NANOKMC_PROFILE_WORKER_CPU=str(a),NANOKMC_PROFILE_OBSERVER_CPU=str(o))
    dest=folder/'result'
    command=[sys.executable,'-B',str(worker.parent/'nanokmc_io/nanokmc_case_run.py'),'--exe',str(worker),str(source),'--output',str(dest)]
    with inherited_mask(mask),(folder/'console.log').open('xb') as f:
        start=time.perf_counter();started=time.time()
        ret=subprocess.run(command,stdout=f,stderr=subprocess.STDOUT,env=env,timeout=240)
        elapsed=time.perf_counter()-start
    check(ret.returncode==0,(j['id'],(folder/'console.log').read_text(errors='replace')[-1400:]))
    receipt=load(dest/'run.json')
    check(receipt['status']=='completed' and receipt['executable_sha256']==host['workers'][role]['sha256'],'Worker receipt')
    check(receipt['worker']['case_bundle_sha256']==host['workers'][role]['worker_info']['case_bundle_sha256'],'Helper receipt')
    obs=read_csv(dest/'observations.csv');bench=read_csv(dest/'native/evaluation/Benchmark.csv',';')
    check([int(r['target_mcs']) for r in obs]==j['targets'] and len(bench)==len(obs),'Observation schedule')
    check(all(float(r['actual_mcs'])>=float(r['target_mcs']) for r in obs),'Incomplete target')
    counts=[3277,13107] if j['condition'].startswith('A20') else [6554,9830]
    check(all([int(r['count_0']),int(r['count_1'])]==counts for r in obs),'Mass conservation')
    check(sha(dest/'native/initial.u8')==hist['initial'],'Saved start')
    numeric=[{k:v for k,v in row.items() if k not in ('TimeMsCumulative','EvolutionWallSecondsCumulative','AdvanceWallSecondsCumulative')} for row in bench]
    hashes=[]
    if j['frames']:
        data=(dest/'occupations.u8').read_bytes()
        check(len(data)==16384*len(obs),'Frame count')
        hashes=[hashlib.sha256(data[i:i+16384]).hexdigest() for i in range(0,len(data),16384)]
        check(hashes[0]==hist['initial'],'First frame')
    if mode in ('summary','detailed'):
        check(receipt['profile']['mode']==mode and receipt['profile']['base_observer_seed']==SEED,'Profile receipt')
        trace=dest/'native/evaluation/profile';segments=read_csv(trace/'segments.csv')
        check(len(segments)==len(obs)-1 and all(int(s['worker_cpu'])==a for s in segments),'Advancing CPU')
        if mode=='detailed':check(all(int(s['observer_cpu'])==o for s in segments),'Observer CPU')
    record=dict(**j,role=role,worker_sha256=receipt['executable_sha256'],input_sha256=sha(source),inherited_mask=mask,
        started_unix=started,end_to_end_s=elapsed,native_evolution_s=float(obs[-1]['evolution_seconds']),
        advance_s=float(obs[-1]['advance_seconds']),science=numeric,frames_sha256=hashes,run_sha256=sha(dest/'run.json'))
    save(folder/'measurement.json',record)
    print(j['id'],round(elapsed,3),'s',flush=True)
    return record

def campaign(kind,out,workers,cpu=2,observer=4):
    out=Path(out).resolve()
    out.mkdir(parents=True,exist_ok=False)
    mask,cores=topology()
    check(any(cpu in c for c in cores) and any(observer in c for c in cores) and not any(cpu in c and observer in c for c in cores)
          and all(mask & (1<<v) for v in (cpu,observer)),'Select two permitted logical CPUs on distinct physical cores')
    host=dict(windows=platform.platform(),processor=platform.processor(),python=platform.python_version(),cores=cores,
        permitted_mask=mask,worker_cpu=cpu,observer_cpu=observer,workers=identities(workers))
    save(out/'host.json',host)
    plan=schedule(kind);save(out/'plan.json',plan)
    for j in plan:
        try:launch(out,j,workers,host)
        except Exception as exc:
            save(out/j['id']/'failed.json',dict(reason=str(exc)));raise
    save(out/'complete.json',dict(completed=len(plan)))
