"""Resume an exact native batch checkpoint; assemble a single absolute observation series."""
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import time
import numpy as np
from wetting import check

def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def checkpoint_record(source, worker_info):
    rec=json.loads((source/'run/run.json').read_bytes())
    meta=json.loads((source/'result.json').read_bytes())
    t=meta['times'][-1]
    check(rec['clock']=='exact_mcs' and rec['status']=='completed' and rec['executable_sha256']==worker_info['sha256']
          and rec['worker']['case_bundle_sha256']==worker_info['case_bundle_sha256'],'Checkpoint source identity')
    entry,=rec['restarts']
    files=[source/'run'/f for f in entry['files']]
    check({f.name for f in files}=={f'{t:08d}'+e for e in ('.zip','.row','.attempt')},'Exact checkpoint members')
    check(all(f.stat().st_size>0 for f in files),'Empty exact checkpoint')
    return {f.name:digest(f) for f in files}

def resume(worker,source,out,extra,budget=600):
    begin=time.perf_counter()
    source=Path(source).resolve();out=Path(out).resolve()
    worker=Path(worker).resolve(strict=True)
    sys.path.insert(0,str(worker.parent/'nanokmc_io'))
    from nanokmc_case_run import identify_worker, native_environment
    binding={"resolved_configuration":{"run":{"profile":"off"}}}
    identify_worker(worker,binding)
    info=json.loads((source/'result.json').read_bytes())
    hashes=checkpoint_record(source,binding['worker'])
    t0=info['times'][-1]
    times=[t0,*extra]
    check(all(x<y for x,y in zip(times,times[1:])),'Strict continuation times')
    src=source/'run/native';result=out/'run';dest=result/'native'
    bits=dest/'output/bit';out.mkdir(parents=True,exist_ok=False);bits.mkdir(parents=True)
    for name in ('nanokmc.in','initial.u8','mask.dat','pairs.dat','shells.dat','site_energies.dat'):
        shutil.copyfile(src/name,dest/name)
    for name,h in hashes.items():
        shutil.copyfile(src/'output/bit'/name,bits/name)
        check(digest(bits/name)==h,'Copied checkpoint hash')
    saved=(bits/f'{t0:08d}.row').read_text().strip()
    fields=len(saved.rstrip(';').split(';'))
    check(int(saved.split(';')[0])==t0,'Checkpoint coordinate')
    (dest/'output/CalcData.csv').write_text(saved+'\n'+''.join(str(t)+';'+'0;'*(fields-1)+'\n' for t in extra))
    (dest/'observations.dat').write_text(''.join(f'{t} 1 1 0\n' for t in times))
    tick=time.perf_counter()
    with (dest/'console.log').open('xb') as log:
        proc=subprocess.run([str(worker),str(dest)],cwd=dest,env=native_environment(worker,dest),stdout=log,stderr=subprocess.STDOUT,timeout=budget)
    check(proc.returncode==0,(dest/'console.log').read_text(errors='replace')[-1000:])
    native_wall=time.perf_counter()-tick
    dims=info['dims'];n=int(np.prod(dims))
    old=np.fromfile(source/'run/occupations.u8',np.uint8).reshape((-1,*dims))
    suffix=np.fromfile(dest/'evaluation/occupations.u8',np.uint8).reshape((-1,*dims))
    check(len(suffix)==len(times) and np.array_equal(old[-1],suffix[0]),'Restored boundary frame')
    with (source/'run/observations.csv').open() as f: rows=list(csv.DictReader(f))
    with (dest/'evaluation/Benchmark.csv').open() as f: bench=list(csv.DictReader(f,delimiter=';'))
    check([int(r['CalcDataStep']) for r in bench]==times,'Resume observation schedule')
    selected=info['selected'];accepted=info['accepted']
    for i,(frame,b,t) in enumerate(zip(suffix,bench,times)):
        check(float(b['CommonMCSExact'])==t and np.array_equal(frame==2,old[0]==2) and (frame==1).sum()==info['inventory'],'Native continuation clock and inventory')
        active=sum(np.count_nonzero(((frame==1)&(np.roll(frame,1,k)==0))|((frame==0)&(np.roll(frame,1,k)==1))) for k in range(3))
        check(active==int(b['BondNumberInternal']),'Native eligible edges')
        if i==0: continue
        selected+=int(b['NJumpsRecord']);accepted+=int(b['NAcceptedRecord'])
        row=dict(rows[-1],observation_index=len(rows),target_mcs=t,actual_attempts=t*n,actual_mcs=float(t),
                 frame_offset_bytes=len(rows)*n,selected_proposals=selected,accepted_exchanges=accepted,eligible_edges=active,
                 unlike_edges=int(b['UnequalBondCount']),evolution_seconds=float(b['EvolutionWallSecondsCumulative']))
        if 'advance_seconds' in row:
            row['advance_seconds']=float(b['AdvanceWallSecondsCumulative'])
        rows.append(row)
    merged=np.concatenate([old,suffix[1:]]);merged.tofile(result/'occupations.u8')
    with (result/'observations.csv').open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=rows[0]);writer.writeheader();writer.writerows(rows)
    native=float(bench[-1]['EvolutionWallSecondsCumulative'])-info['native_evolution_s']
    check(native>=0,'Restored cumulative native timer')
    wall=time.perf_counter()-begin
    receipt=dict(source_mcs=t0,checkpoint_sha256=hashes,worker_sha256=digest(worker),helper_manifest=binding["worker"]["case_bundle_sha256"],
        suffix_mcs=extra[-1]-t0,suffix_original_attempts=(extra[-1]-t0)*n,suffix_selected=selected-info['selected'],
        suffix_accepted=accepted-info['accepted'],suffix_native_s=native,suffix_command_s=native_wall,suffix_wall_s=wall)
    (out/'continuation.json').write_text(json.dumps(receipt,indent=2))
    report=dict(info,times=info['times']+list(extra),attempts=extra[-1]*n,selected=selected,accepted=accepted,
        frames_sha256=digest(result/'occupations.u8'),native_evolution_s=info['native_evolution_s']+native,
        public_s=info['public_s']+native_wall,wall_s=info['wall_s']+wall,continuation=receipt)
    (out/'result.json').write_text(json.dumps(report,indent=2))
    print(out.name,'continued through',extra[-1],flush=True)
    return report
