"""Poisson deposition around native diffusion. No hopping events are generated here."""
import argparse
import csv
import ctypes
import os
from pathlib import Path
import time
import numpy as np
from surface import F,adapter,census,inputs,physical,require,sha,streams,write_json


def process_cpu(session):
    # The published measurements use GetProcessTimes on the live native child.
    if os.name!="nt":
        return None
    stamps=[ctypes.c_ulonglong() for _ in range(4)]
    if not ctypes.windll.kernel32.GetProcessTimes(ctypes.c_void_p(int(session._process._handle)),
                                                *(ctypes.byref(t) for t in stamps)):
        raise OSError("GetProcessTimes failed")
    return (stamps[2].value+stamps[3].value)*1e-7


def snapshot(session,n):
    return bytes(x for start in range(0,n,8192) for x in session.read(range(start,min(n,start+8192))))


def interval(arrivals,trials,n,D):
    dt=float(arrivals.exponential(1/(F*n)))
    return dt,int(trials.poisson(n*D*.5*dt))


def grow(worker,folder,L,r,key,*,save_path=False,physical_cap=5.,wall_cap=180.,morphology=False,
         trace=False):
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=False)
    n=L**2
    goal=((3 if morphology else 1)*n+9)//10
    D=r*F
    arrival,poisson,site,seed=streams(key)
    until=int(np.ceil(physical_cap*D))+100
    start=time.perf_counter()
    eps=np.exp(-.4/physical(r)[0]) if morphology or trace else None
    case=inputs(folder/"input",L,r,seed,until,eps_override=eps,events=trace)
    session_type=adapter(worker)
    timer=dict(advance_wall_s=0.,other_session_wall_s=0.,advance_child_cpu_s=0.,
               controller_loop_wall_s=0.,frame_analysis_s=0.)
    attempts=hits=blocked=0
    seconds=0.
    log=[]
    marks={max(1,(n+99)//100),max(1,(n+19)//20),goal} if save_path else {goal}
    if morphology:
        marks={(n+19)//20,(n+9)//10,(n+4)//5,goal}
    frames={}
    with session_type(worker,case,folder/"run",controller=dict(name="E05 Poisson incident flux",key=key,
                           native_seed=seed)) as s:
        setup=time.perf_counter()-start
        check_start=time.perf_counter()
        require(s.inventory()==[n,0],"Substrate did not start empty")
        s.validate()
        check_time=time.perf_counter()-check_start
        tloop=time.perf_counter()
        status="coverage"
        while hits<goal:
            if time.perf_counter()-tloop>wall_cap:
                status="wall_cap"
                break
            dt,k=interval(arrival,poisson,n,D)
            if seconds+dt>physical_cap or attempts+k>until*n:
                status="horizon_cap"
                break
            seconds+=dt
            attempts+=k
            candidate=int(site.integers(n))
            cpu=process_cpu(s)
            start_op=time.perf_counter()
            s.advance_to(attempts)
            timer["advance_wall_s"]+=time.perf_counter()-start_op
            if cpu is not None:
                timer["advance_child_cpu_s"]+=process_cpu(s)-cpu
            start_op=time.perf_counter()
            empty=s.read([candidate])[0]==0
            if empty:
                s.apply([(candidate,1)])
                hits+=1
                if hits in marks:
                    frames[hits]=snapshot(s,n)
            else:
                blocked+=1
            timer["other_session_wall_s"]+=time.perf_counter()-start_op
            log.append((seconds,attempts,candidate,int(empty)))
        elapsed=time.perf_counter()-tloop
        timer["controller_loop_wall_s"]=elapsed-timer["advance_wall_s"]-timer["other_session_wall_s"]
        check_start=time.perf_counter()
        s.validate()
        stats=s.stats()
        require(s.inventory()==[n-hits,hits] and stats["attempt"]==attempts,"Mass/clock mismatch")
        if hits not in frames:
            frames[hits]=snapshot(s,n)
        check_time+=time.perf_counter()-check_start
        tclose=time.perf_counter()
    closed=time.perf_counter()
    t=time.perf_counter()
    end=np.frombuffer(frames[hits],dtype=np.uint8).reshape(L,L)
    sizes=census(end)
    require(sum(sizes)==hits and np.array_equal(end.ravel(),np.fromfile(folder/"run"/"occupations.u8",dtype=np.uint8)[-n:]),
            "Terminal frame or component mismatch")
    timer["frame_analysis_s"]=time.perf_counter()-t
    with (folder/"arrivals.csv").open("w",newline="") as out:
        w=csv.writer(out,lineterminator="\n")
        w.writerow(("seconds","attempt","target_site","inserted"))
        w.writerows(log)
    np.savez_compressed(folder/"frames.npz",**{f"n{h}":np.frombuffer(v,dtype=np.uint8).reshape(L,L) for h,v in frames.items()})
    import json
    native=json.loads((folder/"run"/"run.json").read_bytes())
    require(native["evaluator"]=="regular_local_law" and native["clock"]=="exact_mcs"
            and native["worker"]["sha256"]==sha(worker),"Wrong worker, clock or dispatch")
    record=dict(L=L,R=r,EN_eV=.4 if morphology or trace else 1.,key=key,seed=seed,status=status,sites=n,target=goal,hits=hits,blocked=blocked,
        physical_s=seconds,native_attempts=attempts,accepted=stats["accepted"],selected=stats["selected"],
        monomers=sizes.count(1),islands=len(sizes)-sizes.count(1),sizes=sizes,
        timeline_sha256=sha(folder/"arrivals.csv"),frame_sha256=sha(folder/"run"/"occupations.u8"),
        table_sha256=sha(folder/"input"/"table.dat"),worker=native["worker"]["sha256"],setup_s=setup,checks_s=check_time,
        close_s=closed-tclose,acquisition_wall_s=closed-start,**timer)
    if os.name!="nt":
        record["advance_child_cpu_s"]=None
    write_json(folder/"receipt.json",record)
    return record


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--worker",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--L",type=int,required=True)
    p.add_argument("--R",type=int,required=True)
    p.add_argument("--key",type=int,required=True)
    a=p.parse_args()
    print(grow(a.worker.resolve(),a.out,a.L,a.R,a.key,save_path=True))
