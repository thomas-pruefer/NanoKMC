"""Small independent native and mathematical checks on ring topology, time and identities."""
import csv
import itertools
import json
from pathlib import Path
import numpy as np
from blocks import OFFSETS,cross_sums
from file_model import lift,prepare,protocol,require,setup


def tracked(worker,out,n,m,key,mcs):
    setup(worker)
    from nanokmc_case_run import run_case
    initial,_,seed=protocol(n,m,key,[0])
    cfg=prepare(out/"input",initial,seed,mcs,",particle_tracking=true,accepted_events=true")
    cfg.write_text(cfg.read_text().replace("at=[0]",f"at=[0,{mcs}],restart_at=[{mcs}]"))
    receipt=run_case(worker,cfg,out/"run")
    require(receipt["particle_tracking"] and receipt["accepted_event_tracking"],"Tracked configuration")
    with (out/"run/accepted_events.csv").open() as f:
        rows=list(csv.DictReader(f))
    return initial,seed,rows


def states_and_generator(n,m):
    states=[]
    for tracer in range(n):
        for bath in itertools.combinations([i for i in range(n) if i!=tracer],m-1):
            s=np.zeros(n,dtype=np.uint8)
            s[list(bath)]=1
            s[tracer]=2
            states.append(bytes(s))
    index={s:i for i,s in enumerate(states)}
    q=np.zeros((len(states),len(states)))
    edge=np.zeros_like(q)
    for i,packed in enumerate(states):
        s=np.frombuffer(packed,dtype=np.uint8)
        for u in np.flatnonzero(s):
            for v in [(u+1)%n,(u-1)%n]:
                if s[v]==0:
                    nxt=s.copy()
                    nxt[v],nxt[u]=s[u],0
                    q[i,index[bytes(nxt)]]+=.5
        for u in range(n):
            v=(u+1)%n
            if (s[u]==0)!=(s[v]==0):
                nxt=s.copy()
                nxt[u],nxt[v]=s[v],s[u]
                edge[i,index[bytes(nxt)]]+=1/n
    require(np.max(np.abs(q-n*.5*edge))<1e-14 and np.allclose(q,q.T),"Directed vs native kernel")
    np.fill_diagonal(q,-q.sum(axis=1))
    return states,index,q


def recorded_witness(worker,out):
    n,m=6,3
    states,index,q=states_and_generator(n,m)
    initial,seed,events=tracked(worker,out/"tracked",n,m,[20,0],9000)
    state=initial.copy()
    ids=np.arange(n)
    origin=np.flatnonzero(initial)
    physical=np.arange(n)
    dticks=np.zeros(len(states),dtype=int)
    transitions=np.zeros_like(q,dtype=int)
    last=0
    prev=origin.copy()
    wraps=[0,0]
    for j,e in enumerate(events,1):
        a,b,u,v,t=(int(e[k]) for k in ("first_site","second_site","first_before","second_before","attempt"))
        old=index[bytes(state)]
        require(b==(a+1)%n and state[a]==u and state[b]==v and ((u==0)!=(v==0))
                and t>last and int(e["sequence"])==j,"Invalid canonical hop")
        src,dest,step=(a,b,1) if u else (b,a,-1)
        particle=ids[src]
        physical[particle]+=step
        if initial[particle]==2 and abs(dest-src)>1:
            wraps[int(step>0)]+=1
        ids[a],ids[b]=ids[b],ids[a]
        state[a],state[b]=v,u
        current=physical[origin]
        require(np.array_equal(current%n,np.array([np.flatnonzero(ids==i)[0] for i in origin]))
                and np.all(np.diff(current)>0) and current[-1]<current[0]+n,"Cyclic order")
        prev=lift(state,prev,1)
        require(np.array_equal(prev,current),"Independent unwrapping")
        dticks[old]+=t-last
        transitions[old,index[bytes(state)]]+=1
        last=t
    dticks[index[bytes(state)]]+=n*9000-last
    allowed=q>0
    expectation=dticks[:,None]*np.maximum(q,0)/(n*.5)
    z=(transitions[allowed]-expectation[allowed])/np.sqrt(expectation[allowed]*(1-1/n))
    require(np.max(np.abs(z))<5.5 and np.all(transitions[allowed]>0) and min(wraps)>0,
            "Incomplete native generator or seam coverage")
    side=next((out/"tracked/run/native/output/bit").glob("*.attempt"))
    head=side.read_bytes().split(b"\n",4)
    native=np.frombuffer(head[4],dtype="<u4",offset=4*int(head[1].split()[3]))
    require(np.array_equal(native,ids),"Native checkpoint identity mismatch")
    # Other target partitions expose the same exact-attempt session state and event order.
    cfg=prepare(out/"split_input",initial,seed,9001,",accepted_events=true")
    splits=[0,0,1,1,3,7,8,11,101,541,6000,54000]
    with setup(worker)(worker,cfg,out/"split_run") as sess:
        for tick in splits:
            sess.advance_to(tick)
            ecount=int(np.searchsorted([int(e["attempt"]) for e in events],tick,side="right"))
            require(sess.stats()["accepted"]==ecount,"Observation boundary")
        sess.validate()
    require((out/"split_run/accepted_events.csv").read_bytes()==
            (out/"tracked/run/accepted_events.csv").read_bytes(),"Split exact clock or identity-tracking effect")
    return dict(states=len(states),channels=int(allowed.sum()),events=len(events),signed_tracer_seam_crossings=wraps,
                generator_max_abs_z=float(np.max(np.abs(z))),native_checkpoint_identical=True,partition=splits)


def controls(worker,out):
    # Independent finite-time reference from a complete continuous-time generator.
    n,m=6,3
    states,index,q=states_and_generator(n,m)
    initial,_,seed=protocol(n,m,[21,1],[0])
    lam,vec=np.linalg.eigh(q)
    duration=.8
    exact=((vec*np.exp(lam*duration))@vec.T)[index[bytes(initial)]]
    rng=np.random.default_rng(103404)
    reps=4000
    ticks=rng.poisson(n*.5*duration,reps)
    cfg=prepare(out/"fixed_input",initial,seed,int(ticks.sum()/n)+2)
    counts=np.zeros(len(states),dtype=int)
    t=0
    with setup(worker)(worker,cfg,out/"fixed_run") as s:
        for step in ticks:
            t+=int(step)
            s.advance_to(t)
            observed=np.array(s.read(range(n)),dtype=np.uint8)
            counts[index[bytes(observed)]]+=1
            if step==0:
                require(np.array_equal(initial,observed),"Empty Poisson interval")
            change=np.flatnonzero(initial!=observed)
            if len(change):
                s.apply([(int(i),int(initial[i])) for i in change])
        s.validate()
    good=reps*exact>=8
    maxz=max(abs(counts[good]-reps*exact[good])/np.sqrt(reps*exact[good]*(1-exact[good])))
    require(maxz<5,"Fixed-time propagator")
    from observe import acquire
    pos,c,meta=acquire(worker,out/"full_chain",8,8,[21,2],[0,.25,1,16])
    require(np.all(pos==pos[0]) and meta["hops"]==0 and meta["attempts"]>0,"Full chain motion")
    # Independent increments of a free, translation-invariant tracer walk.
    n=8
    times=np.array([0,.25,1,4,16,64])
    inc=np.random.default_rng(14025).poisson((n/2)*np.diff(times),size=(1536,5))
    at=np.cumsum(inc.ravel()).reshape(inc.shape)
    initial,_,events=tracked(worker,out/"free",n,1,[21,3],int(at[-1,-1]//n)+1)
    at_event=np.array([int(e["attempt"]) for e in events])
    ds=np.array([1 if int(e["first_before"])==2 else -1 for e in events])
    xx=np.r_[0,np.cumsum(ds)][np.searchsorted(at_event,at,side="right")]
    dx=xx-np.r_[0,xx[:-1,-1]][:,None]
    var=np.var(dx,axis=0,ddof=1)
    se=np.std((dx-dx.mean(axis=0))**2,axis=0,ddof=1)/np.sqrt(len(dx))
    require(np.all(np.abs(var-times[1:])<5*se),"Free diffusion variance")
    return dict(fixed_time=duration,replications=reps,zero_intervals=int((ticks==0).sum()),max_z=float(maxz),
                zero_hops_at_full_density=True,free_segments=len(dx),free_times=times[1:].tolist(),
                free_variance=var.tolist(),free_se=se.tolist())


def qualify(worker,out):
    out.mkdir(parents=True,exist_ok=False)
    report=recorded_witness(worker,out)
    report.update(controls(worker,out))
    # Direct, signed-offset loop checks the orientation of every FFT cross-product.
    positions=np.array([19,22,25,30,35])
    displacement=np.array([-2,1,-1,3,4])
    occ=set(positions%17)
    direct=np.array([[sum(int(d)**k for x,d in zip(positions,displacement) if (x+r)%17 in occ)
                      for r in OFFSETS] for k in range(4)])
    require(np.array_equal(direct,cross_sums(positions,displacement,17)),"Profile sign or weights")
    (out/"checks.json").write_text(json.dumps(report,indent=2)+"\n")
    return report


def check_estimators():
    """Direct central products with a nonzero sample mean check all three orders."""
    from analysis import statistics
    from file_model import TIMES
    x=np.array([-2,1,1,2,3,7,9],dtype=float)
    eta=np.array([1,0,1,1,0,0,1],dtype=float)
    z=x-x.mean()
    u=eta-eta.mean()
    target=[np.mean(u*z),np.mean(u*z*z),np.mean(u*z**3)-3*np.mean(u*z)*np.mean(z*z)]
    for shifted in (x,x+5):
        raw=np.array([sum(shifted**k) for k in range(5)])
        mixed=np.array([sum(eta*shifted**k) for k in range(4)])
        p=np.tile(raw,(1,len(TIMES),1))
        c=np.tile(mixed[None,None,:,None],(1,2,1,1))
        actual=statistics(p,c)["profiles"][0,0,:,0]
        require(np.allclose(actual,target,atol=1.e-11),"Centered mixed cumulants")
