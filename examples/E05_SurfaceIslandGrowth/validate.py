"""Independent finite-state and native controls for the deposition/diffusion coupling."""
import csv
from collections import Counter
import itertools
from pathlib import Path
import time
import numpy as np
from controller import interval,snapshot
from surface import DIR,F,GRID,adapter,census,inputs,physical,represented,require,slots,streams,table,write_json


def near(site,L):
    x,y=divmod(site,L)
    return {(x*L+(y+1)%L),(x*L+(y-1)%L),((x+1)%L)*L+y,((x-1)%L)*L+y}


def energy(mask,L):
    return -sum(len(near(i,L)&mask) for i in mask)//2


def independently_count(mask,L):
    groups=[{site} for site in mask]
    while True:
        before=len(groups)
        for k,g in enumerate(groups):
            touch=set().union(*(near(i,L) for i in g))
            for j in range(len(groups)-1,k,-1):
                if groups[j]&touch:
                    g.update(groups.pop(j))
        if before==len(groups):
            return sorted(map(len,groups))


def law_tests():
    labels=table(.5)
    tested=0
    for direction in DIR[:2]:
        L=6
        first=0
        second=(direction[0]*L+direction[1])
        ids=[(x%L)*L+y%L for x,y in slots(*direction)]
        for idx,bits in enumerate(itertools.product((0,1),repeat=8)):
            occupied={i for i,b in zip([first,second]+ids,bits) if b}
            if bits[0]==bits[1]:
                require(labels[idx]==0,"Equal endpoints")
                continue
            src,dst=(first,second) if bits[0] else (second,first)
            new=occupied-{src}|{dst}
            m=len(near(src,L)&occupied)
            back=len(near(dst,L)&new)
            require(labels[idx]==.5**m and .5**(m-back)==.5**(energy(new,L)-energy(occupied,L)),
                    "Departure count, orientation or Hamiltonian")
            tested+=1
    for L,mask in [(5,{0,4,20,12}),(5,set(range(5))),(6,{0,1,7,18,24,30})]:
        f=np.zeros(L*L,dtype='u1')
        f[list(mask)]=1
        require(census(f.reshape(L,L))==independently_count(mask,L),"Periodic component fixture")
    return tested


def setup(worker,out,name,L,initial=(),events=False):
    a=adapter(worker)
    path=inputs(out/name/"input",L,1e6,77005,500000,eps_override=.5,initial=initial,events=events)
    return a(worker,path,out/name/"run",controller=dict(name=name))


def reset(s,current,desired):
    edits=[(int(i),int(i in desired)) for i in sorted(current^desired)]
    if edits:
        s.apply(edits)


def generator():
    # Up to the FIRST incident arrival, exactly two particles can move on 16 sites.
    # Enumerate the generator using directed particle moves, independently of native edges.
    L=4
    states=list(itertools.combinations(range(16),2))
    index={pair:i for i,pair in enumerate(states)}
    q=np.zeros((120,120))
    D=1.6
    for i,pair in enumerate(states):
        occupied=set(pair)
        for src in pair:
            for dst in near(src,L)-occupied:
                nxt=tuple(sorted(occupied-{src}|{dst}))
                q[i,index[nxt]]+=D/4*.5**len(near(src,L)&occupied)
        q[i,i]=-q[i].sum()
    incident=16*F
    start=np.zeros(120)
    start[index[(0,1)]]=1
    # Integrate exp(Qt) against the exponential interarrival density.
    before=np.linalg.solve((np.eye(120)-q/incident).T,start)
    require(min(before)>0 and abs(sum(before)-1)<1e-12,"Invalid first-arrival solution")
    post=Counter()
    for pair,p in zip(states,before):
        for target in range(16):
            post[tuple(sorted(set(pair)|{target}))]+=p/16
    return post


def combined(worker,out):
    expected=generator()
    times,poiss,targets,_=streams(55001)
    observed=Counter()
    reps=5000
    tick=0
    with setup(worker,out,"generator",4,initial=(0,1)) as s:
        coords=s.coordinates(range(16))
        require(coords==[(x,y,0) for x in range(4) for y in range(4)],"Coordinates")
        for _ in range(reps):
            dt,k=interval(times,poiss,16,1.6)
            tick+=k
            s.advance_to(tick)
            target=int(targets.integers(16))
            if s.read([target])[0]==0:
                s.apply([(target,1)])
            state=tuple(np.flatnonzero(s.read(range(16))).tolist())
            observed[state]+=1
            reset(s,set(state),{0,1})
        s.validate()
    # Use a fixed-bin grouping to retain rare states without unstable Pearson cells.
    bins=np.zeros(32)
    counts=np.zeros(32)
    for state,p in expected.items():
        cell=(sum((i+1)**2 for i in state)+7*len(state))%32
        bins[cell]+=p
        counts[cell]+=observed[state]
    possible=bins>0
    require(not np.any(counts[~possible]),"Observed an impossible output state")
    bins,counts=bins[possible],counts[possible]
    chi=float(np.sum((counts-reps*bins)**2/(reps*bins)))
    rng=np.random.default_rng(55002)
    null=rng.multinomial(reps,bins,size=4000)
    nullstat=(((null-reps*bins)**2)/(reps*bins)).sum(axis=1)
    pval=(1+int(np.sum(nullstat>=chi)))/4001
    blocked=sum(count for state,count in observed.items() if len(state)==2)
    require(pval>.001 and abs(blocked/reps-.125)<.025,"First arrival law failed")
    return dict(reps=reps,states=len(expected),bins=len(bins),chi_squared=chi,multinomial_p=pval,
                blocked=blocked,expected_blocked_fraction=.125,physical_D=1.6)


def adsorption(worker,out):
    L=6
    n=L**2
    reps=450
    horizon=3.
    a,b,c,_=streams(55003)
    counts=[]
    with setup(worker,out,"adsorption",L) as s:
        for _ in range(reps):
            t=0.
            while True:
                dt,k=interval(a,b,n,0)
                t+=dt
                if t>horizon:
                    break
                site=int(c.integers(n))
                if not s.read([site])[0]:
                    s.apply([(site,1)])
            state=set(np.flatnonzero(s.read(range(n))).tolist())
            counts.append(len(state))
            reset(s,state,set())
        s.validate()
        require(s.stats()["attempt"]==0 and s.stats()["accepted"]==0,"Deposition-only diffusion")
    p=-np.expm1(-F*horizon)
    mean=float(np.mean(counts))
    var=float(np.var(counts,ddof=1))
    require(abs(mean-n*p)<5*np.sqrt(n*p*(1-p)/reps) and abs(var/(n*p*(1-p))-1)<.25,"Binomial deposition")
    return dict(reps=reps,time_s=horizon,mean_count=mean,expected=n*p,variance=var,
                expected_variance=n*p*(1-p),counts=counts)


def free_walk(worker,out):
    L=8
    n=L**2
    _,poiss,_,_=streams(55004)
    boundaries=[]
    blocks=600
    tick=0
    with setup(worker,out,"free",L,initial=(0,),events=True) as s:
        for _ in range(blocks):
            tick+=int(poiss.poisson(n*32/2))
            s.advance_to(tick)
            boundaries.append(tick)
        s.validate()
    rows=list(csv.DictReader((out/"free"/"run"/"accepted_events.csv").open()))
    steps=np.zeros((blocks,2),dtype=int)
    last=0
    for row in rows:
        a,b=int(row["first_site"]),int(row["second_site"])
        src,dst=(a,b) if row["first_before"]=="1" else (b,a)
        require(src==last and dst in near(src,L),"Particle identity or topology")
        delta=(np.array(divmod(dst,L))-divmod(src,L)+L//2)%L-L//2
        steps[np.searchsorted(boundaries,int(row["attempt"]))]+=delta
        last=dst
    msd=float(np.mean(np.sum(steps**2,axis=1)))
    require(abs(msd-32)<6*32/np.sqrt(blocks) and abs(len(rows)-32*blocks)<6*np.sqrt(32*blocks),
            "Free-tracer clock or MSD")
    return dict(blocks=blocks,D_times_interval=32,msd=msd,hops=len(rows),hops_per_block=len(rows)/blocks)


def pending(worker,out):
    L=12
    n=L*L
    dense={i for i in range(n) if sum(divmod(i,L))%2==0}
    zero={0}
    with setup(worker,out,"edits",L,initial=(0,)) as s:
        tick=0
        checked=0
        for _ in range(160):
            old=s.stats()
            tick+=1
            s.advance_to(tick)
            now=s.stats()
            current=set(np.flatnonzero(s.read(range(n))).tolist())
            reset(s,current,dense)
            require(s.stats()["eligible"]==2*n and s.inventory()==[n//2,n//2],"Edit eligibility")
            s.validate()
            tick+=1
            s.advance_to(tick)
            require(s.stats()["selected"]==now["selected"]+1,"Stale pending wait after edit")
            checked+=int(now["selected"]==old["selected"])
            current=set(np.flatnonzero(s.read(range(n))).tolist())
            reset(s,current,zero)
            require(s.stats()["eligible"]==4,"Isolated incident edge count")
        s.validate()
        # Measure a round trip with the actual 'advance' verb and zero native work.
        from nanokmc_session import Session
        start=time.perf_counter()
        for _ in range(1000):
            Session.advance_to(s,tick)
        ipc=(time.perf_counter()-start)/1000
    return dict(edits_tested=160,skipped_then_edited=checked,empty_advance_roundtrip_s=ipc)


def validate(worker,out):
    out.mkdir(parents=True,exist_ok=False)
    report=dict(ordered_witnesses=law_tests(),generator=combined(worker,out),
                deposition=adsorption(worker,out),diffusion=free_walk(worker,out),edits=pending(worker,out))
    write_json(out/"validation.json",report)
    return report


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--worker",type=Path,required=True)
    a=p.parse_args()
    validate(a.worker.resolve(),a.out)
