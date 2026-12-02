"""Independent energy-difference, finite-state, native event and exact-clock checks."""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import numpy as np
from model import adapter, decode, inputs, labels, require
from simulate import trajectory


def finite_ring(folder):
    n, k = 8, .5
    initial = np.ones(n,dtype=int)
    cfg = inputs(folder/"generator_input", initial, math.tanh(2*k), 712, 4)
    tab = np.loadtxt(cfg.parent/"table.dat").reshape((3,)*4)
    state = np.array(list(itertools.product((1,-1), repeat=n)),dtype=np.int8)
    powers = 2**np.arange(n-1,-1,-1)
    def index(s):
        return int((s < 0) @ powers)
    bonds = (state*np.roll(state,-1,axis=1)).sum(axis=1)
    q = np.zeros((2**n,2**n))
    physical = np.zeros_like(q)
    local = {}
    stencil = np.loadtxt(cfg.parent/"stencil.dat",dtype=int)[:,1:]
    require(np.array_equal(stencil,[[-1,0,0],[1,0,0]]), "Spectator geometry")
    for row,s in enumerate(state):
        occ = labels(s)
        require(np.array_equal(decode(occ),s),"Decoder")
        eligible = 0
        for x,y in itertools.product(range(n),range(3)):
            a,b = occ[x,y],occ[x,(y+1)%3]
            if {a,b} != {0,1}:
                continue
            eligible += 1
            require(y == 0,"Inter-spin or padding swap")
            changed = occ.copy()
            changed[x,0], changed[x,1] = b,a
            to = index(decode(changed))
            require(to == row ^ int(powers[x]),"More than one logical spin changed")
            p = tab[a,b,occ[(x-1)%n,0],occ[(x+1)%n,0]]
            q[row,to] = p  # edge intensity 1 in alpha*t
            delta = -k*(int(bonds[to])-int(bonds[row]))
            physical[row,to] = 1/(1+math.exp(delta))
            key = tuple(map(int,(s[(x-1)%n],s[x],s[(x+1)%n])))
            local[key] = dict(triplet=list(key),delta_beta_H=delta,forward=float(p),
                              reverse=float(1-p),ratio=float(p/(1-p)),boltzmann=math.exp(-delta))
        require(eligible == n, "Eligible-edge count")
    for mat in (q,physical):
        np.fill_diagonal(mat,-mat.sum(axis=1))
    pi = np.exp(k*bonds)
    pi /= pi.sum()
    corr = float(pi @ bonds/n)
    v = math.tanh(k)
    residual = float(np.max(np.abs(q-physical)))
    imbalance = float(np.max(np.abs(pi[:,None]*q-(pi[:,None]*q).T)))
    require(residual < 1e-13 and imbalance < 1e-14 and len(local)==8, "Generator inconsistency")
    require(abs(corr-(v+v**(n-1))/(1+v**n)) < 1e-13,"Finite-ring correlation")
    c1 = np.array([sum(int(s[i])*int(s[(i+1)%n]) for i in range(n))/n for s in state])
    require(np.allclose(c1,bonds/n) and np.allclose(state.mean(axis=1),1-2*(state<0).sum(axis=1)/n),
            "Estimator identity")
    return dict(states=len(state),off_diagonal_transitions=n*len(state),local_rates=list(local.values()),
                max_generator_error=residual,max_pair_flux_error=imbalance,finite_ring_c1=corr)


def replay(worker, folder):
    n = 8
    seed = [61891,80,0]
    start = np.array([1,1,1,-1,1,-1,-1,-1])
    end = 65000
    gamma = math.tanh(1)
    a = folder/"split"
    b = folder/"unsplit"
    ticks = [0,0,1,1,2,3,7,9,13,22,400,2000,end]
    for path,t in [(a,ticks),(b,[0,end])]:
        trajectory(worker,path,start,gamma,np.arange(len(t)),seed,events=True,targets=t)
    require((a/"run/accepted_events.csv").read_bytes()==(b/"run/accepted_events.csv").read_bytes(),
            "Partition changed native event order")
    with np.load(a/"observations.npz") as f:
        frames,counts = f["spins"],f["counters"]
    require(np.all(counts[0]==counts[1]) and np.all(counts[2]==counts[3]), "Repeated target")
    with (a/"run/accepted_events.csv").open() as f:
        events=list(csv.DictReader(f))
    # Every unchanged attempted interval contributes exposure in its pre-event state.
    # Conditional flip probabilities come independently from the Hamiltonian.
    full = start.copy()
    last = 0
    exposure = np.zeros(8)
    variance = np.zeros(8)
    observed = np.zeros(8,dtype=int)
    def account(dt):
        e = -0.5*int(full@np.roll(full,1))
        probs = np.zeros(8)
        codes = []
        for i in range(n):
            new = full.copy()
            new[i] *= -1
            dh = -0.5*int(new@np.roll(new,1))-e
            trip = ((full[(i-1)%n]<0)*4+(full[i]<0)*2+int(full[(i+1)%n]<0))
            codes.append(trip)
            probs[trip] += 1/((3*n)*(1+math.exp(dh)))
        exposure[:] += dt*probs
        variance[:] += dt*probs*(1-probs)
        return codes
    j=0
    for target,frame,row in zip(ticks,frames,counts):
        while j<len(events) and int(events[j]["attempt"])<=target:
            event=events[j]
            attempt=int(event["attempt"])
            codes=account(attempt-last)
            x,slot=divmod(int(event["first_site"]),3)
            require(slot==0 and int(event["second_site"])==3*x+1 and attempt>last,"Invalid edge or order")
            before=tuple(map(int,(event["first_before"],event["second_before"])))
            after=tuple(map(int,(event["first_after"],event["second_after"])))
            require(before==(int(full[x]<0),int(full[x]>0)) and after==before[::-1],"Invalid exchange labels")
            observed[codes[x]]+=1
            full[x]*=-1
            last=attempt
            j+=1
        require(np.array_equal(full,frame) and int(row[2])==j,"Fixed-time event replay")
    account(end-last)
    z=(observed-exposure)/np.sqrt(variance)
    selected=int(counts[-1,1])
    zselect=(selected-end/3)/math.sqrt(end*(1/3)*(2/3))
    require(np.max(np.abs(z))<5 and abs(zselect)<5 and np.all(observed>0),"Native rate witness")
    return dict(attempts=end,selected=selected,flips=j,selection_z=zselect,split_event_identity=True,
                observed=observed.tolist(),expected=exposure.tolist(),z=z.tolist(),
                split_ticks=ticks,zero_interval_verified=True)


def handedness(worker,folder):
    # Purposely asymmetric diagnostic law distinguishes spectator order even though Glauber is symmetric.
    s0=np.array([1,1,1,-1,1,-1,-1,-1])
    n=len(s0)
    cfg=inputs(folder/"ordered_input",s0,.5,19861,200)
    values=[int({a,b}=={0,1} and l==0 and r==1)
            for a,b,l,r in itertools.product(range(3),repeat=4)]
    (cfg.parent/"table.dat").write_text("\n".join(map(str,values))+"\n")
    expected=set(np.flatnonzero((np.roll(s0,1)==1)&(np.roll(s0,-1)==-1)).tolist())
    found=set()
    with adapter(worker)(worker,cfg,folder/"ordered_run") as s:
        for i in range(1,1801):
            s.advance_to(i)
            change=np.flatnonzero(decode(s.read(range(3*n)))!=s0)
            if len(change):
                require(len(change)==1 and int(change[0]) in expected,"Incorrect spectator order")
                x=int(change[0])
                found.add(x)
                s.apply([(3*x,int(s0[x]<0)),(3*x+1,int(s0[x]>0))])
        s.validate()
    require(found==expected,"Incomplete ordered witness")
    return sorted(found)


def validate(worker,folder):
    folder=Path(folder)
    folder.mkdir(parents=True,exist_ok=False)
    results=dict(generator=finite_ring(folder),event_replay=replay(worker,folder),
                 asymmetric_spectator_sites=handedness(worker,folder))
    z=trajectory(worker,folder/"zero_T",np.ones(8,dtype=int),1.,[0,1,4,16],[61891,81,0],events=True)
    require(z["selected"]>0 and z["flips"]==0,"Zero-temperature aligned state")
    results["aligned_zero_T"]=z
    (folder/"validation.json").write_text(json.dumps(results,indent=2)+"\n")
    return results


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--worker",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    validate(a.worker.resolve(),a.out)
