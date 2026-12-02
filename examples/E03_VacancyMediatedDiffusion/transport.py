"""Reconstruct persistent-identity displacements from NanoKMC's accepted exchanges."""
import csv
import json
from pathlib import Path

import numpy as np


def check(ok, message):
    if not ok:
        raise ValueError(message)


def coordinates(c):
    side = 2*c
    return np.array([(x,y,z) for x in range(side) for y in range(side)
                     for z in range((x+y)%2,side,2)], dtype=int)


def replay(folder, spec, verify_rates=False):
    n = 4*spec["cells"]**3
    box = 2*spec["cells"]
    coords = coordinates(spec["cells"])
    frames = np.fromfile(folder/"occupations.u8",dtype=np.uint8).reshape(-1,n)
    labels = frames[0]
    with (folder/"observations.csv").open(newline="", encoding="utf-8-sig") as file:
        observations = list(csv.DictReader(file))
    meta = json.loads((folder/"run.json").read_bytes())
    check(meta["particle_tracking"] and meta["accepted_event_tracking"] and meta["clock"]=="exact_mcs"
          and meta["variation"]=="generic" and meta["seed"]==spec["seed"] and meta["status"]=="completed"
          and meta["worker"]["sha256"]==meta["executable_sha256"],
          "Unexpected worker identity, completion or execution mode")
    events = np.loadtxt(folder/"accepted_events.csv",delimiter=",",skiprows=1,ndmin=2)
    seq,attempt,first,second,before1,before2,after1,after2 = events[:,[0,1,3,4,5,6,7,8]].astype(np.int64).T
    check(np.array_equal(seq,np.arange(1,len(seq)+1)) and np.all(np.diff(attempt)>0)
          and np.allclose(events[:,2],attempt/n,rtol=1e-12,atol=1.e-9),"Wrong accepted-trial coordinates")
    check(np.all((before1==2)^(before2==2)) and np.array_equal(after1,before2)
          and np.array_equal(after2,before1),"Exchange outside A–V/B–V mask")
    # Atom's old site and vacancy's old site. Each row moves the atom by +delta.
    i = np.where(before1==2,second,first)
    j = np.where(before1==2,first,second)
    dif = coords[j]-coords[i]
    delta = (dif+box//2)%box-box//2
    check(np.all(np.sum(delta**2,axis=1)==2),"Exchange is not an FCC nearest-neighbour hop")
    sites = list(range(n))
    atom = np.empty(len(i),dtype=int)
    vacancy = np.empty(len(i),dtype=int)
    stops = [int(o["accepted_exchanges"]) for o in observations]
    check(len(frames)==len(stops) and stops[-1]==len(events),"Observation/event length mismatch")
    check(list(np.bincount(labels,minlength=3))==[n-spec["B"]-spec["V"],spec["B"],spec["V"]],"Initial counts")
    dwell = np.diff(np.r_[0,attempt,spec["mcs"]*n])
    expected = np.zeros(2)
    cond_b = cond_var = 0.
    if verify_rates:
        # Independent periodic graph, built by Euclidean distance; enumerate every active edge.
        graph = []
        for r in coords:
            d=(coords-r+box//2)%box-box//2
            graph.append(np.flatnonzero(np.sum(d*d,axis=1)==2).tolist())
        check(all(len(nn)==12 for nn in graph),"FCC coordination")
        vacancy_sites=set(np.flatnonzero(labels==2))
        live=labels.copy()
        def weighted_edges():
            counts=np.bincount(live[[site for v in vacancy_sites for site in graph[v]]],minlength=3)[:2]
            return counts*np.array([1/spec["ratio"] if spec["B"] else 1,1.0])
    for k,(begin,end) in enumerate(zip([0]+stops,stops)):
        for row in range(begin,end):
            u,v=i[row],j[row]
            if verify_rates:
                w=weighted_edges()
                expected += dwell[row]*w/(6*n)
                pb=w[1]/sum(w)
                cond_b+=pb
                cond_var+=pb*(1-pb)
                vacancy_sites.remove(v)
                vacancy_sites.add(u)
                live[u],live[v]=int(live[v]),int(live[u])
            atom[row],vacancy[row]=sites[u],sites[v]
            sites[u],sites[v]=sites[v],sites[u]
        o=observations[k]
        trial=int(o["target_mcs"])*n
        check(int(o["frame_offset_bytes"])==k*n and int(o["observation_index"])==k
              and int(o["actual_attempts"])==trial and float(o["actual_mcs"])==int(o["target_mcs"])
              and int(np.searchsorted(attempt,trial,side="right"))==end,"Exact clock or observation boundary")
        check(np.array_equal(labels[sites],frames[k]),"Event replay and saved occupation differ")
        check(np.array_equal(np.bincount(frames[k],minlength=3),[int(o[f"count_{x}"]) for x in range(3)]),"Population")
    species=labels[atom]
    check(np.all(labels[vacancy]==2) and np.array_equal(species,np.minimum(before1,before2))
          and sorted(sites)==list(range(n)),"Particle label, identity or vacancy mismatch")
    # Compare sums of increments of each persistent ID with the final permutation modulo the box.
    disp=np.zeros((n,3),dtype=int)
    np.add.at(disp,atom,delta)
    np.add.at(disp,vacancy,-delta)
    check(np.all(disp.sum(axis=0)==0) and np.array_equal((coords[sites]+disp[sites])%box,coords),"Unwrapping or identity conservation")
    if spec.get("checkpoint"):
        payload=next((folder/"native/output/bit").glob("*.attempt")).read_bytes().split(b"\n",4)
        head=payload[1].split()
        saved=np.frombuffer(payload[4],dtype="<u4",offset=4*int(head[3]))
        check(np.array_equal(saved,sites),"Replay identity differs from native checkpoint")
    diagnostics=dict(events=len(i),wraps=int(np.any(dif!=delta,axis=1).sum()),A=int((species==0).sum()),
                     B=int((species==1).sum()),attempts=int(observations[-1]["actual_attempts"]))
    if verify_rates:
        expected+=dwell[-1]*weighted_edges()/(6*n)
        diagnostics.update(expected_A=float(expected[0]),expected_B=float(expected[1]),conditional_B=float(cond_b),
                           conditional_B_z=float((diagnostics["B"]-cond_b)/max(1,cond_var**.5)),
                           expected_proposals=2*spec["V"]*spec["mcs"] if spec["V"]==1 else None,
                           observed_proposals=int(observations[-1]["selected_proposals"]))
    return atom,vacancy,delta,labels,diagnostics


def block_totals(atom,vacancy,delta,labels,hops):
    """Pool squared individual displacements and hop counts across disjoint equal-event windows."""
    n=len(labels)
    b=len(atom)//hops
    if b<1:
        return []
    count=b*hops
    base=np.repeat(np.arange(b)*n,hops)
    sq=np.zeros(b*n,dtype=np.float64)
    for axis in range(3):
        atom_d=np.bincount(base+atom[:count],weights=delta[:count,axis],minlength=b*n)
        vac_d=np.bincount(base+vacancy[:count],weights=-delta[:count,axis],minlength=b*n)
        sq+=(atom_d+vac_d)**2
    sq=sq.reshape(b,n)
    spec=labels[atom[:count]].reshape(b,hops)
    rows=[]
    for k in range(3):
        den=int((spec==k).sum()) if k!=2 else count
        num=int(sq[:,labels==k].sum())
        rows.append((num,den,b))
    return rows
