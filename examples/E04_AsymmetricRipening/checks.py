"""Independent checks on event records, common starts and conditional workload."""
import csv
import json
import math
from collections import Counter
import numpy as np
from model import A, KT, W_FAST, make_plan, probability
from measure import GROUPS, OFFSETS, run_data, xyz, site_ids, write_csv, components
from verify_law import check, geometry_checks, verify_tables


def event_check(root,group,s):
    case,receipt,frames,observations=run_data(root,group,s)
    c=s["cells"]
    n=4*c**3
    label=int(s["minority"]=="Si")
    live=frames[0].copy()
    coord=xyz(np.arange(n),c)
    near=site_ids(coord[:,None,:]+OFFSETS,c)
    counts=Counter()
    classes=set()
    steps=[]
    prev=0
    with (case/"run"/"accepted_events.csv").open(newline="") as stream:
        events=iter(csv.DictReader(stream))
        for frame,obs in zip(frames,observations):
            while counts["exchanges"]<int(obs["accepted_exchanges"]):
                ev=next(events)
                i,j=int(ev["first_site"]),int(ev["second_site"])
                a,b=int(live[i]),int(live[j])
                attempt=int(ev["attempt"])
                check((a,b,b,a)==tuple(int(ev[k]) for k in ("first_before","second_before","first_after","second_after"))
                      and a!=b and j in near[i] and prev<attempt<=int(obs["actual_attempts"])
                      and int(ev["sequence"])==counts["exchanges"]+1, "Wrong event record")
                prev=attempt
                l,r=(i,j) if a==1 else (j,i)
                left=set(near[l])-{r}
                right=set(near[r])-{l}
                q=sum(int(live[k]) for k in left|right)
                d=sum(int(live[k]) for k in left)-sum(int(live[k]) for k in right)
                classes.add((q,d))
                if s["marker"]:
                    check((3*q+5*d)%7 in {0,1,3,5},"Native table indexed a forbidden descriptor")
                    # Count unordered Si-Si edges before and after the proposed swap.
                    if counts["exchanges"]<50:
                        before=np.count_nonzero((live[:,None]==1)&(live[near]==1))//2
                        trial=live.copy()
                        trial[i],trial[j]=b,a
                        after=np.count_nonzero((trial[:,None]==1)&(trial[near]==1))//2
                        check(int(before)-int(after)==d,"Constant-energy Hamiltonian difference")
                u,v=(i,j) if a==label else (j,i)
                old=np.count_nonzero(live[near[u]]==label)
                new=np.count_nonzero(live[near[v]]==label)-1
                counts["monomer_capture"]+=int(old==0 and new>0)
                counts["monomer_emission"]+=int(old>0 and new==0)
                if s["count"]==1:
                    steps.append((coord[v]-coord[u]+c)%(2*c)-c)
                counts["exchanges"]+=1
                live[i],live[j]=b,a
            check(np.array_equal(live,frame),"Event replay diverges at an observation")
        check(next(events,None) is None,"Unconsumed events")
    result=dict(counts,classes=len(classes))
    if s["id"]=="clock_fast":
        selected=int(observations[-1]["selected_proposals"])
        t=s["times"][-1]
        check(len(steps)==selected and abs(selected-2*t)<6*math.sqrt(2*t),"Fast endpoint incidence")
        a=np.array(steps)
        check(np.all(np.sum(a*a,axis=1)==2),"Wrong FCC jump length")
        # Nonoverlapping blocks of exactly 32 accepted hops. Includes periodic crossings.
        blocks=a[:len(a)//32*32].reshape(-1,32,3).sum(axis=1)
        result["block_count"]=len(blocks)
        result["msd_over_32_jump_squared"]=float((blocks**2).sum(axis=1).mean()/64)
        result["hops_per_mcs"]=selected/t
        check(abs(result["msd_over_32_jump_squared"]-1)<.20,"Fast random-walk slope check")
    return result


def initial_hazards(root):
    # Sum actual unlike-edge probabilities once, using full adjacency.
    rows=[]
    for s in make_plan("box"):
        _,_,frames,_=run_data(root,"box",s)
        c=s["cells"]
        live=frames[0]
        code=int(s["minority"]=="Si")
        ids=np.flatnonzero(live==code)
        pos=xyz(ids,c)
        near=site_ids(pos[:,None,:]+OFFSETS,c)
        hist=np.zeros((19,15),dtype=np.int64)
        for k,offset in enumerate(OFFSETS):
            valid=live[near[:,k]]!=code
            left=near[valid]
            right=site_ids(pos[valid,None,:]+offset+OFFSETS,c)
            # Pair partner is oxide or Si, so the two totals include exactly one endpoint Si.
            l=live[left].sum(axis=1).astype(int)
            r=live[right].sum(axis=1).astype(int)
            shared=np.array([i for i,v in enumerate(OFFSETS) if ((v-offset)**2).sum()==2])
            q=l+r-1-live[left[:,shared]].sum(axis=1).astype(int)
            d=1+(l-r if code else r-l)
            np.add.at(hist,(q,7+d),1)
        for contrast in (1/probability(0,0,.24),1000.,100.):
            alpha=math.log(contrast)/math.log(1/probability(0,0,.24))
            hazard=sum(int(hist[q,d+7])*probability(q,0,.24)**alpha*
                       math.exp(-max(0,d*.24)/KT) for q in range(19) for d in range(-7,8))/6
            rows.append(dict(minority=s["minority"],contrast=contrast,edges=int(hist.sum()),
                             initial_accepts_per_mcs=hazard,initial_wait_mcs=1/hazard))
    return rows


def checks(root,out,probe=None):
    rows=verify_tables(root,out,probe)
    reachable=[r for r in rows if r["reachable"]]
    report=dict(reachable_per_table=geometry_checks(),table_entries=len(rows),
                min_reachable_probability=min(float(r["probability"]) for r in reachable),
                max_reachable_relative_floor_loss=max(r["relative_floor_loss"] for r in reachable),
                min_any_probability=min(float(r["probability"]) for r in rows),
                min_any_cutoff=min(r["cutoff"] for r in rows),
                max_any_relative_floor_loss=max(r["relative_floor_loss"] for r in rows),
                native_probe_entries=len(rows) if probe else None,
                w_fast_s=W_FAST,contrast=1/probability(0,0,.24),
                source_s_per_mcs=1/W_FAST,two_incidence_s_per_mcs=2/W_FAST)
    report["event_tests"]={f"{g}/{s['id']}":event_check(root,g,s)
                           for g in ("controls","events") for s in make_plan(g)}
    report["common_starts"]=[]
    # Independent Cartesian graph on the complete small-box endpoints. Pairwise
    # minimum-image distances bypass the analysis lattice offsets and site lookup.
    report["independent_component_frames"]=0
    for s in make_plan("extended"):
        _,_,ff,_=run_data(root,"extended",s)
        c=s["cells"]
        for frame in (ff[0],ff[-1]):
            ids=np.flatnonzero(frame==int(s["minority"]=="Si"))
            coords=xyz(ids,c)
            delta=np.abs(coords[:,None,:]-coords[None,:,:])
            delta=np.minimum(delta,2*c-delta)
            left,right=np.nonzero(np.triu(np.sum(delta**2,axis=2)==2,1))
            parent=list(range(len(ids)))
            def find(i):
                while parent[i]!=i:
                    parent[i]=parent[parent[i]]
                    i=parent[i]
                return i
            for i,j in zip(left,right):
                parent[find(i)]=find(j)
            expected=Counter(find(i) for i in range(len(ids)))
            check(sorted(expected.values())==sorted(components(ids,c)[0]),"Independent graph mismatch")
            report["independent_component_frames"]+=1
    totals=Counter()
    with (out/"scaled_radius.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            key=(row["group"],row["case"],row["mcs"])
            mass=float(row["mass"])
            totals[key]+=mass
            if row["density"]:
                check(math.isclose(float(row["density"])*.05,mass,abs_tol=1e-14),"Histogram density")
    check(totals and all(abs(v-1)<1e-12 for v in totals.values()),"Histogram integral")
    report["normalized_histograms"]=len(totals)
    for g in ("pilot","extended","box","geometry","events"):
        specs=make_plan(g)
        frames=[run_data(root,g,s)[2][0] for s in specs]
        for s,f in zip(specs,frames):
            check(np.array_equal(frames[0]==1,f==int(s["minority"]=="Si")),"Unpaired initialization")
        report["common_starts"].append(g)
    report["matched_prefix_frames"]=0
    for short,long in (("pilot","extended"),("geometry","box"),("events","extended"),("box","oxide_clock")):
        for s in make_plan(short):
            if s["energy"]!=.24 or (long=="oxide_clock" and s["minority"]!="oxide"):
                continue
            t=next(x for x in make_plan(long) if x["id"]==s["id"])
            _,_,ff,obs=run_data(root,short,s)
            _,_,gg,other=run_data(root,long,t)
            for i,mcs in enumerate(s["times"]):
                if mcs not in t["times"]:
                    continue
                j=t["times"].index(mcs)
                check(np.array_equal(ff[i],gg[j]) and all(obs[i][k]==other[j][k] for k in
                      ("actual_attempts","selected_proposals","accepted_exchanges","eligible_edges")),
                      "Common observations diverge")
                report["matched_prefix_frames"]+=1
    write_csv(out/"initial_hazards.csv",initial_hazards(root))
    (out/"checks.json").write_text(json.dumps(report,indent=2)+"\n")
    return report
