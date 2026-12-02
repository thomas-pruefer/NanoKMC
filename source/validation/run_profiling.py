# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Check profiling against uninstrumented trajectories, independent graph enumerations and RNG replay."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import shutil
import sys

from run_case_interface import example, PHYSICAL, TERNARY
from run_observations import read_rows, tracked
from run_run_state import Build, SOURCE, invoke, require, sidecar

COMMON = {"proposals": "NJumpsRecord", "accepted": "NAcceptedRecord", "energy_evaluations": "ProbabilityEvaluationCountRecord",
          "inactive_rejected": "InactiveRejectedCountRecord", "update_batches": "ActiveTableUpdatesRecord"}
WORK = ["rng_words", "structural_tests", "affected_items", "incidence_visits", "endpoint_incidences", "exterior_bonds_tested",
        "active_insertions", "active_removals", "cache_updates", "reclassifications"]
TIME = {"TimeMsCumulative", "EvolutionWallSecondsCumulative", "AdvanceWallSecondsCumulative"}
PHASES = {"Other", "Selection", "StructuralTest", "EnergyAcceptance", "Exchange", "Affected", "Refresh", "AffectedRefresh"}
CONTROLS = ["classical", "partial_filter", "exact_class", "rate_category"]
MODES = ["plain", "off", "summary", "detailed"]
PROB = '{ kind = "probability", layout = "fcc_binary_counts_v1", values = "prob.dat", applies_at_kBT = 0.5 }'


def same(row, expected, what):
    for key, value in expected.items():
        require(row[key] == str(value), f"{what}: {key} expected {value}, got {row[key]}")


def graph(edges, n):
    adj = [set() for _ in range(n)]
    for a,b in edges:
        adj[a].add(b)
        adj[b].add(a)
    return adj


def profiles(native, mode, bench):
    directory = native / "evaluation/profile"
    if mode in ("off", "plain"):
        require(not directory.exists(), f"{mode} wrote profiling output")
        return []
    segments = read_rows(directory / "segments.csv")
    require(len(segments) == len(bench)-1, "expected a profile piece at each positive target")
    for row, scalar in zip(segments, bench[1:]):
        same(row, {k:scalar[v] for k,v in COMMON.items()}, "native interval work")
        require(int(row["end_ns"]) >= int(row["start_ns"]) and float(row["active_seconds"]) >= 0, "time bounds")
        require(abs(float(row["end_mcs"]) - float(scalar["CommonMCSExact"])) < 1e-9, "end progress")
    boundaries = read_rows(directory/"boundaries.csv")
    advance = sum(float(r["active_seconds"]) for r in segments)
    sync = sum(float(r["synchronization_seconds"]) for r in boundaries)
    rollup = float(bench[-1]["EvolutionWallSecondsCumulative"])
    require(abs(advance-float(bench[-1]["AdvanceWallSecondsCumulative"])) < 1e-9, "advance timer does not close")
    require(abs(advance+sync-rollup) < 1e-9, "advance plus required synchronization does not close")
    for boundary in boundaries:
        wall = float(boundary["wall_seconds"])
        nested = float(boundary["synchronization_seconds"])
        exclusive = float(boundary["exclusive_seconds"])
        require(wall>=0 and nested>=0 and exclusive>=0 and abs(wall-exclusive-nested)<1e-9, "overlapping output boundary")
    if mode == "summary":
        require(not (directory/"samples.csv").exists() and not (directory/"progress.csv").exists(), "unexpected summary sampler files")
    else:
        samples = read_rows(directory / "samples.csv")
        progress = read_rows(directory / "progress.csv")
        require(set(s["segment"] for s in samples+progress) <= {r["segment"] for r in segments}, "unexpected segment")
        for row in segments:
            seg = row["segment"]
            lo,hi = int(row["start_ns"]),int(row["end_ns"])
            hits = [s for s in samples if s["segment"] == seg]
            times = [int(s["timestamp_ns"]) for s in hits]
            require(times == sorted(times) and all(lo <= t < hi for t in times), "out-of-bounds hits")
            require(all(s["phase"] in PHASES and int(s["requested_us"])>0 for s in hits), "invalid hit label/wait")
            records = [p for p in progress if p["segment"] == seg]
            require(records[0]["kind"]=="begin" and records[-1]["kind"]=="end", "segment endpoints")
            require(len(hits) == int(row["sample_count"]), "raw hit count")
            require(int(row["worker_cpu"]) != int(row["observer_cpu"]), "separate observer placement")
            gaps = [(b-a)/1000 for a,b in zip([lo]+times,times+[hi])]
            require(abs(float(row["max_gap_us"])-max(gaps)) < 0.002, "maximum observed gap")
            require(all(abs(float(hit["gap_us"])-gap) < 0.002 for hit,gap in zip(hits,gaps)), "raw gaps")
            require(int(records[0]["timestamp_ns"])==lo and int(records[-1]["timestamp_ns"])==hi, "segment clocks")
            for key in list(COMMON)+WORK:
                require(int(records[-1][key])-int(records[0][key]) == int(row[key]), "progress counter mismatch: "+key)
    return segments


def make_input(folder, name, mode):
    controlled = name in CONTROLS
    settings = {"method":name} if controlled else {"variation":"binary_nn"}
    if name=="partial_filter":
        # A single B in an A matrix forces real eligible-A insertions/removals on a swap.
        settings["minority"] = 1
    if name in ("always", "reject"):
        settings["law"] = PROB
    if name in ("mask", "absorb"):
        settings = dict(variation="generic", species=("A","B","V"), allowed=[["A","V"]] if name=="mask" else [], law=TERNARY)
    labels, edges = example(folder, **settings)
    if name in ("always", "reject"):
        (folder/"prob.dat").write_text(" ".join(["1" if name=="always" else "0"]*15))
    conf=folder/"case.toml"
    original=conf.read_text().split("observe =")[0]
    switches=[] if mode=="plain" else [f'profile = "{mode}"', "profile_seed = 123"]
    exact=not controlled and name!="mean"
    if not controlled:
        switches+=["particle_tracking = true", "accepted_events = true"]
    until=2 if controlled else 20
    original=original.replace("until = 20",f"until = {until}" + (", "+", ".join(switches) if switches else ""))
    if name=="mean":
        original=original.replace('"exact_mcs"','"mean_mcs"')
    targets=[0,1,2] if controlled else [0,1,4,20]
    restarts=targets if exact and name not in ("mask","absorb") else []
    conf.write_text(original+f'observe = {{ at = {targets}, fields = ["occupations"], restart_at = {restarts} }}\n',encoding="utf-8")
    return labels,edges,restarts


def run_case(root, name, mode, build):
    base=root/name/mode
    base.mkdir(parents=True)
    labels,edges,restarts=make_input(base/"input", name, mode)
    result=base/"result"
    invoke([sys.executable, "-B", build.exe.parent/"nanokmc_io/nanokmc_case_run.py", "--exe",build.exe,
            base/"input/case.toml","--output",result],base,build.env,base/"console.log")
    native=result/"native"
    scalars=read_rows(native/"evaluation/Benchmark.csv",";")
    scientific=[{k:v for k,v in r.items() if k not in TIME} for r in scalars]
    products={f:hashlib.sha256((result/f).read_bytes()).hexdigest() for f in ("occupations.u8","accepted_events.csv") if (result/f).exists()}
    continuation=[sidecar((native/f"output/bit/{t:08}.attempt").read_bytes()) for t in restarts]
    return native, labels, edges, (scientific,products,continuation), profiles(native,mode,scalars)


def blank():
    return Counter({k:0 for k in WORK})


def active_work(name,native,labels,edges,scientific,segments):
    current=bytearray(labels)
    adj=graph(edges,len(labels))
    events=iter(read_rows(native.parent/"accepted_events.csv"))
    allow = lambda a,b: a != b if name not in ("mask","absorb") else (name=="mask" and {a,b}=={0,2})
    eligible = lambda: sum(allow(current[a],current[b]) for a,b in edges)
    frames=(native.parent/"occupations.u8").read_bytes()
    for i,(row,scalar) in enumerate(zip(segments,scientific[1:]),1):
        expect=blank()
        expected_events=int(row["accepted"])
        for _ in range(expected_events):
            e=next(events)
            a,b=int(e["first_site"]),int(e["second_site"])
            require(b in adj[a] and allow(current[a],current[b]), "independent selection was ineligible")
            incident={(min(v,w),max(v,w)) for v in (a,b) for w in adj[v]}
            before={k for k in incident if allow(current[k[0]],current[k[1]])}
            require([current[a],current[b]]==[int(e["first_before"]),int(e["second_before"])],"event old labels")
            current[a],current[b]=current[b],current[a]
            after={k for k in incident if allow(current[k[0]],current[k[1]])}
            expect["active_insertions"]+=len(after-before)
            expect["active_removals"]+=len(before-after)
            expect["endpoint_incidences"]+=len(adj[a])+len(adj[b])
            expect["exterior_bonds_tested"]+=len(incident-{(min(a,b),max(a,b))})
            if name not in ("mask","absorb"):
                expect["cache_updates"]+=len(adj[a]^adj[b])
        del expect["rng_words"]
        same(row,expect,name)
        require(eligible()==int(scalar["BondNumberInternal"]),"active inventory from reconstructed labels")
        require(bytes(current)==frames[i*len(labels):(i+1)*len(labels)],"event-reconstructed frame")
        p=int(row["proposals"])
        require(p==int(row["energy_evaluations"]) and expected_events==int(row["update_batches"]), "filtered proposal and maintenance denominators")
        if name=="always": require(expected_events==p and p>0,"always-accept")
        if name=="reject": require(expected_events==0 and p>0,"always-reject")
        if name=="absorb": require(p==0 and int(row["rng_words"])==0,"absorbing exact")
        delta=int(scalar["CalcDataStep"])-int(scientific[i-1]["CalcDataStep"])
        same(row,{"original_trials":"" if name=="mean" else delta*len(labels)},"original trials")
    require(next(events,None) is None,"unconsumed events")


def fresh_restart(profile, root):
    source = root/"binary/detailed/result/native"
    destination = root/"positive-restart"
    clone_deck(source,destination)
    cut = next(t for t in (1,4) if tracked(source,t)[0]["pending_wait"]>0)
    for ext in ("zip","attempt","row"):
        name = f"{cut:08d}."+ext
        shutil.copyfile(source/"output/bit"/name,destination/"output/bit"/name)
    first = (destination/"output/bit"/f"{cut:08d}.row").read_text().strip()
    (destination/"output/CalcData.csv").write_text(first+"\n20;0;0;0;0;0;0;\n")
    (destination/"observations.dat").write_text(f"{cut} 1 0 0\n20 1 1 1\n")
    profile.run(destination,"restart")
    rows = read_rows(destination/"evaluation/profile/segments.csv")
    require(len(rows)==1 and float(rows[0]["start_mcs"])==cut, "restart recredited previous interval")
    prior, final = tracked(source,cut)[0], tracked(source,20)[0]
    require(tracked(destination,20)[0]==final, "fresh exact process continuation")
    same(rows[0],{"original_trials":(20-cut)*256,"accepted":final["accepted"]-prior["accepted"],
                  "proposals":final["selected"]-prior["selected"]},"restart deltas")
    return {"cut_mcs":cut,"pending_trials":prior["pending_wait"], "fresh_segment":rows[0]["segment"],
            "selected_since_restart":int(rows[0]["proposals"]), "matching_final_sidecar":final}


def clone_deck(source, target):
    (target/"output/bit").mkdir(parents=True)
    for name in ("nanokmc.in", "initial.u8", "observations.dat","pairs.dat","output/CalcData.csv"):
        if (source/name).exists():
            shutil.copyfile(source/name,target/name)


def reference_groups(method,labels,identities,edges,adj):
    if method=="partial_filter":
        return {identities[a]:0 for a,ns in enumerate(adj) if labels[a]==0 and any(labels[b]==1 for b in ns)}
    if method=="classical": return {}
    counts=[sum(labels[b]==0 for b in ns) for ns in adj]
    groups={}
    for a,b in edges:
        if labels[a]==labels[b]:continue
        az,bz=(a,b) if labels[a]==0 else (b,a)
        # Integer change in like-neighbour energy for binary homogeneous FCC exchange.
        rate=max(0, counts[az]-counts[bz]+1)
        groups[(a,b)]=rate if method=="exact_class" else rate//2
    return groups


def comparison_work(root,name,ordinary,template,labels,edges,segments):
    build,probe=ordinary
    deck=root/name/"trace-deck"
    clone_deck(template,deck)
    trace=root/name/"independent-trace.csv"
    invoke([probe,name,deck,trace],deck,build.env,root/name/"trace.log")
    current=bytearray(labels); identities=list(range(len(current)))
    adj=graph(edges,len(current))
    groups=reference_groups(name,current,identities,edges,adj)
    count=blank()
    with trace.open(newline="") as f:
        for seg,action,x,y in csv.reader(f):
            i,a,b=int(seg),int(x),int(y)
            if action=="end":
                count["rng_words"]=a
                count["proposals"]=b
                count["structural_tests"]=b if name in ("classical","partial_filter") else 0
                row=segments[i-1]
                same(row,count,name+" full independent rebuild")
                same(row,{"original_trials":b if name=="classical" else ""},name)
                accepted=count["accepted"]
                if name=="exact_class":require(accepted==b and int(row["energy_evaluations"])==0,"rejection-free counts")
                elif name=="rate_category":require(int(row["energy_evaluations"])==b,"category decisions")
                else:require(int(row["energy_evaluations"])+int(row["inactive_rejected"])==b,"explicit structural tests")
                require(int(row["update_batches"])==(0 if name=="classical" else accepted),"update batches")
                count=blank()
                continue
            require(action=="swap" and b in adj[a] and current[a]!=current[b],"invalid trace endpoints")
            current[a],current[b]=current[b],current[a]
            identities[a],identities[b]=identities[b],identities[a]
            after=reference_groups(name,current,identities,edges,adj)
            transfers=sum(after[k]!=groups[k] for k in groups.keys() & after.keys())
            count["reclassifications"]+=transfers
            count["accepted"]+=1
            count["active_insertions"]+=len(after.keys()-groups.keys())+transfers
            count["active_removals"]+=len(groups.keys()-after.keys())+transfers
            if name=="partial_filter":
                # Shared neighbours keep their count. Each nonshared site's count
                # changes once; the endpoint pair needs no exterior discovery.
                nonshared=adj[a]^adj[b]
                count["cache_updates"]+=len(nonshared)
                count["incidence_visits"]+=len(nonshared-{a,b})
                count["affected_items"]+=len(after.keys()^groups.keys())
            elif name in ("rate_category","exact_class"):
                # Enumerate the whole graph independently. A fixed-label edge
                # can change class only when its signed count difference moves.
                delta={v:int(v in adj[a])-int(v in adj[b]) for v in adj[a]|adj[b]}
                changed=[(u,v) for u,v in edges if u in (a,b) or v in (a,b)
                         or delta.get(u,0)!=delta.get(v,0)]
                count["cache_updates"]+=sum(value!=0 for value in delta.values())
                count["incidence_visits"]+=len(changed)
                count["affected_items"]+=sum(u in (a,b) or v in (a,b) or (u,v) in groups
                                              for u,v in changed)
            groups=after


def run(plain,profile,root,receipt):
    require(plain.source==profile.source==SOURCE,"build sources")
    log=root/"trace-probe";log.mkdir()
    trace,ident=plain.link(log,"test_profile_comparison")
    receipt["comparison_probe"]=ident
    for name in ["binary","mean","mask","absorb","always","reject",*CONTROLS]:
        anchor=None
        for mode in MODES:
            build=plain if mode=="plain" else profile
            native,labels,edges,signature,segments=run_case(root,name,mode,build)
            if anchor is None: anchor=signature
            require(signature==anchor,f"{name}/{mode}: trajectory, exact state or scientific counter mismatch")
            if mode in ("summary","detailed"):
                if name not in CONTROLS:active_work(name,native,labels,edges,signature[0],segments)
                if mode=="summary":
                    counts=[{k:r[k] for k in [*COMMON,*WORK,"original_trials"]} for r in segments]
                    if name in CONTROLS:comparison_work(root,name,(plain,trace),native,labels,edges,segments)
                else:
                    require(counts==[{k:r[k] for k in counts[0]} for r in segments],"summary/detailed counters")
        if name in ("partial_filter", "exact_class", "rate_category"):
            require(sum(int(c["active_insertions"]) for c in counts)>0 and
                    sum(int(c["active_removals"]) for c in counts)>0, "unexercised active table mutation")
        if name in ("exact_class","rate_category"):
            require(sum(int(c["reclassifications"]) for c in counts)>0,"unexercised active-to-active transfers")
        receipt["cases"][name]=dict(targets=len(signature[0]), products_sha256=signature[1], exact=signature[2],
                                    verified_interval_counters=counts)
        print(name,"verified",flush=True)
    receipt["fresh_process_restart"] = fresh_restart(profile,root)
    probe_root=root/"live-probe";probe_root.mkdir()
    probe,ident=profile.link(probe_root,"test_profile_state")
    receipt["live_state_probe"]=ident
    for case in ["binary","mean"]:
        dirs=[]
        for mode in ("off","summary","detailed"):
            dest=probe_root/(case+"-"+mode); dirs.append(dest)
            clone_deck(root/case/"plain/result/native",dest)
        output=probe_root/(case+".csv")
        invoke([probe,*dirs,output],probe_root,profile.env,probe_root/(case+".log"))
        rows=read_rows(output)
        for path in dirs[1:]:
            segs=read_rows(path/"evaluation/profile/segments.csv")
            require(len(rows)==len(segs)==20,"live probe segments")
            require(all(r["rng_words"]==t["words"] for r,t in zip(segs,rows)),"RNG counter diverged from replay")
        n=sum(int(r["positive_clock_residual"]) for r in rows)
        require(n>0,"missing positive clock residual")
        receipt["live_clocks"][case]=dict(verified_boundaries=len(rows),positive_residual=n,
                                        verified_engine_words=sum(int(r["words"]) for r in rows))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plain-build",type=Path,required=True)
    parser.add_argument("--profile-build",type=Path,required=True)
    parser.add_argument("--out",type=Path,required=True)
    args=parser.parse_args()
    plain,profile=Build(args.plain_build),Build(args.profile_build)
    out=args.out.resolve();out.mkdir(parents=True,exist_ok=False)
    record={"status":"running","plain_build":plain.identity(),"profile_build":profile.identity(),"cases":{},"live_clocks":{}}
    try:
        run(plain,profile,out,record)
        record["status"]="passed"
    except Exception as exc:
        record.update(status="failed",error=str(exc))
        raise
    finally:
        (out/"validation.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
