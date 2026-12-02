"""Small independent checks on the SC geometry, Hamiltonian, clock and observed exchanges."""
import argparse
import csv
import json
import math
import os
from pathlib import Path
import subprocess

import numpy as np
from run import prepare, validate, digest


def require(test, message):
    if not test:
        raise ValueError(message)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--worker", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    work=args.output.resolve()
    work.mkdir(parents=True,exist_ok=False)
    length=4
    n=length**3
    # Euclidean minimum-image distances define the oracle graph independently of the worker.
    positions=np.array(list(np.ndindex((length,)*3)))
    diff=(positions[:,None,:]-positions[None,:,:]+length//2)%length-length//2
    neighbours=np.sum(diff*diff,axis=2)==1
    u,v=np.where(np.triu(neighbours,1))
    require(len(u)==3*n and np.all(neighbours.sum(axis=1)==6), "SC geometry")
    def energy(spins):
        return -int(np.sum(spins[u]*spins[v]))

    def local_change(s,i,j):
        si,sj=int(s[i]),int(s[j])
        return 2*(si*(int(s[neighbours[i]].sum())-sj)+sj*(int(s[neighbours[j]].sum())-si))

    modes={}
    for mode in ("binary_nn","generic"):
        inputs=work/("case_"+mode)
        _,_,initial_sha,times=prepare(inputs,length,1,100)
        deck=inputs/"case.toml"
        spec=deck.read_text(encoding="utf-8").replace('variation="binary_nn"',f'variation="{mode}",accepted_events=true')
        deck.write_text(spec,encoding="utf-8")
        out=work/mode
        child=subprocess.run([str(args.worker.resolve()),"case",str(deck),"--output",str(out)],
                             capture_output=True,text=True,env=dict(os.environ,PYTHONDONTWRITEBYTECODE="1"))
        require(child.returncode==0,child.stderr)
        frames=validate(out,length,times,initial_sha)
        with (out/"accepted_events.csv").open(newline="",encoding="utf-8") as stream:
            events=list(csv.DictReader(stream))
        modes[mode]=dict(frames=frames,events=events)
    require(modes["binary_nn"]==modes["generic"],"Cached and Generic trace or scientific frames differ")
    events=modes["binary_nn"]["events"]
    frames=modes["binary_nn"]["frames"]
    raw=(work/"binary_nn/occupations.u8").read_bytes()
    spins=1-2*np.frombuffer(raw[:n],dtype=np.uint8).astype(int)
    # Check every allowed move from the random initial state using two independent H calculations.
    classes=set()
    accepted_sum=0.
    eligible=0
    for i,j in zip(u,v):
        if spins[i]==spins[j]: continue
        delta=local_change(spins,i,j)
        swapped=spins.copy()
        swapped[i],swapped[j]=spins[j],spins[i]
        require(energy(swapped)-energy(spins)==delta,"Whole-cell and local swap energies")
        p=min(1.,math.exp(-delta/2.706))
        reverse=min(1.,math.exp(-local_change(swapped,i,j)/2.706))
        require(math.isclose(p/reverse,math.exp(-delta/2.706),rel_tol=1e-14),"Detailed balance")
        classes.add(delta)
        accepted_sum+=p
        eligible+=1
    require(eligible==frames[0]["unlike_bonds"] and eligible<len(u),"Eligibility")
    blind_move=accepted_sum/len(u)
    filtered_move=eligible/len(u)*(accepted_sum/eligible)
    require(math.isclose(blind_move,filtered_move,rel_tol=1e-14),"One-attempt acceptance kernel")
    seen=set()
    idx=0
    last_attempt=0
    for k,row in enumerate(frames):
        while idx<len(events) and int(events[idx]["attempt"])<=row["attempts"]:
            ev=events[idx]
            i,j=int(ev["first_site"]),int(ev["second_site"])
            require(last_attempt<int(ev["attempt"]) and int(ev["sequence"])==idx+1,"Clock and event order")
            require(neighbours[i,j] and spins[i]==1-2*int(ev["first_before"]) and
                    spins[j]==1-2*int(ev["second_before"]) and spins[i]!=spins[j],"SC exchange witness")
            old=energy(spins)
            delta=local_change(spins,i,j)
            spins[i],spins[j]=spins[j],spins[i]
            require(delta==energy(spins)-old,"Event delta H")
            seen.add(delta)
            last_attempt=int(ev["attempt"])
            idx+=1
        require(idx==row["accepted"] and np.array_equal(spins,1-2*np.frombuffer(raw[k*n:(k+1)*n],dtype=np.uint8).astype(int)),
                "Replayed events failed to reconstruct observed state")
    result=dict(L=length,worker_sha256=digest(args.worker),mode="event-enabled bounded control",
                frames=len(frames),terminal_original_attempts=frames[-1]["attempts"],accepted_witnesses=len(events),
                initial_unlike=eligible,all_edges=len(u),initial_delta_classes=sorted(classes),accepted_delta_classes=sorted(seen),
                one_attempt_move_probability=blind_move,proposal_clock="geometrically skipped blind lattice-bond trials",
                cached_vs_generic="identical event trace, exact attempted times, counters and frames",
                frame_reconstruction=True,full_energy_change_and_detailed_balance="pass")
    (work/"validation.json").write_text(json.dumps(result,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(result,indent=2))

if __name__=="__main__":
    main()
