"""Verify exact attempted time, weighted jump selection, identities and the estimator."""
import json
from pathlib import Path
import numpy as np
from transport import block_totals, check, replay


def verify_pilots(data):
    results={}
    for r in json.loads((data/"acquisition.json").read_bytes()):
        s=r["spec"]
        folder=data/"runs"/s["id"]
        at,va,d,labels,q=replay(folder,s,True)
        p=12/(6*len(labels))
        var=q["attempts"]*p*(1-p)
        check(abs(q["observed_proposals"]-q["expected_proposals"])<5*var**.5,"Eligible-trial normalization")
        for sp in "AB":
            expected=q["expected_"+sp]
            check(abs(q[sp]-expected)<5*max(1,expected**.5),"Per-edge acceptance exposure")
        check(abs(q["conditional_B_z"])<5,"Weighted conditional next-event selection")
        if q["A"] and q["B"]:
            q["estimated_edge_ratio"]=s["ratio"]*(q["B"]/q["expected_B"])/(q["A"]/q["expected_A"])
        else:
            times=np.loadtxt(folder/"accepted_events.csv",delimiter=",",skiprows=1,usecols=1)
            waits=np.diff(np.r_[0,times])
            q["mean_wait_trials"]=float(waits.mean())
            q["geometric_cdf_173"]=1-(1-p)**173
            q["observed_cdf_173"]=float(np.mean(waits<=173))
            check(abs(q["observed_cdf_173"]-q["geometric_cdf_173"])<5*.5/np.sqrt(len(waits)),"Geometric clock")
        # A separate dictionary implementation accumulates the first 128-event window, ID by ID.
        motion={}
        counts=[0,0,0]
        for a,v,h in zip(at[:128],va[:128],d[:128]):
            for idx,step in ((a,h),(v,-h)):
                motion[idx]=tuple(v0+int(s0) for v0,s0 in zip(motion.get(idx,(0,0,0)),step))
                counts[labels[idx]]+=1
        sq=[0,0,0]
        for idx,xyz in motion.items():
            sq[labels[idx]]+=sum(x*x for x in xyz)
        check(block_totals(at[:128],va[:128],d[:128],labels,128)==list(zip(sq,counts,[1]*3)),"Block sum oracle")
        check(q["wraps"]>0,"No periodic crossings in pilot")
        results[s["id"]]=q
    return results
