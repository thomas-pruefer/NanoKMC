"""Reduce archived native observations; one independent path is the uncertainty unit."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import zipfile
import numpy as np
from ensemble import GROUPS, protocol
from model import decode, require, schedule


def csv_rows(path, rows):
    with path.open("w",encoding="utf-8",newline="") as out:
        writer=csv.DictWriter(out,fieldnames=list(rows[0]),lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def mean_se(a):
    return a.mean(axis=0), a.std(axis=0,ddof=1)/math.sqrt(len(a))


def binomial_check(counts,n,t):
    p=-math.expm1(-t)/2
    exact=np.array([math.comb(n,j)*p**j*(1-p)**(n-j) for j in range(n+1)])
    obs=np.bincount(counts,minlength=n+1)
    # Merge adjacent support points in advance using only theoretical probabilities.
    groups=[]
    lo=0
    for hi in range(n+1):
        if exact[lo:hi+1].sum()*len(counts)>=10 and exact[hi+1:].sum()*len(counts)>=10:
            groups.append((lo,hi+1))
            lo=hi+1
    groups.append((lo,n+1))
    prob=np.array([exact[a:b].sum() for a,b in groups])
    got=np.array([obs[a:b].sum() for a,b in groups])
    expect=len(counts)*prob
    pearson=float(np.sum((got-expect)**2/expect))
    sims=np.random.default_rng(7461+int(t)).multinomial(len(counts),prob/prob.sum(),size=9999)
    score=np.sum((sims-expect)**2/expect,axis=1)
    return dict(time=float(t),sample_mean=float(counts.mean()),exact_mean=n*p,
        sample_variance=float(np.var(counts,ddof=1)),exact_variance=n*p*(1-p),
        pearson=pearson,mc_p=float((1+np.sum(score>=pearson))/10000),bins=groups,
        grouped_counts=got.tolist(),expected=expect.tolist(),counts=obs.tolist(),pmf=exact.tolist())


def reduce(data,out,expected_hashes=None):
    data,out=Path(data),Path(out)
    with (data/"campaign.json").open() as f:
        campaign=json.load(f)
    out.mkdir(parents=True,exist_ok=False)
    reference={}
    if expected_hashes:
        with Path(expected_hashes).open() as f:
            reference={(r["group"],int(r["replica"])):r["sha256"] for r in csv.DictReader(f)}
    hashes,series,timing,distributions=[],[],[],[]
    site_curves,portraits={},{}
    for group,(_,n,k,total) in GROUPS.items():
        paths=sorted((data/group).glob("*.zip"))
        require(len(paths)==(min(4,total) if campaign["quick"] else total),"Incomplete "+group)
        frames=[]
        stats=[]
        for i,p in enumerate(paths):
            initial,gamma,times,key=protocol(group,i)
            native_seed,attempts=schedule(times,n,key)
            require(p.stem==f"{i:04d}","Replica sequence")
            with zipfile.ZipFile(p) as z:
                m=json.loads(z.read("path.json"))
                receipt=json.loads(z.read("run/run.json"))
                require(receipt["executable_sha256"]==m["worker"] and
                        receipt["worker"]["sha256"]==m["worker"],
                        "Native worker or bound helper mismatch")
                require(all(hashlib.sha256(z.read("input/"+name)).hexdigest()==expected
                            for name,expected in receipt["input_sha256"].items()),"Native input hash")
                raw=z.read("observations.npz")
                with np.load(io.BytesIO(raw)) as f:
                    spin,c=f["spins"],f["counters"]
                    require(np.array_equal(f["times"],times),"Observation coordinates")
                final=decode(np.frombuffer(z.read("run/occupations.u8")[-3*n:],dtype=np.uint8))
            h=hashlib.sha256(raw).hexdigest()
            require(not reference or reference[group,i]==h,"Fresh observations differ from reference")
            hashes.append(dict(group=group,replica=i,native_seed=native_seed,sha256=h))
            require(m["key"]==key and m["native_seed"]==receipt["seed"]==native_seed
                    and receipt["clock"]=="exact_mcs" and receipt["evaluator"]=="regular_local_law","Identity")
            require(np.array_equal(c[:,0],attempts) and np.all(np.diff(c,axis=0)>=0)
                    and np.all(c[:,0]>=c[:,1]) and np.all(c[:,1]>=c[:,2])
                    and np.array_equal(spin[0],initial) and np.array_equal(spin[-1],final)
                    and np.all(np.abs(spin)==1) and m["flips"]==receipt["terminal_observation"]["accepted_exchanges"]
                    and np.array_equal((np.sum(spin!=initial,axis=1)%2),c[:,2]%2),"Frames, parity or clock")
            frames.append(spin)
            stats.append(m)
        timing.append(dict(group=group,paths=len(paths),n=n,observations=len(times),
            attempts=sum(m["attempts"] for m in stats),selected=sum(m["selected"] for m in stats),
            flips=sum(m["flips"] for m in stats),path_wall_sum_s=sum(m["path_wall_s"] for m in stats),
            advance_wall_sum_s=sum(m["advance_wall_s"] for m in stats),
            read_decode_stats_sum_s=sum(m["read_decode_stats_wall_s"] for m in stats)))
        if group.startswith("space_"):
            portraits[group]=frames[0]
            portraits["times"]=times
            continue
        a=np.array(frames)
        q,se=mean_se(a)
        site_curves[group+"_mean"]=q
        site_curves[group+"_se"]=se
        site_curves[group+"_time"]=times
        mag=a.mean(axis=2)
        corr=(a*np.roll(a,1,axis=2)).mean(axis=2)
        mag_mean,mag_se=mean_se(mag)
        c_mean,c_se=mean_se(corr)
        if group=="fourier":
            # Project on the phase of the initial fundamental; normalize by its initial amplitude.
            wave=np.exp(-2j*np.pi*np.arange(n)/8)
            proj=np.real((a@wave)/(initial@wave))
            mode_mean,mode_se=mean_se(proj)
        for j,t in enumerate(times):
            m0=0. if group in ("fourier","equilibrium") else 1.
            entry=dict(group=group,n=n,paths=len(a),time=t,m=mag_mean[j],m_se=mag_se[j],
                m_exact=m0*np.exp(-(1-gamma)*t),c1=c_mean[j],c1_se=c_se[j],
                mode="",mode_se="",mode_exact="")
            if group=="fourier":
                entry.update(mode=mode_mean[j],mode_se=mode_se[j],
                             mode_exact=np.exp(-(1-gamma*np.cos(np.pi/4))*t))
            if group=="independent" and t>0:
                distributions.append(binomial_check((a[:,j,:]<0).sum(axis=1),n,t))
            series.append(entry)
    csv_rows(out/"relaxation.csv",series)
    csv_rows(out/"trajectory_hashes.csv",hashes)
    csv_rows(out/"work.csv",timing)
    (out/"binomial.json").write_text(json.dumps(distributions,indent=2)+"\n")
    np.savez_compressed(out/"site_means.npz",**site_curves)
    np.savez_compressed(out/"space_time.npz",**portraits)
    return len(hashes)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--verify",type=Path)
    a=p.parse_args()
    print(reduce(a.data,a.out,a.verify),"paths")
