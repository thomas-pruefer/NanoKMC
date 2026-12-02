"""Accumulate signed-offset statistics once per independent ring, then discard its bulk frames."""
from collections import Counter
import concurrent.futures
import csv
import json
from pathlib import Path
import tempfile
from time import perf_counter
import numpy as np
from file_model import PROFILE_TIMES,TIMES,require
from observe import acquire

OFFSETS=np.r_[np.arange(-192,0),np.arange(1,193)]


def cross_sums(positions,displacement,n):
    """Integer sums over origins i of d_i**k times occupancy at (i+r) mod N."""
    sites=positions%n
    occ=np.zeros(n)
    occ[sites]=1
    spectrum=np.fft.rfft(occ)
    weights=np.zeros((4,n))
    weights[:,sites]=displacement[None,:]**np.arange(4)[:,None]
    cross=np.fft.irfft(np.conjugate(np.fft.rfft(weights,axis=1))*spectrum,n=n,axis=1)
    rounded=np.rint(cross)
    require(np.max(np.abs(cross-rounded))<.01,"Unresolved FFT integer counts")
    return rounded[:,OFFSETS%n].astype(np.int64)


def sample_sums(pos,n):
    d=pos-pos[0]
    powers=d[None,:,:]**np.arange(5)[:,None,None]
    moments=np.stack((powers[:,:,0].T,powers.sum(axis=2).T))
    mixed=np.zeros((2,len(PROFILE_TIMES),4,len(OFFSETS)),dtype=np.int64)
    for j,t in enumerate(PROFILE_TIMES):
        idx=int(np.flatnonzero(TIMES==t).item())
        x=pos[idx,0]
        occupancy=np.zeros(n,dtype=int)
        occupancy[pos[idx]%n]=1
        mixed[0,j]=(x**np.arange(4))[:,None]*occupancy[(x+OFFSETS)%n][None,:]
        mixed[1,j]=cross_sums(pos[idx],d[idx],n)
    return moments,mixed,d


def block(worker,out,code,n,rho,start,size):
    stem=f"{start:05d}"
    require(n>2*max(abs(OFFSETS)),"Offsets alias around this ring")
    m=int(n*rho)
    records=[]
    moments=np.zeros((2,len(TIMES),5),dtype=np.int64)
    mixed=np.zeros((2,2,4,len(OFFSETS)),dtype=np.int64)
    counts=[[Counter() for _ in TIMES] for _ in range(2)]
    for i in range(start,start+size):
        with tempfile.TemporaryDirectory(dir=out,prefix="native-") as tmp:
            local=Path(tmp)/"path"
            try:
                pos,c,meta=acquire(worker,local,n,m,[code,n,m,i],TIMES)
                t0=perf_counter()
                mom,joint,dx=sample_sums(pos,n)
                moments+=mom
                mixed+=joint
                for j,row in enumerate(dx):
                    counts[0][j][int(row[0])]+=1
                    xs,ns=np.unique(row,return_counts=True)
                    counts[1][j].update(dict(zip(map(int,xs),map(int,ns))))
                meta.update(replica=i,analysis_s=perf_counter()-t0)
                records.append(meta)
            except Exception:
                if local.exists():
                    local.rename(out/f"failed-{i:05d}")
                raise
    hist=np.array([(a,j,x,v) for a,bytime in enumerate(counts) for j,h in enumerate(bytime)
                   for x,v in sorted(h.items())],dtype=np.int64)
    np.savez_compressed(out/(stem+".npz"),moments=moments,mixed=mixed,hist=hist)
    with (out/(stem+".csv")).open("x",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=records[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def campaign(worker,out,design,jobs=5):
    out.mkdir(parents=True,exist_ok=False)
    work=[]
    for group in design:
        dest=out/group["name"]
        dest.mkdir()
        for start in range(0,group["paths"],group["block_size"]):
            size=min(group["block_size"],group["paths"]-start)
            work.append((worker,dest,group["code"],group["n"],group["rho"],start,size))
    (out/"design.json").write_text(json.dumps(design,indent=2)+"\n")
    begin=perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        for i,_ in enumerate(pool.map(lambda args:block(*args),work),1):
            if i%10==0 or i==len(work):
                print(f"{i}/{len(work)} blocks",flush=True)
    (out/"timing.json").write_text(json.dumps(dict(jobs=jobs,seconds=perf_counter()-begin))+"\n")
