"""Fixed scientific protocols and independently seeded NanoKMC paths."""
import argparse
import concurrent.futures
import json
import math
from pathlib import Path
import tempfile
import time
import zipfile
import numpy as np
from model import require, schedule
from simulate import trajectory

GROUPS = {
    "ring64": (1,64,.5,512),
    "ring256": (2,256,.5,512),
    "independent": (3,64,0.,384),
    "equilibrium": (4,8,.5,192),
    "fourier": (5,64,.5,192),
    "space_aligned": (6,64,.5,1),
    "space_pattern": (7,64,.5,1),
}


def protocol(name, replica):
    code,n,k,_ = GROUPS[name]
    key = [61891,100,code,replica]
    spins = np.ones(n,dtype=int)
    if name in ("fourier","space_pattern"):
        spins[(np.arange(n)//4)%2 == 1] = -1
    if name == "equilibrium":
        codes = np.arange(2**n)[:,None] >> np.arange(n) & 1
        configs = 1 - 2*codes
        weights = np.exp(k*np.sum(configs*np.roll(configs,1,axis=1),axis=1))
        rng = np.random.default_rng(np.random.SeedSequence([61891,101,code,replica]))
        spins = configs[rng.choice(len(weights),p=weights/weights.sum())]
    times = np.linspace(0,16,33)
    if name == "independent":
        times = np.array([0.,1.,2.,4.])
    if name == "equilibrium":
        times = np.array([0.,4.])
    if name.startswith("space_"):
        times = np.linspace(0,16,257)
    return spins,math.tanh(2*k),times,key


def acquire(worker, out, item):
    name,replica = item
    target = out/name/f"{replica:04d}.zip"
    target.parent.mkdir(exist_ok=True)
    require(not target.exists(),f"Existing replica {target}")
    spins,gamma,times,key = protocol(name,replica)
    # Keep incomplete acquisition directories on failure. Only fresh data are compacted.
    with tempfile.TemporaryDirectory(prefix=f"p{replica:04d}-",dir=target.parent,
                                     ignore_cleanup_errors=True) as scratch:
        path = Path(scratch)/"path"
        try:
            trajectory(worker,path,spins,gamma,times,key)
        except Exception:
            if path.exists():
                path.rename(target.with_suffix(".incomplete"))
            raise
        tmp=target.with_suffix(".partial")
        with zipfile.ZipFile(tmp,"x",zipfile.ZIP_DEFLATED,compresslevel=3) as z:
            for p in sorted(path.rglob("*")):
                if p.is_file():
                    z.write(p,p.relative_to(path).as_posix())
        with zipfile.ZipFile(tmp) as z:
            require(z.testzip() is None,"Path archive CRC error")
        tmp.rename(target)


def run(worker,out,quick=False,jobs=5):
    out.mkdir(parents=True,exist_ok=False)
    work=[(name,i) for name,(_,_,_,total) in GROUPS.items()
          for i in range(min(total,4) if quick else total)]
    seeds=[schedule(t,len(s),key)[0] for s,g,t,key in (protocol(*item) for item in work)]
    require(len(seeds)==len(set(seeds)),"Duplicate native seed")
    start=time.perf_counter()
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        for i,_ in enumerate(pool.map(lambda item:acquire(worker,out,item),work),1):
            if i%100==0:
                print(f"{i}/{len(work)}",flush=True)
    (out/"campaign.json").write_text(json.dumps(dict(paths=len(work),jobs=jobs,quick=quick,
        elapsed_s=time.perf_counter()-start),indent=2)+"\n")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--worker",type=Path,required=True)
    p.add_argument("--quick",action="store_true")
    p.add_argument("--jobs",type=int,default=5)
    a=p.parse_args()
    run(a.worker.resolve(),a.out,a.quick,a.jobs)
