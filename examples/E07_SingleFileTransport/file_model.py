"""Periodic exclusion input, independent annealed draws and order-preserving unwrapping."""
import hashlib
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
TIMES=np.array([0,.0625,.125,.25,.5,1,2,4,8,16,32,64,128,300,750,1500,3000])
PROFILE_TIMES=(300.,3000.)
MASTER=711273


def require(ok, message):
    if not ok:
        raise ValueError(message)


def setup(worker):
    worker=Path(worker).resolve(strict=True)
    helpers=str(worker.parent/"nanokmc_io")
    if helpers not in sys.path:
        sys.path.insert(0,helpers)
    from nanokmc_case_session import CaseSession
    return CaseSession


def protocol(n,m,key,times):
    require(n>=3 and 1<=m<=n,"Invalid finite ring")
    init,clock,native=np.random.SeedSequence([MASTER,*key]).spawn(3)
    initial=np.zeros(n,dtype=np.uint8)
    initial[0]=2
    initial[1+np.random.default_rng(init).choice(n-1,m-1,replace=False)]=1
    t=np.asarray(times,dtype=float)
    require(t[0]==0 and np.all(np.diff(t)>=0),"Nonmonotonic grid")
    counts=np.random.default_rng(clock).poisson((n/2)*np.diff(t))
    return initial,np.r_[0,np.cumsum(counts)],int(native.generate_state(1)[0])%2147483646+1


def prepare(folder,initial,seed,horizon,extra=""):
    folder.mkdir(parents=True,exist_ok=False)
    species=("empty","bath","tracer")
    (folder/"sites.csv").write_bytes(("site_id,label\n"+"".join(
        f"{i},{species[v]}\n" for i,v in enumerate(initial))).encode())
    case=(HERE/"case.toml.in").read_text().replace("@N@",str(len(initial))).replace(
        "@UNTIL@",str(horizon)).replace("@SEED@",str(seed)).replace("@EXTRA@",extra)
    out=folder/"case.toml"
    out.write_bytes(case.encode())
    return out


def lift(frame, previous, hops):
    """Lift clockwise ranks by their unique common winding under the total-hop budget."""
    n,m=len(frame),len(previous)
    tracer,=np.flatnonzero(frame==2)
    occupied=np.flatnonzero(frame)
    require(len(occupied)==m and int(frame.max())==2 and 2*hops<n*m,"Invalid frame or ambiguous budget")
    base=int(tracer)+np.sort((occupied-tracer)%n)
    winding=(int(np.sum(previous-base))+(n*m)//2)//(n*m)
    lifted=base+winding*n
    needed=int(np.abs(lifted-previous).sum())
    require(needed<=hops and (hops-needed)%2==0,"Impossible single-file displacement")
    return lifted
