"""Square substrate, departure-site table and reproducible public case inputs."""
import hashlib
import itertools
import json
import math
from pathlib import Path
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
F=.1
ES=1.3
EN=1.
KB=8.617333262e-5
D0=1.e13
DIR=((1,0),(0,1),(-1,0),(0,-1))
GRID=(500000,1000000,2000000,5000000,10000000)


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()


def physical(r):
    kt=ES/math.log(D0/(F*r))
    return kt,math.exp(-EN/kt)


def represented(p):
    return math.floor(p*2**64)/2**64


def slots(dx,dy):
    return ([v for v in DIR if v!=(dx,dy)]+
            [(dx+x,dy+y) for x,y in DIR if (x,y)!=(-dx,-dy)])


def table(eps):
    return [0. if a==b else eps**sum(bits[:3] if a else bits[3:])
            for a,b,*bits in itertools.product((0,1),repeat=8)]


def inputs(folder,L,r,seed,until,*,eps_override=None,initial=(),events=False):
    folder.mkdir(parents=True,exist_ok=False)
    kt,eps=physical(r)
    if eps_override is not None:
        eps=eps_override
    require(L>=4 and 0<eps<=1 and represented(eps**3)>0,"Three-bond detachment is unrepresentable or geometry invalid")
    atoms=set(initial)
    (folder/"sites.csv").write_bytes(("site_id,label\n"+"".join(
        f"{i},{'atom' if i in atoms else 'empty'}\n" for i in range(L*L))).encode())
    lines=[f"{d} {x} {y} 0" for d,(vx,vy) in enumerate(DIR[:2]) for x,y in slots(vx,vy)]
    (folder/"stencil.dat").write_bytes(("\n".join(lines)+"\n").encode())
    (folder/"table.dat").write_bytes(("\n".join(format(p,".17g") for p in table(eps))+"\n").encode())
    text=(HERE/"case.toml.in").read_text()
    for key,value in dict(L=L,KT=repr(kt),SEED=seed,UNTIL=until,EVENT=",accepted_events=true" if events else "").items():
        text=text.replace("@"+key+"@",str(value))
    path=folder/"case.toml"
    path.write_bytes(text.encode())
    return path


def adapter(worker):
    worker=Path(worker).resolve(strict=True)
    sys.path.insert(0,str(worker.parent/"nanokmc_io"))
    from nanokmc_case_session import CaseSession
    return CaseSession


def census(frame):
    L=len(frame)
    surface=np.asarray(frame).reshape(L,L)
    occupied=set(map(int,np.flatnonzero(surface)))
    sizes=[]
    while occupied:
        todo=[occupied.pop()]
        size=0
        while todo:
            i=todo.pop()
            size+=1
            x,y=divmod(i,L)
            for dx,dy in DIR:
                j=((x+dx)%L)*L+(y+dy)%L
                if j in occupied:
                    occupied.remove(j)
                    todo.append(j)
        sizes.append(size)
    return sorted(sizes)


def streams(key):
    # Independent child streams for arrivals, trial counts, incidence sites and native RNG.
    seq=np.random.SeedSequence(key)
    a,p,s,n=seq.spawn(4)
    native=int(n.generate_state(1)[0])%2147483646+1
    return np.random.default_rng(a),np.random.default_rng(p),np.random.default_rng(s),native


def write_json(path,obj):
    path.write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n",encoding="utf-8")
