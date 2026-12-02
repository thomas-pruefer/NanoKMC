"""Empirical one-attempt orientation and detachment checks on a fixed square pattern."""
from collections import Counter
import math
from validate import near,reset,setup
from surface import require,write_json
import numpy as np


def witness(worker,out):
    L=8
    n=L**2
    reps=18000
    pattern=set(int(i) for i in np.flatnonzero(np.random.default_rng(55008).integers(0,2,n)))
    expected=Counter()
    def category(src,dst):
        diff=(np.array(divmod(dst,L))-divmod(src,L)+L//2)%L-L//2
        return (int(not any(diff<0)),len(near(src,L)&pattern))
    for src in pattern:
        for dst in near(src,L)-pattern:
            _,m=k=category(src,dst)
            expected[k]+=.5**m/(2*n)
    obs=Counter()
    with setup(worker,out,"one_attempt",L,initial=pattern) as s:
        for tick in range(1,reps+1):
            s.advance_to(tick)
            new=set(np.flatnonzero(s.read(range(n))).tolist())
            if new!=pattern:
                src,=pattern-new
                dst,=new-pattern
                require(dst in near(src,L),"Observed a non-neighbour hop")
                obs[category(src,dst)]+=1
                reset(s,new,pattern)
        s.validate()
    rows=[]
    for (forward,m),prob in sorted(expected.items()):
        z=(obs[forward,m]-reps*prob)/math.sqrt(reps*prob*(1-prob))
        require(abs(z)<5.5,"Native orientation witness")
        rows.append(dict(forward=forward,m=m,accepted=obs[forward,m],expected=reps*prob,z=z))
    require(len(rows)==8,"Missing occupancy class")
    write_json(out/"witness.json",dict(trials=reps,classes=rows))


if __name__=="__main__":
    import argparse
    from pathlib import Path
    p=argparse.ArgumentParser()
    p.add_argument("--worker",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    a=p.parse_args()
    witness(a.worker.resolve(),a.out)
