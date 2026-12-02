"""Longer windows and overlapping fixed-identity-hop estimators on the same saved paths."""
from collections import defaultdict
import numpy as np


def fixed_hops(atom,vac,ds,labels):
    results=[]
    for label in (0,1,2):
        chosen=np.flatnonzero(labels[atom]==label) if label<2 else np.arange(len(atom))
        ids=atom[chosen] if label<2 else vac[chosen]
        order=np.argsort(ids,kind="stable")
        cuts=np.r_[0,np.flatnonzero(np.diff(ids[order]))+1,len(order)]
        steps=ds[chosen[order]] if label<2 else -ds[chosen[order]]
        totals=defaultdict(lambda:[0,0,0])
        for left,right in zip(cuts[:-1],cuts[1:]):
            path=np.vstack((np.zeros((1,3),dtype=int),np.cumsum(steps[left:right],axis=0)))
            for h in (1,4,16,64,256,1024):
                if len(path)>h:
                    d=path[h:]-path[:-h]
                    entry=totals[h]
                    entry[0]+=int(np.einsum("ij,ij->",d,d))
                    entry[1]+=len(d)*h
                    entry[2]+=1
        for h,(num,den,identities) in totals.items():
            results.append((label,h,num,den,identities,int(np.sum(labels==label))))
    return results
