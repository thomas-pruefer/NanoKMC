"""Independent scalar edge enumeration, local differences and direct axial products."""
import itertools
from pathlib import Path
import numpy as np
from model import check,measure,run

def verify(worker,out):
    L=6
    frame=np.random.default_rng(202).integers(3,size=(L,L,L),dtype=np.int8)
    vs=list(itertools.product(range(L),repeat=3))
    def near(p,k,d):
        v=list(p); v[k]=(v[k]+d)%L; return tuple(v)
    edges=[(p,near(p,k,1)) for p in vs for k in range(3)]
    def total(f): return sum((int(f[p])-int(f[q]))**2 for p,q in edges)
    E=total(frame); obs=measure(frame); check(E==obs['H'] and len(set(tuple(sorted(e)) for e in edges))==3*L**3,'Total')
    signs=set();seams=0
    for p,q in edges:
        a,b=int(frame[p]),int(frame[q])
        if a==b: continue
        def diff(s,u,v,other):
            return sum((v-int(frame[z]))**2-(u-int(frame[z]))**2 for k in range(3) for d in (-1,1)
                       if (z:=near(s,k,d))!=other)
        delta=diff(p,a,b,q)+diff(q,b,a,p)
        frame[p],frame[q]=b,a
        check(total(frame)-E==delta,'Local exchange')
        frame[p],frame[q]=a,b
        signs.add((min(a,b),max(a,b),int(np.sign(delta))))
        seams+=max(abs(i-j) for i,j in zip(p,q))>1
    check(len(signs)==9 and seams>0,'Pair/sign/seam coverage')
    spin=frame.astype(int)-1
    for axis in range(3):
        length=next((k for k in range(1,L//2+1) if 5*sum(spin[p]*spin[near(p,axis,k)] for p in vs)<sum(spin[p]**2 for p in vs)),None)
        check(length==obs['axial'][axis],'Axial integer crossing')
    path=[run(worker,Path(out)/name,L,.4,0,[0,1,3],chunk=chunk) for name,chunk in [('split',31),('wide',15000)]]
    check(path[0]['rows']==path[1]['rows'] and path[0]['rows'][-1]['accepted']<path[0]['rows'][-1]['selected'],'Rejection and continuation')
    print('All nine pair/sign combinations, periodic edges, direct lengths and chunk-continuation passed')
