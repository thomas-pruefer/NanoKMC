"""Independent scalar Hamiltonian, native pocket equilibrium and cap-angle checks."""
import itertools
import json
from pathlib import Path
import subprocess
import numpy as np
from angles import cap
from wetting import geometry,prepare,run,check,VECTORS,WEIGHT

def qualify(worker,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=False)
    dims=(9,6,12);nx,ny,nz=dims
    points=list(np.ndindex(dims))
    allv=[d for d in itertools.product((-1,0,1),repeat=3) if any(d)]
    def nbr(p,d): return tuple((p[k]+d[k])%dims[k] for k in range(3))
    def w(v): return {1:1,2:.3,3:.05}[sum(i*i for i in v)]
    pairs=sorted({tuple(sorted((p,nbr(p,v)))) for p in points for v in allv})
    ix={p:i for i,p in enumerate(points)}
    ends=np.array([(ix[p],ix[q]) for p,q in pairs]); weights=np.array([w(tuple(min(abs(x-y),n-abs(x-y)) for x,y,n in zip(p,q,dims))) for p,q in pairs])
    check(len(pairs)==13*len(points) and len({nbr((1,1,1),v) for v in allv})==26,'Shell multiplicity')
    rng=np.random.default_rng(952);counts={}
    for rough in (False,True):
        h,wall,phi=geometry(dims,rough,94100,.7)
        field=np.zeros(dims)
        for p in points:
            if wall[p]:continue
            for v in allv:
                x,y,z=nbr(p,v)
                if z<=h[x,y]:field[p]-=.7*w(v)
        check(np.allclose(phi,field) and np.all(phi[:,:,-2]==0),'Pit, sidewall, lid and seam fields')
        if not rough: check(np.allclose(phi[:,:,2],-.7*12/5) and np.all(phi[:,:,3:]==0),'Flat wall')
        a=(rng.random(dims)<.43)&~wall
        def total():
            b=a.ravel()
            return -np.sum(weights*(b[ends[:,0]]&b[ends[:,1]]))+np.sum(field*a)
        H=total()
        for p in points:
            for d in ((1,0,0),(0,1,0),(0,0,1)):
                q=nbr(p,d)
                if wall[p] or wall[q] or a[p]==a[q]:continue
                origin,dest=(p,q) if a[p] else (q,p)
                def interaction(i,omit):
                    return sum(w(v)*a[j] for v in allv if (j:=nbr(i,v))!=omit)
                delta=interaction(origin,dest)-interaction(dest,origin)+phi[dest]-phi[origin]
                a[p],a[q]=a[q],a[p]
                check(abs(total()-H-delta)<1.e-9,'Independent total and local change')
                a[p],a[q]=a[q],a[p]
                tag='lid' if max(p[2],q[2])==nz-2 else ('lateral seam' if any(abs(x-y)>1 for x,y in zip(p,q)) else ('wall' if min(p[2],q[2])<=3 else 'bulk'))
                counts[tag]=counts.get(tag,0)+1
        check(not np.any(~wall[:,:,0]) and not np.any(~wall[:,:,-1]),'Closed seam')
    gx,gz=np.indices((100,55)); synthetic=[]
    for theta in (40,75,105,140):
        radius=25.;plane=1.5;cz=plane-radius*np.cos(np.deg2rad(theta))
        density=1/(1+np.exp((np.hypot(gx-50,gz-cz)-radius)*3))
        density[gz<plane]=0
        fit=cap(density);check(fit and abs(fit['angle']-theta)<.7,'Synthetic Taubin angle')
        synthetic.append(fit['angle'])
    first=run(worker,out/'split',dims,True,.7,0,9,'wide',[0,15,30])
    last=run(worker,out/'whole',dims,True,.7,0,9,'wide',[0,30])
    n=int(np.prod(dims))
    check((out/'split/run/occupations.u8').read_bytes()[-n:]==(out/'whole/run/occupations.u8').read_bytes()[-n:] and first['accepted']==last['accepted'] and first['selected']==last['selected'],'Observation-invariant endpoint')
    # A single liquid hops between A and B. A second liquid is immobile
    # because every first neighbour is blocked. It couples diagonally to B.
    pocket=out/'pocket';inputs=pocket/'input'
    prepare(inputs,dims,False,.7,7,9,'wide',18000,list(range(0,18001,5)))
    A=(3,2,4);B=(4,2,4);fixed=(5,3,4)
    state=np.full(dims,2,dtype=np.uint8);state[A]=state[fixed]=1;state[B]=0
    (inputs/'sites.csv').write_text('site_id,species\n'+''.join(f'{i},{v}\n' for i,v in enumerate(state.ravel())))
    (inputs/'site.dat').write_text('4 2 4 1 1.0\n')
    proc=subprocess.run([str(Path(worker).resolve()),'case',str(inputs.resolve()/'case.toml'),'--output',str((pocket/'run').resolve())],capture_output=True)
    check(proc.returncode==0,proc.stderr.decode(errors='replace'))
    frames=np.fromfile(pocket/'run/occupations.u8',np.uint8).reshape((-1,*dims))
    block=frames[1:,B[0],B[1],B[2]].reshape(24,-1).mean(axis=1)
    exact=1/(1+np.exp(.7));se=block.std(ddof=1)/np.sqrt(len(block))
    check(abs(block.mean()-exact)<5*se and np.all(frames[:,fixed[0],fixed[1],fixed[2]]==1),'Native shell/field detailed balance')
    result=dict(local_checks=counts,synthetic_angles=synthetic,pocket_fraction=float(block.mean()),expected=exact,block_se=se)
    (out/'checks.json').write_text(json.dumps(result,indent=2));print(result,flush=True)
