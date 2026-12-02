"""Fixed E03 sampling design. Concentrations use all lattice sites."""
import math


def production():
    cases=[]
    def group(group_id, c, nb, nv, ratio, copies):
        n=4*c**3
        pa=1/ratio if nb else 1.
        # A uniformly mixed starting state is stationary on the attempted clock.
        # Hops/MCS from the undirected FCC bond population under uniform fixed counts.
        expected=2*nv*((n-nb-nv)*pa+nb)/(n-1)
        mcs=math.ceil(65536*nv/expected)
        group=len(cases)
        for r in range(copies):
            cases.append(dict(id=f"{group_id}_s{r+1:02d}",group=group_id,cells=c,B=nb,V=nv,
                              ratio=ratio,replica=r+1,initial_seed=430000+group*100+r,
                              seed=740000+group*100+r,mcs=mcs))
    for ratio in (10,100):
        for nb in (10,25,50,100,200,350,450):
            group(f"r{ratio}_B{nb:03d}",5,nb,1,ratio,6)
    group("pureA",5,0,1,1,6)
    group("pureB",5,499,1,1,6)
    group("diluteA",8,0,1,1,4)
    for ratio in (10,100):
        group(f"large_r{ratio}",8,410,4,ratio,4)
    return cases


def long_checks():
    cases=[]
    for nb in (200,450):
        mean_rate=2*((499-nb)/100+nb)/499
        for r in range(4):
            cases.append(dict(id=f"long_B{nb}_s{r+1:02d}",group=f"long_B{nb}",cells=5,B=nb,V=1,
                              ratio=100,replica=r+1,initial_seed=2100000+100*nb+r,
                              seed=2400000+100*nb+r,mcs=math.ceil(1048576/mean_rate)))
    return cases
