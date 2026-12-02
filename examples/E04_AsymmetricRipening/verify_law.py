"""Independent scalar arithmetic, endpoint limits and integer thresholds for E04."""
import csv
from decimal import Decimal as D, localcontext
import math
from pathlib import Path
import subprocess
from collections import Counter
import numpy as np
from model import A, KT, W_FAST, probability
from measure import OFFSETS, xyz, site_ids, components, radii, write_csv


def check(ok,message):
    if not ok:
        raise ValueError(message)


def verify_tables(root,out,probe=None):
    rows=[]
    with localcontext() as ctx:
        ctx.prec=60
        kt=D("8.617333262e-5")*1373
        t0,t18=[(D("0.4338e-7")**2)/(12*D(x)) for x in ("0.046","0.224")]
        w18=(-D("2.59")/kt).exp()/t18
        for en in (16,24,32):
            table=root/"pilot"/f"Si_{en}"/"input"/"table.dat"
            p=np.loadtxt(table)
            check(p.shape==(19,15),"Table dimensions")
            if probe is not None:
                native={(int(q),int(d)):int(h) for q,d,h in csv.reader(
                    subprocess.check_output([str(probe.resolve()),str(table.resolve())],text=True).splitlines())}
            for q in range(19):
                a=D(q)/18
                tau=(1-a)*t0+a*t18
                ea=(1-a)*D("4.69")+a*D("2.59")
                enn=(1-a)*D(en)/100+a*D(".24")
                mobility=(-ea/kt).exp()/(tau*w18)
                for d in range(-7,8):
                    ref=mobility*min(D(1),(-d*enn/kt).exp())
                    value=float(p[q,d+7])
                    check(0<value<=1 and math.isclose(value,float(ref),rel_tol=2e-14),"Analytic law")
                    check(math.isclose(value/p[q,7-d],float((-d*enn/kt).exp()),rel_tol=8e-15),"Reverse ratio")
                    numerator,denom=value.as_integer_ratio()
                    units=(numerator<<64)//denom
                    cutoff=min((1<<64)-1,units)
                    if probe is not None:
                        check(native[q,d]==cutoff,"Production header threshold mismatch")
                    effective=D(units)/D(2**64)
                    rows.append(dict(energy0=en/100,q=q,d=d,reachable=int(abs(d)<=min(q,18-q)),
                        probability=format(value,".17g"),cutoff=cutoff,
                        relative_floor_loss=float((D.from_float(value)-effective)/D.from_float(value)),
                        relative_total_error=float(abs(effective/ref-1))))
    write_csv(out/"thresholds.csv",rows)
    return rows


def geometry_checks():
    # Pair geometry is reconstructed by Euclidean distance on an FCC half-grid,
    # independently of the twelve offsets used to traverse the frame.
    a,b=(0,0,0),(1,1,0)
    points=[(x,y,z) for x in range(-2,4) for y in range(-2,4) for z in range(-2,4)
            if (x+y+z)%2==0 and (x,y,z) not in (a,b)]
    nn=lambda u:{p for p in points if sum((x-y)**2 for x,y in zip(p,u))==2}
    l,r=nn(a),nn(b)
    check((len(l),len(r),len(l&r),len(l|r))==(11,11,4,18),"FCC union")
    # Enumerate all binary occupancies via independent counts with multiplicity.
    freq=Counter()
    for i in range(8):
        for j in range(8):
            for k in range(5):
                freq[i+j+k,i-j]+=math.comb(7,i)*math.comb(7,j)*math.comb(4,k)
    check(sum(freq.values())==2**18 and set(freq)=={(q,d) for q in range(19) for d in range(-7,8)
          if abs(d)<=min(q,18-q)},"Reachable classes")
    c=5
    boundary=site_ids([[9,9,0],[0,0,0],[4,2,0]],c)
    sizes,_,wind=components(boundary,c)
    check(sorted(sizes)==[1,2] and not wind.any(),"Periodic pair and isolated site")
    sizes,_,wind=components(site_ids([[i,i,0] for i in range(10)],c),c)
    check(list(sizes)==[10] and wind.all(),"Winding ring")
    return len(freq)
