"""Density contours and a Taubin algebraic circle fit in lattice coordinates."""
from collections import deque
import contourpy
import numpy as np

def cap(profile,plane=1.5,cut=2.,level=.5):
    nx,nz=profile.shape
    lines=contourpy.contour_generator(x=np.arange(nx),y=np.arange(nz),z=profile.T).lines(level)
    candidates=[]
    for line in lines:
        pts=line[line[:,1]>=plane+cut]
        if len(pts)>=9 and np.ptp(pts[:,0])>=5 and np.ptp(pts[:,1])>=2:
            candidates.append(pts)
    if not candidates: return None
    pts=max(candidates,key=lambda v: np.ptp(v[:,0])*np.ptp(v[:,1]))
    # Marching squares may split an upper arc at the closed contour's starting vertex;
    # use all retained native contour vertices with equal weight.
    X,Y=(pts-pts.mean(axis=0)).T;Z=X*X+Y*Y;mean=Z.mean()
    _,_,vt=np.linalg.svd(np.column_stack(((Z-mean)/(2*np.sqrt(mean)),X,Y)),full_matrices=False)
    A,B,C=vt[-1];A/=2*np.sqrt(mean)
    if abs(A)<1.e-10: return None
    center=pts.mean(axis=0)-np.array([B,C])/(2*A)
    radius=np.sqrt(mean+(B*B+C*C)/(4*A*A))
    cosine=(plane-center[1])/radius
    if abs(cosine)>=1: return None
    rms=np.sqrt(np.mean((np.linalg.norm(pts-center,axis=1)-radius)**2))
    if not pts[:,0].min()<center[0]<pts[:,0].max(): return None
    return dict(angle=float(np.degrees(np.arccos(cosine))),cx=float(center[0]),cz=float(center[1]),
                radius=float(radius),rms=float(rms),points=pts.tolist())
def ridge(frame):
    """Largest six-connected liquid cluster, tested by lifting edges through periodic images."""
    mask=frame==1
    nx,ny,nz=mask.shape; occupied=set(map(tuple,np.argwhere(mask).tolist()))
    best=None
    while occupied:
        start=occupied.pop();winding=[False]*2;pos={start:(0,0)};q=deque([start])
        while q:
            p=q.popleft()
            for k in range(3):
                for sign in (-1,1):
                    end=list(p);end[k]=(end[k]+sign)%mask.shape[k];end=tuple(end)
                    if not mask[end]: continue
                    u=list(pos[p])
                    if k<2:u[k]+=sign
                    if end in pos:
                        for d in (0,1): winding[d]|=u[d]!=pos[end][d]
                    else: occupied.remove(end);pos[end]=tuple(u);q.append(end)
        if best is None or len(pos)>best[0]:
            coords=np.array(list(pos))
            best=(len(pos),winding,int(coords[:,2].max()),int(coords[:,2].min()),len(np.unique(coords[:,0])),coords)
    count,(wx,wy),zt,zb,xwidth,coords=best
    # Contact may be at the top or side of a protruding wall cell.
    adjacent=(frame==2).copy();adjacent[:,:,-1]=False
    main=np.zeros_like(mask);main[tuple(coords.T)]=True
    touches=any(np.any(main & np.roll(adjacent,d,k)) for d in (-1,1) for k in range(3))
    return dict(major=count,wrap_x=bool(wx),wrap_y=bool(wy),clear_lid=zt<nz-2,ztop=zt,zbottom=zb,
                xgap=nx-xwidth,wall_contact=bool(touches))

def density(frame,recenter):
    d=np.mean(frame==1,axis=1)
    moment=np.dot(d.sum(axis=1),np.exp(2j*np.pi*np.arange(len(d))/len(d)))
    x=float(np.angle(moment)*len(d)/(2*np.pi)%len(d))
    shift=int(np.rint((len(d)-1)/2-x)) if recenter else 0
    return np.roll(d,shift,axis=0),x
