"""Draw the observed ridge, source-curve comparison and fitted density contours."""
import csv
import json
from collections import deque
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap,to_rgb
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from analysis import summarize

C=['#14677b','#a84f38']
def major_mask(a):
    s=set(map(tuple,np.argwhere(a==1).tolist()));largest=[]
    while s:
        v=s.pop();q=deque([v]);part=[v]
        while q:
            v=q.popleft()
            for k in range(3):
                for sign in (-1,1):
                    j=list(v);j[k]=(j[k]+sign)%a.shape[k];j=tuple(j)
                    if j in s: s.remove(j);q.append(j);part.append(j)
        if len(part)>len(largest):largest=part
    mask=np.zeros(a.shape,bool);mask[tuple(np.array(largest).T)]=True
    return mask

def specimen(ax,frame):
    liquid=major_mask(frame);sub=(frame==2).copy();sub[:,:,-1]=False
    scene=np.where(liquid,2,sub.astype(int))
    corners=np.array([[0,0],[1,0],[1,1],[0,1]])
    faces=[];colors=[]
    for k,sign,shade in [(0,1,.84),(0,-1,.87),(1,1,.78),(1,-1,.90),(2,1,1.)]:
        dim=[d for d in range(3) if d!=k]
        exposed=scene!=0
        neighbour=np.roll(scene,-sign,axis=k);outer=[slice(None)]*3;outer[k]=-1 if sign==1 else 0
        neighbour[tuple(outer)]=0
        exposed&=neighbour==0
        origin=np.argwhere(exposed)
        if not len(origin):continue
        xyz=np.repeat(origin[:,None,:],4,axis=1).astype(float)-.5
        xyz[:,:,k]+=int(sign>0);xyz[:,:,dim[0]]+=corners[:,0];xyz[:,:,dim[1]]+=corners[:,1]
        colors.extend(np.where((scene[tuple(origin.T)]==2)[:,None],np.array(to_rgb('#269ca7')),np.array(to_rgb('#d3b797')))*shade)
        faces.extend(xyz)
    ax.add_collection3d(Poly3DCollection(faces,facecolors=colors,edgecolors=(.15,.22,.21,.15),linewidth=.13))
    nx,ny,nz=frame.shape;top=min(nz-1,19)
    ax.set(xlim=(-1,nx),ylim=(-1,ny),zlim=(-1,top))
    ax.set_box_aspect((nx,ny,top),zoom=1.28);ax.view_init(22,-66);ax.set_proj_type('ortho');ax.set_axis_off()

def draw(ref,lit,out):
    ref=Path(ref);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    spec=np.load(ref/'specimens.npz')
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':160})
    if 'smooth_frame' in spec:
        fig=plt.figure(figsize=(9,3.3))
        for i,k in enumerate(('smooth','rough')):
            ax=fig.add_subplot(1,2,i+1,projection='3d');specimen(ax,spec[k+'_frame']);ax.set_title(k.capitalize())
        fig.savefig(out/'quick-ridges.png',bbox_inches='tight');plt.close(fig);return
    keys=['smooth_3_0','smooth_7_0','rough_7_0']
    fig=plt.figure(figsize=(12,3.35))
    for j,(name,title) in enumerate(zip(keys,['Smooth · 0.3','Smooth · 0.7','Rough · 0.7'])):
        ax=fig.add_subplot(1,3,j+1,projection='3d')
        specimen(ax,spec[name+'_frame']);ax.set_title(title,pad=-2)
    fig.subplots_adjust(left=.01,right=.99,top=.95,bottom=.01,wspace=.02)
    fig.savefig(out/'liquid-ridges.png',bbox_inches='tight',pad_inches=.05);plt.close(fig)
    # The 3D axis reserves space for numerical axes, although this plate hides
    # them. Keep one small gutter between the headings and the actual specimens.
    from PIL import Image
    path=out/'liquid-ridges.png'
    with Image.open(path) as src:
        pixels=np.asarray(src.convert('RGB'))
    active=np.flatnonzero((pixels.min(axis=2)<235).any(axis=1))
    gap=int(np.argmax(np.diff(active)))
    if active[gap+1]-active[gap]>25:
        panel=np.concatenate((pixels[max(0,active[0]-8):active[gap]+1],
                             np.full((16,pixels.shape[1],3),255,np.uint8),
                             pixels[active[gap+1]:min(len(pixels),active[-1]+13)]))
        Image.fromarray(panel).save(path)

    with (ref/'results.csv').open() as f: rows=list(csv.DictReader(f))
    with Path(lit).open() as f: paper=list(csv.DictReader(f))
    fig,ax=plt.subplots(figsize=(8.4,4.2),layout='constrained')
    for rough,label in enumerate(('smooth','rough')):
        rr=[r for r in paper if r['wall']==label]
        ax.plot([float(r['attraction']) for r in rr],[float(r['degrees']) for r in rr],color=C[rough],ls='--',lw=1.5,label='Published '+label)
        for attr in (.3,.5,.7,.9):
            s=summarize(rows,rough,attr)
            if np.isfinite(s['angle']):
                ax.errorbar(attr+(-.006 if rough==0 else .006),s['angle'],yerr=s['se'],color=C[rough],fmt='o' if not rough else 's',mfc=C[rough] if s['stable'] else 'white',ms=7,capsize=3)
    handles,_=ax.get_legend_handles_labels()
    if any(int(r['equilibrium']) for r in rows):
        handles.append(Line2D([],[],marker='o',color='black',linestyle='',label='Equilibrium supported (3°)'))
    handles.append(Line2D([],[],marker='o',mfc='white',color='black',linestyle='',label='Geometry-valid finite-time estimate'))
    ax.legend(handles=handles,frameon=False,fontsize=9,ncol=2);ax.set(xlabel=r'Wall attraction $\epsilon_{wl}/\epsilon_{ll}$',ylabel='Contact angle (degrees)',xlim=(.17,1.02),ylim=(-3,177));ax.grid(alpha=.15)
    fig.savefig(out/'contact-angle.png');plt.close(fig)
    fits=json.loads((ref/'fits.json').read_text())
    fig,axes=plt.subplots(2,1,figsize=(8,5.1),sharex=True,layout='constrained')
    cmap=LinearSegmentedColormap.from_list('liquid',['#fbfcfa','#bededd','#147784'])
    for ax,key,title in zip(axes,keys[1:],['Smooth','Rough']):
        d=spec[key+'_density'];fit=fits[key];nx,nz=d.shape
        im=ax.imshow(d.T,origin='lower',extent=(-.5,nx-.5,-.5,nz-.5),vmin=0,vmax=1,interpolation='nearest',cmap=cmap)
        ax.contour(d.T,levels=[.5],colors='#222c31',linewidths=1.1)
        theta=np.linspace(0,2*np.pi,500);x=fit['cx']+fit['radius']*np.cos(theta);z=fit['cz']+fit['radius']*np.sin(theta)
        z[z<1.5]=np.nan
        ax.plot(x,z,'--',color='#ce5b36',lw=1.7)
        if title=='Smooth':
            angle=np.deg2rad(fit['angle'])
            left=fit['cx']-fit['radius']*np.sin(angle)
            ax.plot([left,left+6*np.cos(angle)],[1.5,1.5+6*np.sin(angle)],color='#47394c',lw=1.4)
            arc=np.linspace(0,angle,60)
            ax.plot(left+2.6*np.cos(arc),1.5+2.6*np.sin(arc),color='#47394c',lw=1.1)
            ax.text(left+3.1*np.cos(angle/2),1.5+3.1*np.sin(angle/2),r'$\theta$',color='#47394c',va='center')
        ax.axhline(1.5,color='#857565',lw=1);ax.set(title=title,ylabel=r'$z/\sigma$',ylim=(0,16),xlim=(0,nx-1))
    axes[-1].set_xlabel(r'$x/\sigma$');fig.colorbar(im,ax=axes,label='Liquid occupancy',shrink=.75)
    fig.savefig(out/'density-contours.png');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(9,3.55),sharey=True,layout='constrained')
    with (ref/'window_fits.csv').open() as f: wins=list(csv.DictReader(f))
    for ax,label in zip(axes,['smooth','rough']):
        for r in rows:
            if not r['run'].startswith(label+'_7_'):continue
            series=sorted((int(w['end']),float(w['angle']) if w['angle'] else np.nan) for w in wins if w['run']==r['run'])
            t,y=zip(*series)
            ax.plot(np.asarray(t)/1000,y,'o-',color=C[int(r['shape']=='wide')],alpha=.77,ms=3)
        ax.set(xlabel='Window end (thousand MCS)',title=label.capitalize());ax.grid(axis='y',alpha=.16)
    axes[0].set_ylabel('Fitted contact angle (degrees)')
    axes[1].legend(handles=[Line2D([],[],color=C[i],label=n) for i,n in enumerate(['Tall start','Wide start'])],frameon=False)
    fig.savefig(out/'start-relaxation.png');plt.close(fig)
