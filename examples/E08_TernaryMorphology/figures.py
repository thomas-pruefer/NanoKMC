"""Render exterior faces and midplanes of the saved cubes at the same scale."""
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import Affine2D
from matplotlib.colors import to_rgb,ListedColormap
from matplotlib.patches import Patch
COL=['#e6ad48','#e4ede9','#146785']
INK=['#485d9a','#b35443','#267961']

def draw(ref,lit,out):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    if not json.loads((Path(ref)/'completion.json').read_bytes())['complete']:
        raise ValueError('Incomplete selected-clock cohort')
    spec=np.load(Path(ref)/'specimens.npz')
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':160})
    fig,axes=plt.subplots(2,3,figsize=(10,5.9),gridspec_kw={'height_ratios':[1.55,1]})
    for j,key in enumerate(('1','4','8')):
        a=spec[key];ax=axes[0,j]
        faces=[(a[:,0,:].T,(1,-.43,0,1,-1,.43),.91),(a[-1,:,:].T,(1,.43,0,1,0,0),.78),(a[:,:,-1].T,(1,-.43,1,.43,-1,1.43),1.)]
        for face,matrix,shade in faces:
            palette=ListedColormap(np.array([to_rgb(c) for c in COL])*shade)
            coords=np.linspace(0,1,len(face)+1)
            ax.pcolormesh(coords,coords,face,cmap=palette,vmin=-.5,vmax=2.5,shading='flat',
                          edgecolors='none',antialiased=False,transform=Affine2D.from_values(*matrix)+ax.transData)
        ax.set(xlim=(-1.035,1.035),ylim=(-.035,1.90),aspect='equal',title=f'{10*int(key)}% solvent')
        ax.axis('off'); axes[1,j].imshow(a[:,:,len(a)//2].T,origin='lower',cmap=ListedColormap(COL),vmin=0,vmax=2,interpolation='nearest');axes[1,j].axis('off')
    fig.legend(handles=[Patch(color=c,label=t) for c,t in zip(COL,['Polymer −','Solvent','Polymer +'])],loc='lower center',ncol=3,frameon=False)
    fig.subplots_adjust(bottom=.095,top=.95,left=.02,right=.98,hspace=.04,wspace=.04)
    fig.savefig(out/'solvent-domains.png');plt.close(fig)
    with (Path(ref)/'growth.csv').open() as f: rows=list(csv.DictReader(f))
    with Path(lit).open() as f: paper=list(csv.DictReader(f))
    sizes=sorted({int(r['L']) for r in rows})
    fig,ax=plt.subplots(1,3,figsize=(11.2,3.8),sharey=True,layout='constrained')
    for j,c in enumerate((.1,.4,.8)):
        p=[r for r in paper if float(r['c'])==c]
        ax[j].scatter([float(r['iteration']) for r in p],[float(r['R']) for r in p],s=15,facecolors='none',edgecolors='#919aa0',label='Published, 128³')
        for idx,l in enumerate(sizes):
            sub=[r for r in rows if int(r['L'])==l and float(r['c'])==c and float(r['iteration'])>0]
            t=sorted({float(r['iteration']) for r in sub})
            ys=[[float(r['R']) for r in sub if float(r['iteration'])==v and r['R']] for v in t]
            if not any(ys): continue
            nrep=len({r['rep'] for r in sub})
            full=[len(y)==nrep for y in ys]
            vals=[np.mean(y) if ok else np.nan for y,ok in zip(ys,full)]
            ax[j].plot(t,vals,'o-' if idx==0 else 'x--',ms=4,color=INK[j] if idx==0 else '#443e45',label=f'NanoKMC, {l}³')
            if nrep>1:
                ax[j].fill_between(t,[min(y) if ok else np.nan for y,ok in zip(ys,full)],
                                  [max(y) if ok else np.nan for y,ok in zip(ys,full)],color=INK[j],alpha=.2)
            for x,y,ok in zip(t,ys,full):
                if y and not ok:
                    ax[j].scatter(x,np.mean(y),marker='D',s=44,facecolors='white',edgecolors=INK[j],zorder=5,label=f'{len(y)} of {nrep} defined')
        ax[j].set(xscale='log',yscale='log',xlabel='Paper iterations',title=f'{int(100*c)}% solvent');ax[j].grid(alpha=.16);ax[j].legend(fontsize=8,frameon=False)
    ax[0].set_ylabel('Domain length R (sites)');fig.savefig(out/'domain-growth.png');plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(9,3.55),layout='constrained')
    for j,c in enumerate((.1,.4,.8)):
        sub=[r for r in rows if float(r['c'])==c and int(r['L'])==sizes[0]]
        for k,field in enumerate(('polymer_contacts','H')):
            ts=sorted({float(r['iteration']) for r in sub})
            ys=[np.mean([float(r[field])/sizes[0]**3 for r in sub if float(r['iteration'])==t]) for t in ts]
            axes[k].plot(ts,ys,'.-',color=INK[j],label=f'{int(100*c)}%')
    for ax,y in zip(axes,['Direct polymer contacts / site','Energy / site (J)']):
        ax.set(xscale='symlog',xlabel='Paper iterations',ylabel=y);ax.grid(alpha=.18)
    axes[0].legend(title='Solvent',frameon=False);fig.savefig(out/'contact-energy.png');plt.close(fig)

    cube=spec['8'].astype(int)-1
    norm=np.sum(cube*cube)
    fig,ax=plt.subplots(figsize=(7,3.8),layout='constrained')
    for k,color in enumerate(INK):
        lag=np.arange(len(cube)//2+1)
        g=np.array([np.sum(cube*np.roll(cube,n,k))/norm for n in lag])
        ax.plot(lag,g,color=color,label='xyz'[k])
        crossed=np.flatnonzero(g<.2)
        if len(crossed): ax.scatter(crossed[0],g[crossed[0]],s=55,edgecolors='white',color=color,zorder=4)
    ax.axhline(.2,color='#787d79',ls=':',lw=1.3)
    ax.set(xlabel='Axial separation (sites)',ylabel='Spin correlation G',xlim=(0,lag[-1]))
    ax.legend(title='Axis',frameon=False);fig.savefig(out/'axial-length.png');plt.close(fig)
