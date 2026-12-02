"""Draw the study from compact measured tables and representative occupation frames."""
import csv,math
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from measure import SOLVERS,check

NAMES=dict(zip(SOLVERS,('Classical','Generic','BinaryNN','Partial-Filter','Rate-Category','Exact-Class')))
COLORS=dict(zip(SOLVERS,('#556582','#3b8c83','#1b6080','#b86541','#875475','#99712a')))
GROUPS={'Selection':['Selection'],'Structural test':['StructuralTest'],'Energy / accept':['EnergyAcceptance'],
        'Exchange':['Exchange'],'Local upkeep':['Affected','Refresh','AffectedRefresh'],'Other':['Other']}
INK=['#426684','#74a8b9','#d78e4c','#a64654','#459182','#b9bec5','#e2dfda']
def rows(path):
    with path.open(newline='') as f:return list(csv.DictReader(f))

def morphology(labels):
    """Orthographic sphere projection in half-cell coordinates, lit from upper left."""
    xyz=np.indices((32,32,32)).reshape(3,-1).T
    xyz=xyz[xyz.sum(axis=1)%2==0]
    a=np.full((32,32,32),2,np.uint8);a[tuple(xyz.T)]=labels
    unlike=np.zeros(a.shape,np.uint8)
    for dx in (-1,0,1):
        for dy in (-1,0,1):
            for dz in (-1,0,1):
                if dx*dx+dy*dy+dz*dz==2:unlike+=np.roll(a,(dx,dy,dz),(0,1,2))==1
    points=xyz[labels==0];category=np.digitize(unlike[tuple(points.T)],[1,4,8])
    look=np.array([.56,-.74,.374]);look/=np.linalg.norm(look)
    side=np.cross([0,0,1],look);side/=np.linalg.norm(side);up=np.cross(look,side)
    size=840;scale=17.4
    def project(p):
        p=p-15.5
        return np.stack((size/2+scale*(p@side),size/2-scale*(p@up)),axis=-1)
    img=Image.new('RGB',(size,size),'#f7f7f2')
    box=ImageDraw.Draw(img)
    for i in range(8):
        start=np.array([32*((i>>k)&1)-.5 for k in range(3)])
        for k in range(3):
            if (i>>k)&1:continue
            end=start.copy();end[k]+=32
            box.line([tuple(project(start)),tuple(project(end))],fill='#b9c5c3',width=2)
    radius=.69*scale
    n=int(np.ceil(radius))+1
    u,v=np.meshgrid(np.arange(-n,n+1)/radius,np.arange(-n,n+1)/radius)
    rr=u*u+v*v;z=np.sqrt(np.clip(1-rr,0,1));light=np.maximum(0,-.46*u-.51*v+.72*z)
    sprites=[]
    for base in [(41,64,78),(42,122,126),(233,178,83),(209,100,61)]:
        rgb=np.array(base)[None,None,:]*(.48+.55*light[:,:,None])+30*light[:,:,None]**15
        alpha=np.clip((1-np.sqrt(rr))*radius+.5,0,1)*255
        sprites.append(Image.fromarray(np.dstack((rgb.clip(0,255),alpha)).astype('uint8'),'RGBA'))
    centers=np.rint(project(points)).astype(int)
    for i in np.argsort(points@look,kind='stable'):
        x,y=centers[i];sprite=sprites[category[i]]
        img.paste(sprite,(x-n,y-n),sprite)
    return img

def hero(ref,out):
    with np.load(ref/'specimen.npz') as data:
        frames=data['labels'];ts=data['targets']
        inds=[0,1,len(ts)-1]
        fig,axes=plt.subplots(1,3,figsize=(13,4.6))
        for ax,i in zip(axes,inds):
            ax.imshow(morphology(frames[i]));ax.set_axis_off()
            ax.set_title(f'{ts[i]:,} MCS',fontsize=12,weight='medium')
    fig.legend(handles=[Patch(color=c,label=t) for c,t in zip(['#29404e','#2a7a7e','#e9b253','#d1643d'],['0','1–3','4–7','8–12'])],
        title='B neighbours per displayed A site',loc='lower center',ncol=4,frameon=False,bbox_to_anchor=(.5,-.01))
    fig.subplots_adjust(left=.01,right=.99,wspace=.02,bottom=.15,top=.93)
    fig.savefig(out/'demixing.png',bbox_inches='tight',pad_inches=.05);plt.close(fig)

def phase_chart(ref,out):
    coverage=rows(ref/'coverage.csv');p=rows(ref/'phases.csv')
    primary=[r for r in coverage if r['condition']=='A20_T050']
    solvers=[s for s in SOLVERS if any(r['solver']==s for r in primary)]
    fig,ax=plt.subplots(figsize=(10.7,4.35))
    names=list(GROUPS)+['Low support / unallocated'];maxval=max(float(r['active_s']) for r in primary)
    for j,s in enumerate(solvers):
        r=next(r for r in primary if r['solver']==s)
        parts={n:0. for n in names};parts[names[-1]]=float(r['unallocated_s'])
        for phase in (v for v in p if v['id']==r['id']):
            label=next(k for k,values in GROUPS.items() if phase['phase'] in values)
            if phase['status']!='supported':label=names[-1]
            if phase['seconds']:parts[label]+=float(phase['seconds'])
        left=0.
        for color,label in zip(INK,names):
            width=parts[label]
            ax.barh(j,width,left=left,height=.63,color=color);left+=width
        check(math.isclose(left,float(r['active_s']),abs_tol=1e-8),'Bar and elapsed time disagree')
        ax.text(left+.014*maxval,j,f'{left:.2f} s',va='center',fontsize=9)
    ax.set_yticks(range(len(solvers)),[NAMES[s] for s in solvers]);ax.invert_yaxis()
    ax.set_xlabel('Instrumented advancement time (s)');ax.set_xlim(0,maxval*1.12)
    ax.grid(axis='x',alpha=.14);ax.set_axisbelow(True)
    fig.legend(handles=[Patch(color=c,label=t) for c,t in zip(INK,names)],loc='lower center',ncol=4,frameon=False)
    fig.subplots_adjust(left=.14,bottom=.28,right=.97,top=.97)
    fig.savefig(out/'phase-time.png',bbox_inches='tight');plt.close(fig)

def evolution(ref,out):
    seg=[r for r in rows(ref/'segments.csv') if r['condition']=='A20_T050']
    ph=[r for r in rows(ref/'segment_phases.csv') if r['condition']=='A20_T050']
    fig,(ax,bx)=plt.subplots(1,2,figsize=(11.8,4.3),gridspec_kw={'width_ratios':[1.45,1]})
    for s in SOLVERS:
        group=sorted((r for r in seg if r['solver']==s),key=lambda r:int(r['segment']))
        rates=[int(r['proposals'])/(float(r['end_mcs'])-float(r['start_mcs'])) for r in group]
        ax.plot(range(4),rates,'o-',color=COLORS[s],label=NAMES[s],lw=3.0 if s=='generic' else 1.6,ms=8 if s=='generic' else 4.5)
    ax.set_yscale('log');ax.set_xticks(range(4),['0–1','1–5','5–15','15–30']);ax.set_xlabel('Scheduled interval (thousand MCS)')
    ax.set_ylabel('Selected proposals per reached MCS');ax.grid(axis='y',alpha=.17,which='both')
    changes=np.full((6,3),np.nan)
    for i,s in enumerate(SOLVERS):
        for j,k in enumerate(('Selection','Energy / accept','Local upkeep')):
            shares=[]
            for window in ((1,2),(4,)):
                intervals=[r for r in seg if r['solver']==s and int(r['segment']) in window]
                parts=[r for r in ph if r['solver']==s and int(r['segment']) in window and r['phase'] in GROUPS[k] and r['applicable']=='True']
                hits=sum(int(r['hits']) for r in parts)
                measured=sum(float(r['seconds']) for r in parts if r['seconds'])
                span=sum(float(r['active_seconds']) for r in intervals)
                supported=hits>=20 and all(int(r['hits'])>0 for r in intervals)
                shares.append(measured/span if supported else None)
            if None not in shares:changes[i,j]=100*(shares[1]-shares[0])
    lim=max(5,np.nanmax(np.abs(changes)))
    from matplotlib.colors import LinearSegmentedColormap
    cmap=LinearSegmentedColormap.from_list('change',['#447a92','#f5f2e7','#b56447']);cmap.set_bad('#ededeb')
    bx.imshow(changes,vmin=-lim,vmax=lim,cmap=cmap,aspect='auto')
    bx.set_xticks(range(3),['Selection','Energy / accept','Upkeep']);bx.tick_params(axis='x',labelsize=9)
    bx.set_yticks(range(6),[NAMES[s] for s in SOLVERS]);bx.set_title('Late minus early share (percentage points)',fontsize=10,pad=8)
    for i,j in np.ndindex(changes.shape):
        v=changes[i,j];bx.text(j,i,'—' if np.isnan(v) else ('0' if abs(v)<.5 else f'{v:+.0f}'),ha='center',va='center',color='white' if abs(v)>lim*.75 else '#30383b')
    fig.legend(*ax.get_legend_handles_labels(),loc='lower center',ncol=6,frameon=False,fontsize=9)
    fig.subplots_adjust(left=.09,right=.99,top=.9,bottom=.26,wspace=.47)
    fig.savefig(out/'changing-work.png',bbox_inches='tight');plt.close(fig)

def runtime(ref,out):
    data=rows(ref/'production.csv');raw=rows(ref/'runs.csv')
    fig,axes=plt.subplots(2,2,figsize=(10.5,6.65),sharex=True,sharey=True)
    lo=max(float(r['end_to_end_s_max']) for r in data)*1.05
    for ax,c,title in zip(axes.flat,('A20_T050','A20_T100','A40_T050','A40_T100'),('20% A · T* = 0.5','20% A · T* = 1','40% A · T* = 0.5','40% A · T* = 1')):
        for i,s in enumerate(SOLVERS):
            r=next(v for v in data if (v['condition'],v['solver'])==(c,s))
            for shift,field,marker in [(-.12,'native_s','o'),(.12,'end_to_end_s','D')]:
                vals=[float(v[field]) for v in raw if (v['group'],v['condition'],v['solver'])==('A',c,s)]
                ax.hlines(i+shift,min(vals),max(vals),color=COLORS[s],lw=2)
                ax.scatter(vals,[i+shift]*3,color=COLORS[s],s=7)
                ax.plot(float(r[field+'_median']),i+shift,marker,ms=5,mfc=COLORS[s] if shift<0 else 'white',mec=COLORS[s])
        ax.set_title(title,fontsize=11);ax.grid(axis='x',alpha=.16);ax.set_xlim(0,lo);ax.set_ylim(5.55,-.55)
        ax.set_yticks(range(6),[NAMES[s] for s in SOLVERS])
    fig.supxlabel('Time for 30,000 common MCS (s)',y=.091,fontsize=11)
    fig.legend(handles=[Line2D([],[],marker=m,ls='',mfc=fill,color='#445463',label=t) for m,fill,t in [('o','#445463','Native evolution'),('D','white','End to end')]],loc='lower center',ncol=2,frameon=False)
    fig.subplots_adjust(left=.13,right=.99,bottom=.17,top=.95,hspace=.25,wspace=.1)
    fig.savefig(out/'ordinary-runtime.png',bbox_inches='tight');plt.close(fig)

def draw(ref,out):
    ref=Path(ref);out=Path(out);out.mkdir(parents=True,exist_ok=False)
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'savefig.dpi':145})
    hero(ref,out);phase_chart(ref,out)
    if (ref/'production.csv').is_file():evolution(ref,out);runtime(ref,out)
