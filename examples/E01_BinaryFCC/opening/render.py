"""Draw E01's large FCC specimens from saved occupations; the worker is never invoked."""
import argparse
import csv
import hashlib
from itertools import product
import json
from pathlib import Path
import platform
import sys
import time

import matplotlib
import numpy as np
from PIL import Image, ImageDraw, ImageFont, __version__ as pillow_version

# Physics uses unshifted periodic half-grid coordinates. The rendering is a single
# canonical cell and the displayed sphere radius is smaller than the FCC contact radius.
A_NM = 0.5
RADIUS_A = 0.32
CAMERA = (-52.0, 24.0)
COL = 1072
MARGIN = 22
SS = 1.4
SECTION = 900
BOND_RGB = np.array([
    (79,76,89),(46,81,171),(34,108,193),(23,136,198),
    (20,155,167),(28,169,129),(77,175,84),(139,184,63),
    (192,196,48),(241,204,49),(246,160,40),(229,98,42),(197,48,54),
], dtype=np.uint8)
COLORS = {
    "primary": (("#f7f7f4","#eef5fa","#fbf1ed"),"#ffffff","#223338","#49616a","#697f86"),
    "neutral": (("#ffffff",)*3,"#ffffff","#1c292d","#45575d","#718189"),
    "slate": (("#202b30","#1b2c3a","#35282b"),"#1e272c","#f2f2eb","#d4dde0","#8fa4aa"),
}
PERIODIC_STEPS = [v for v in product((-1,0,1), repeat=3) if sum(i*i for i in v)==2]

def require(ok, message):
    if not ok:
        raise ValueError(message)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

def peak_mib():
    if sys.platform=="win32":
        import ctypes
        from ctypes import wintypes
        class Memory(ctypes.Structure):
            _fields_=[("cb",wintypes.DWORD),("faults",wintypes.DWORD)]+[
                (k,ctypes.c_size_t) for k in ("peak_ws","ws","pp","p","np","n","pf","ppf")]
        memory=Memory()
        memory.cb=ctypes.sizeof(memory)
        get_info=ctypes.windll.psapi.GetProcessMemoryInfo
        get_info.argtypes=[wintypes.HANDLE,ctypes.POINTER(Memory),wintypes.DWORD]
        if get_info(wintypes.HANDLE(-1),ctypes.byref(memory),memory.cb):
            return round(memory.peak_ws/2**20,2)
    else:
        import resource
        divisor=2**20 if sys.platform=="darwin" else 1024
        return round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/divisor,2)
    return None

def sites_and_counts(labels, dim):
    """Fixed FCC site IDs map to even-parity half-grid positions with z varying fastest."""
    require(dim>0 and dim%2==0 and labels.size==dim**3//2, "Wrong half-grid size")
    require(np.all(labels<=1),"Expected binary A/B codes")
    ids=np.flatnonzero(labels==0).astype(np.int32)
    x=ids//(dim*dim//2)
    y=(ids//(dim//2))%dim
    z=2*(ids%(dim//2))+((x+y)%2)
    counts=np.zeros(len(ids),np.uint8)
    for dx,dy,dz in PERIODIC_STEPS:
        neighbour=(((x+dx)%dim)*dim+(y+dy)%dim)*(dim//2)+((z+dz)%dim)//2
        counts+=labels[neighbour]
    pos=np.column_stack((x,y,z)).astype(np.float32)
    return pos,counts

def load_frame(directory, target):
    metadata=json.loads((directory/"resolved.json").read_text(encoding="utf-8-sig"))
    expected_kbt={"A20_T050":0.5,"A20_T100":1.0}[directory.name]
    require(metadata["run"]["kBT"]==expected_kbt and metadata["run"]["variation"]=="binary_nn"
            and metadata["run"]["clock"]=="mean_mcs","Condition or solver differs from E01")
    lattice=metadata["lattice"]
    require(lattice["preset"]=="fcc" and lattice["boundary"]=="periodic" and
            lattice["site_id_formula"]=="(x * ny + y) * (nz // 2) + z // 2", "Unsupported geometry")
    dims=lattice["dimensions"]
    n=lattice["site_count"]
    require(dims==[dims[0]]*3,"Expected cubic cell")
    with (directory/"observations.csv").open(newline="",encoding="utf-8-sig") as stream:
        obs=next(r for r in csv.DictReader(stream) if int(r["target_mcs"])==target)
    with (directory/"occupations.u8").open("rb") as stream:
        stream.seek(int(obs["frame_offset_bytes"]))
        raw=stream.read(n)
    require(len(raw)==n,"Incomplete occupation frame")
    if target==0:
        require(sha(raw)==metadata["initial"]["site_ordered_u8_sha256"],"Wrong common start")
    return np.frombuffer(raw,np.uint8),dims[0],obs

def font(size,bold=False):
    f=Path(matplotlib.get_data_path())/"fonts/ttf"/("DejaVuSans-Bold.ttf" if bold else "DejaVuSans.ttf")
    return ImageFont.truetype(str(f),size)

def projection(cell):
    az,el=np.deg2rad(CAMERA)
    forward=np.array((np.cos(el)*np.cos(az),np.cos(el)*np.sin(az),np.sin(el)))
    right=np.cross((0,0,1),forward)
    right/=np.linalg.norm(right)
    up=np.cross(forward,right)
    basis=np.stack((right,-up,forward)).astype(np.float32)
    corners=(np.array(list(product([0,cell],repeat=3)),dtype=np.float32)-cell/2)@basis.T
    scale=(COL-2*MARGIN-18)/np.ptp(corners[:,0])
    h=int(np.ceil(np.ptp(corners[:,1])*scale+2*MARGIN+18))
    return basis,corners,scale,h

def volume(coords, degree, cell):
    """Project all A sites, preserving occlusion analytically for disjoint equal spheres."""
    basis,corners,scale,h=projection(cell)
    width,height=round(COL*SS),round(h*SS)
    center=np.array([(width-1)/2,(height-1)/2],dtype=np.float32)
    # Intersections with non-overlapping equal spheres lie in their centre-depth
    # order along any ray intersecting both. Keep nearest eligible centre per pixel.
    require(2*RADIUS_A < 1/np.sqrt(2),"Sphere overlap would invalidate depth ordering")
    pos=((coords*0.5-cell/2)@basis.T)*(scale*SS)
    pos[:,:2]+=center
    order=np.argsort(pos[:,2],kind="stable")
    pos=pos[order]
    degree=degree[order]
    rad=RADIUS_A*scale*SS
    ix,iy=np.floor(pos[:,:2]).astype(np.int32).T
    fx,fy=(pos[:,:2]-np.column_stack((ix,iy))).astype(np.float32).T
    base=iy*width+ix
    owner=np.full(width*height,-1,np.int32)
    rank=np.arange(len(pos),dtype=np.int32)
    ext=int(np.ceil(rad))
    require(ix.min()>ext and ix.max()+ext<width and iy.min()>ext and iy.max()+ext<height,
            "Sphere clipped by projection")
    for dy in range(-ext,ext+2):
        limit=rad**2-(dy-fy)**2
        for dx in range(-ext,ext+2):
            valid=(dx-fx)**2<=limit
            pixel=base[valid]+dy*width+dx
            np.maximum.at(owner,pixel,rank[valid])
    rgba=np.zeros((height,width,4),np.uint8)
    # Surface normals are evaluated at pixel centres. The recorded palette is
    # unchanged for both temperature conditions; shallow shading supplies depth.
    flat=rgba.reshape(-1,4)
    for start in range(0,len(owner),130000):
        stop=min(len(owner),start+130000)
        occupied=np.flatnonzero(owner[start:stop]>=0)+start
        who=owner[occupied]
        nx=(occupied%width-pos[who,0])/rad
        ny=(occupied//width-pos[who,1])/rad
        nz=np.sqrt(np.clip(1-nx*nx-ny*ny,0,1))
        illum=np.maximum(0,-0.43*nx-0.58*ny+0.69*nz)
        shade=0.76+0.28*illum
        flat[occupied,:3]=np.clip(BOND_RGB[degree[who]]*shade[:,None],0,255).astype(np.uint8)
        flat[occupied,3]=255
    # Box segments cross the same z-tested opaque specimens, including on the rear faces.
    box=corners*scale*SS
    box[:,:2]+=center
    for i in range(8):
        for bit in (1,2,4):
            j=i^bit
            if j<i: continue
            start,end=box[i],box[j]
            n=int(2*np.linalg.norm(end[:2]-start[:2]))+1
            line=start+(end-start)*np.linspace(0,1,n,dtype=np.float32)[:,None]
            xy=np.rint(line[:,:2]).astype(int)
            for ox,oy in ((0,0),(1,0),(0,1)):
                x,y=xy[:,0]+ox,xy[:,1]+oy
                who=owner[y*width+x]
                radius_z=np.sqrt(np.clip(rad**2-(x-pos[who,0])**2-(y-pos[who,1])**2,0,None))
                front=(who<0)|(line[:,2]>=pos[who,2]+radius_z)
                rgba[y[front],x[front]]=(129,144,148,220)
    return Image.fromarray(rgba).resize((COL,h),Image.Resampling.LANCZOS),float(scale)

def section(coords,degree,cell):
    side=SECTION
    zoom=2
    im=Image.new("RGBA",(side*zoom,side*zoom))
    draw=ImageDraw.Draw(im)
    selected=coords[:,2]==cell
    # Lower-left origin, x to right and y upwards. Wrap the few sphere sections
    # extending into the adjacent image across a periodic edge.
    rad=RADIUS_A*side*zoom/cell
    pts=coords[selected,:2]*(0.5*side*zoom/cell)
    for (x,y),d in zip(pts,degree[selected]):
        y=side*zoom-y
        for px in (x,x-side*zoom,x+side*zoom):
            if px+rad<0 or px-rad>side*zoom: continue
            for py in (y,y-side*zoom,y+side*zoom):
                if py+rad<0 or py-rad>side*zoom: continue
                draw.ellipse((px-rad,py-rad,px+rad,py+rad),fill=tuple(BOND_RGB[d])+(255,))
    return im.resize((side,side),Image.Resampling.LANCZOS),selected

def portable_panel(labels,dim,obs):
    t0=time.perf_counter()
    pos,d=sites_and_counts(labels,dim)
    hist=np.bincount(d,minlength=13)
    # Every AB edge has one A endpoint. Summing these unlike degrees counts it once.
    total=int(hist@np.arange(13))
    if obs is not None:
        require(total==int(obs["unlike_edges"]) and len(d)==int(obs["count_0"]), "Frame/scalar mismatch")
    v,scale=volume(pos,d,dim//2)
    sl,mask=section(pos,d,dim//2)
    rec=dict(sites=len(labels),displayed_a=len(d),unlike_bonds=total,open_degree_histogram=hist.tolist(),
             section_z_nm=dim*A_NM/4,section_site_capacity=dim**2//2,section_A=int(np.sum(mask)),
             section_open_degree_histogram=np.bincount(d[mask],minlength=13).tolist(),
             occupation_sha256=sha(labels.tobytes()),elapsed_seconds=round(time.perf_counter()-t0,4))
    if obs is not None:
        rec.update(target_mcs=int(obs["target_mcs"]),reached_mcs=float(obs["actual_mcs"]))
    return v,sl,scale,rec

def scale_bar(draw,left,y,pixels,label,ink):
    end=left+round(pixels)
    draw.line((left,y,end,y),fill=ink,width=5)
    for x in (left,end):
        draw.line((x,y-8,x,y+8),fill=ink,width=4)
    draw.text(((left+end)/2,y+9),label,font=font(33),fill=ink,anchor="mt")

def compose(panels,cell,variant,target,pilot=False):
    col_bg,page,ink,muted,edge=COLORS[variant]
    vh=panels[0][0].height
    vtop=125
    vbar=vtop+vh+8
    sy=vbar+90
    bar2=sy+SECTION+20
    key=bar2+88
    w=COL*3
    im=Image.new("RGB",(w,key+143),page)
    draw=ImageDraw.Draw(im)
    length=5 if cell*A_NM>=24 else 2
    for j,(v,sl,scale,record) in enumerate(panels):
        left=j*COL
        bg=col_bg[j]
        draw.rectangle((left+3,0,left+COL-4,key-10),fill=bg)
        main=("Common initial configuration","Cold endpoint","Warm endpoint")[j]
        if pilot and j: main="Initial frame (render pilot)"
        sub=("0 mean MCS",f"T* = 0.5   ·   {target:,} mean MCS",f"T* = 1.0   ·   {target:,} mean MCS")[j]
        if pilot: sub="0 mean MCS"
        draw.text((left+COL/2,23),main,font=font(48,True),fill=ink,anchor="mt")
        draw.text((left+COL/2,80),sub,font=font(38),fill=muted,anchor="mt")
        im.paste(v,(left,vtop),v)
        sx=left+(COL-SECTION)//2
        # The true planar section is backed by the same temperature treatment.
        draw.rectangle((sx-2,sy-2,sx+SECTION+1,sy+SECTION+1),fill=edge)
        draw.rectangle((sx,sy,sx+SECTION-1,sy+SECTION-1),fill=bg)
        im.paste(sl,(sx,sy),sl)
        scale_bar(draw,left+(COL-length/A_NM*scale)/2,vbar,length/A_NM*scale,f"{length} nm",ink)
        scale_bar(draw,left+(COL-length/A_NM*SECTION/cell)/2,bar2,length/A_NM*SECTION/cell,
                  f"{length} nm",ink)
    draw.text((w/2,key+5),"Unlike nearest neighbours of each A site",font=font(37,True),fill=ink,anchor="mt")
    unit=103
    start=(w-13*unit)//2
    for d,c in enumerate(BOND_RGB):
        x=start+d*unit
        draw.rounded_rectangle((x+4,key+62,x+unit-4,key+93),radius=3,fill=tuple(c),
                               outline=edge if variant=="slate" else None,width=1)
        draw.text((x+unit/2,key+100),str(d),font=font(32),fill=ink,anchor="mt")
    return im

def checks():
    # Test the FCC ordering / all 13 colour classes, including twelve geometrically
    # distinct neighbours, by planting 0..12 B neighbours about one A across seams.
    dim=8
    center=0
    neighbours=[(((dx%dim)*dim+dy%dim)*(dim//2)+(dz%dim)//2) for dx,dy,dz in PERIODIC_STEPS]
    require(len(set(neighbours))==12,"Expected twelve distinct neighbours")
    for k in range(13):
        lab=np.zeros(dim**3//2,np.uint8)
        lab[neighbours[:k]]=1
        xyz,deg=sites_and_counts(lab,dim)
        require(np.array_equal(xyz[0],[0,0,0]) and deg[center]==k,"Periodic class error")

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    source=parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--runs",type=Path,help="Directory with full A20_T050 and A20_T100 records")
    source.add_argument("--initial-sites",type=Path,help="Measure a one-frame render pilot on the authoritative sites.csv")
    parser.add_argument("--target",type=int,default=30000)
    parser.add_argument("--output",type=Path,required=True,help="New output directory")
    args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=False)
    checks()
    t0=time.perf_counter()
    if args.initial_sites:
        lab=np.loadtxt(args.initial_sites,delimiter=",",skiprows=1,usecols=4,dtype=np.uint8)
        dim=int(round((2*len(lab))**(1/3)))
        panel=portable_panel(lab,dim,None)
        panels=[panel]*3
        target=0
    else:
        target=args.target
        init,dim,obs=load_frame(args.runs/"A20_T050",0)
        warm,dim2,_=load_frame(args.runs/"A20_T100",0)
        require(dim==dim2 and np.array_equal(init,warm),"Two initial frames differ")
        panels=[portable_panel(init,dim,obs)]
        for name in ("A20_T050","A20_T100"):
            frame,dim2,row=load_frame(args.runs/name,target)
            require(dim==dim2,"Two geometries differ")
            panels.append(portable_panel(frame,dim,row))
    images={}
    for variant in ("primary",):
        im=compose(panels,dim//2,variant,target,args.initial_sites is not None)
        dest=args.output/(variant+".png")
        im.save(dest,compress_level=7)
        images[dest.name]={"sha256":sha(dest.read_bytes()),"pixels":list(im.size)}
        del im
    mode="single initial frame pilot" if args.initial_sites else (
        "main study" if target==30000 else "bounded saved-frame pilot")
    record=dict(mode=mode,
                frames=[p[3] for p in (panels[:1] if args.initial_sites else panels)],
                illustrative_lattice_constant_nm=A_NM,cell_edge_nm=dim*A_NM/2,
                projected_sphere_radius_in_a=RADIUS_A,orthographic_camera_azimuth_elevation=CAMERA,
                display_origin_shift_in_a=[0,0,0],palette_rgb=BOND_RGB.tolist(),
                projection_pixels_per_a=panels[0][2],section_pixels_per_a=SECTION/(dim//2),
                comparisons="Each class at a corner from 0 to 12 with periodic wrapping; native scalar and inventory when available",
                elapsed_seconds=round(time.perf_counter()-t0,4),peak_process_working_set_MiB=peak_mib(),
                images=images,software=dict(python=platform.python_version(),numpy=np.__version__,
                Pillow=pillow_version,matplotlib=matplotlib.__version__))
    (args.output/"render_receipt.json").write_text(json.dumps(record,indent=2)+"\n",encoding="utf-8")
    print(f"{record['mode']}: {len(panels[0][3]['open_degree_histogram'])} classes; {record['elapsed_seconds']} s; "
          f"{record['peak_process_working_set_MiB']} MiB peak; {panels[0][3]['displayed_a']} A sites")

if __name__=="__main__":
    main()
