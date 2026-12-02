"""Recount an archived FCC exchange and draw the physical model and Wigner–Seitz interface."""
import argparse
import hashlib
import itertools
import json
import math
import os
from pathlib import Path
import random
import tempfile

import numpy as np


EXAMPLE = Path(__file__).resolve().parents[1]
A_COLOUR, B_COLOUR = "#BC552A", "#456E86"
INK, SUB, RULE, TEAL, MINT = "#192F38", "#48616A", "#CCD7D8", "#237579", "#C6E3D9"
PAPER = "#FFFEFA"


def require(condition, label):
    if not condition:
        raise ValueError(label)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_witness():
    """Reconstruct the initial k=5 lattice and the archived hypothetical exchange."""
    w = json.loads((EXAMPLE/"reference/exchange_witness.json").read_text(encoding="utf-8"))
    coords = np.array([p for p in itertools.product(range(32), repeat=3) if sum(p)%2 == 0])
    ids = {tuple(p):i for i,p in enumerate(coords)}
    labels = np.ones(len(coords),dtype=np.uint8)
    labels[random.Random(71020).sample(range(len(coords)),3277)] = 0
    donor, partner = w["donor_site"], w["acceptor_site"]
    swapped = labels.copy()
    swapped[[donor,partner]] = labels[[partner,donor]]
    for i,codes,field in ((donor,labels,"source_shell_before"),(partner,swapped,"destination_shell_after")):
        for r in w[field]:
            j=ids[tuple((coords[i]+r["offset"]) % 32)]
            require(j==r["site_id"] and "AB"[codes[j]]==r["label"], "Recorded neighbour mismatch")
    offsets = [d for d in itertools.product((-1,0,1),repeat=3) if np.dot(d,d)==2 and d>(0,0,0)]
    for codes,field in ((labels,"H_before"),(swapped,"H_after_hypothetical_swap")):
        like=0
        for delta in offsets:
            adjacent=np.array([ids[tuple(p)] for p in (coords+delta)%32])
            like += int(np.count_nonzero(codes == codes[adjacent]))
        require(-.5*like==w[field], "Whole-crystal exchange energy mismatch")
    require(w["H_after_hypothetical_swap"]-w["H_before"]==w["delta"], "Swap energy mismatch")
    return w


def fcc_polyhedron(a):
    """Intersect the bisector half-spaces of all FCC sites up to distance a."""
    coords = np.array([p for p in itertools.product(range(-2, 3), repeat=3)
                       if sum(p) % 2 == 0 and 0 < np.dot(p, p) <= 4], dtype=float)*(a/2)
    offsets = (coords*coords).sum(axis=1)/2
    vertices = []
    for indices in itertools.combinations(range(len(coords)), 3):
        normals = coords[list(indices)]
        if abs(np.linalg.det(normals)) < 1e-12*a**3:
            continue
        v = np.linalg.solve(normals, offsets[list(indices)])
        if np.all(coords @ v <= offsets + 1e-10*a*a):
            vertices.append(v)
    vertices = np.unique(np.round(np.array(vertices)/a, 11), axis=0)*a
    require(len(vertices) == 14, "Expected 14 distinct vertices")
    require(np.max(np.linalg.norm(vertices, axis=1)) <= (0.5+1e-10)*a,
            "An omitted, more distant site could cut this polyhedron")
    faces = []
    for normal, offset in zip(coords, offsets):
        polygon = vertices[np.isclose(vertices @ normal, offset, rtol=0, atol=1e-10*a*a)]
        if len(polygon) < 3:
            continue
        n = normal/np.linalg.norm(normal)
        center = polygon.mean(axis=0)
        first = (polygon[0]-center)/np.linalg.norm(polygon[0]-center)
        second = np.cross(n, first)
        rel = polygon-center
        polygon = polygon[np.argsort(np.arctan2(rel@second, rel@first))]
        area = 0.5*np.linalg.norm(np.cross(polygon, np.roll(polygon, -1, axis=0)).sum(axis=0))
        require(len(polygon) == 4, "Expected a rhombic face")
        sides = np.linalg.norm(np.roll(polygon, 1, axis=0)-polygon, axis=1)
        require(np.allclose(sides, sides[0]), "Face side lengths disagree")
        faces.append((normal, polygon, float(area)))
    require(len(faces) == 12, "Expected 12 finite faces")
    areas = np.array([area for _, _, area in faces])
    # Each face with the origin defines a pyramid. The bisector distance is |r|/2.
    volume = float(sum(area*np.linalg.norm(n)/6 for n, _, area in faces))
    require(np.allclose(areas, a*a/(4*math.sqrt(2)), rtol=1e-12), "Face area mismatch")
    require(math.isclose(volume, a**3/4, rel_tol=1e-12), "Cell volume mismatch")
    return faces, {"a_nm": a, "candidate_bisector_planes": len(coords), "vertices": len(vertices),
                   "rhombic_faces": len(faces), "face_areas_nm2": areas.tolist(),
                   "cell_volume_nm3": volume}


def count_checks(a):
    """Small periodic Euclidean-distance graph independent of the frame-analysis code."""
    cells = 4
    period = 2*cells
    sites = np.array([p for p in itertools.product(range(period), repeat=3) if sum(p)%2 == 0])
    sep = (sites[:, None, :]-sites[None, :, :]+cells)%period-cells
    linked = (sep*sep).sum(axis=2) == 2
    require(np.all(linked.sum(axis=1)==12), "FCC coordination on test graph")
    u, v = np.nonzero(np.triu(linked, 1))
    require(len(u)==6*len(sites), "Wrong total undirected bonds")
    shell = {tuple(p) for p in (sites[linked[0]])} | {(0,0,0)}
    index = {tuple(p):i for i,p in enumerate(sites)}
    motifs = [
        ("one_A", {(0,0,0)}, 12, 0), ("A_dimer_across_face", {(0,0,0),(7,7,0)}, 22, 0),
        ("filled_shell_plus_remote_monomer", shell | {(4,4,4)}, 96, 84),
        ("periodic_001_slab", {tuple(p) for p in sites if p[2]<cells}, 16*cells*cells, 16*cells*cells),
    ]
    outputs = {}
    for name, occupied, expected, resolved_expected in motifs:
        A = np.zeros(len(sites), dtype=bool)
        A[[index[p] for p in occupied]] = True
        cut = int(np.count_nonzero(A[u] != A[v]))
        open_bonds = np.asarray(linked[:,~A].sum(axis=1))
        require(cut == int(open_bonds[A].sum()) == int(linked[~A][:,A].sum()) == expected,
                f"Bond count for {name}")
        unseen = set(map(int, np.flatnonzero(A)))
        contributions = []
        while unseen:
            first = unseen.pop()
            members = [first]
            for i in members:
                new = unseen.intersection(np.flatnonzero(linked[i]))
                unseen.difference_update(new)
                members.extend(new)
            contributions.append((len(members), int(open_bonds[members].sum())))
        at_least_12 = sum(q for size, q in contributions if size >= 12)
        require(at_least_12 == resolved_expected, f"Resolved contribution for {name}")
        outputs[name] = dict(A_sites=int(A.sum()), undirected_AB=cut,
                             faces_by_component=sorted(contributions), AB_from_size_at_least_12=at_least_12,
                             total_area_nm2=cut*a**2/(4*math.sqrt(2)))
    return outputs


def project(points, eye):
    eye = np.array(eye, dtype=float)
    eye /= np.linalg.norm(eye)
    horizontal = np.cross([0,0,1.], eye)
    horizontal /= np.linalg.norm(horizontal)
    return np.asarray(points) @ np.column_stack((horizontal, np.cross(eye,horizontal), eye))


def diagram(fig, pos, limits=(-.92,.92,-.88,.88)):
    ax=fig.add_axes(pos,facecolor=PAPER)
    ax.set(xlim=limits[:2], ylim=limits[2:])
    ax.set_aspect("equal")
    ax.axis("off")
    return ax


def text(fig,x,y,s,size=12,weight="normal",color=INK,**kw):
    fig.text(x,y,s,fontsize=size,weight=weight,color=color,va="center",**kw)


def model_geometry(ax, shell=False):
    if shell:
        pts=np.array([(0,0,0)]+[p for p in itertools.product((-1,0,1),repeat=3) if np.dot(p,p)==2])*.5
        pairs=[(0,j) for j in range(1,len(pts))]
        colors=[INK]+[TEAL]*12
    else:
        pts=np.vstack((np.array(list(itertools.product((-.5,.5),repeat=3))),np.eye(3)*.5,-np.eye(3)*.5))
        pairs=[(i,j) for i,j in itertools.combinations(range(8),2) if np.linalg.norm(pts[i]-pts[j])==1]
        colors=["#798F99"]*8+[TEAL]*6
    xyz=project(pts,(1.27,-1.92,1.13))
    for i,j in pairs:
        ax.plot(*xyz[[i,j],:2].T,color="#92A8AD",lw=1.1,zorder=1)
    for i in np.argsort(xyz[:,2]):
        ax.scatter(*xyz[i,:2],s=(175 if shell and i==0 else 105),c=colors[i],edgecolor="white",lw=.8,zorder=3)


def layer(ax, row, dz, other):
    for entry in row:
        x,y,z = entry["offset"]
        if z!=dz:
            continue
        s = entry["label"]
        ax.scatter(x,y,s=200,c=A_COLOUR if s=="A" else B_COLOUR,edgecolor="white",lw=.8,zorder=2)
        ax.text(x,y,s,fontsize=8.7,va="center",ha="center",weight="bold",color="white",zorder=3)
        if entry["site_id"]==other:
            ax.scatter(x,y,s=282,edgecolor=INK,facecolor="none",lw=1.3,zorder=4)
    if dz == 0:
        ax.scatter(0,0,marker="D",s=136,c=A_COLOUR,edgecolor=INK,lw=1.2,zorder=2)
        ax.text(0,0,"A",fontsize=8,va="center",ha="center",weight="bold",color="white",zorder=3)


def local_plate(dest, w):
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch

    fig=plt.figure(figsize=(8,4.4),facecolor=PAPER)
    ax=diagram(fig,[.02,.08,.42,.8])
    model_geometry(ax,True)
    text(fig,.23,.92,"FCC first neighbours",15,"bold",ha="center")
    text(fig,.73,.92,"An allowed exchange",15,"bold",ha="center")
    for pos,records,other in (
        ([.51,.1,.43,.72],w["source_shell_before"],w["acceptor_site"]),):
        ax=diagram(fig,pos,limits=(-.85,.85,-.8,.8))
        offsets=np.array([[0,0,0]]+[r["offset"] for r in records],dtype=float)*.5
        xyz=project(offsets,(1.27,-1.92,1.13))
        for point in xyz[1:]:
            ax.plot([xyz[0,0],point[0]],[xyz[0,1],point[1]],color="#c5d0d0",lw=.8,zorder=1)
        for i in np.argsort(xyz[:,2]):
            label="A" if i==0 else records[i-1]["label"]
            ax.scatter(xyz[i,0],xyz[i,1],s=220,c=A_COLOUR if label=="A" else B_COLOUR,
                       edgecolor=INK if i and records[i-1]["site_id"]==other else "white",
                       linewidth=1.5,zorder=3)
            ax.text(xyz[i,0],xyz[i,1],label,color="white",weight="bold",fontsize=8,
                    ha="center",va="center",zorder=4)
        target = next(i for i, record in enumerate(records, start=1) if record["site_id"] == other)
        ax.annotate("", xy=xyz[target,:2]*.75+xyz[0,:2]*.25,
                    xytext=xyz[target,:2]*.25+xyz[0,:2]*.75,
                    arrowprops={"arrowstyle":"<->", "color":INK, "lw":1.5})
    fig.savefig(dest,dpi=205,facecolor=PAPER)
    plt.close(fig)


def interface_plate(dest, a, faces):
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    fig=plt.figure(figsize=(12,4.7),facecolor=PAPER)
    text(fig,.035,.925,"One unlike bond, one shared face",24,"bold")
    text(fig,.035,.848,"The lattice assigns each site the volume closer to it than to any other site.",13.5,color=SUB)
    text(fig,.035,.735,"Wigner–Seitz cell",15,"bold")
    text(fig,.377,.735,"The face seen square-on",15,"bold")
    text(fig,.712,.735,"Area calibration",15,"bold")
    eye=np.array([1.27,1.63,.93]); eye/=np.linalg.norm(eye)
    ax=diagram(fig,[.025,.154,.305,.525],limits=(-.60,.60,-.585,.585))
    for n,poly,_ in sorted(faces,key=lambda item: np.dot(item[0],eye)):
        intensity=np.dot(n/np.linalg.norm(n),eye)
        if intensity <=0:
            continue
        pts=project(poly/a,eye)[:,:2]
        highlight=np.allclose(n/a,[.5,.5,0])
        color=TEAL if highlight else plt.cm.BuGn(.17+.16*intensity)
        ax.add_patch(Polygon(pts,closed=True,facecolor=color,edgecolor=INK if highlight else "#789B9B",lw=1.3))
    text(fig,.035,.102,"12 congruent rhombic faces",12,color=SUB)
    ax=diagram(fig,[.373,.154,.253,.515],limits=(-.44,.44,-.34,.34))
    x,y=1/(2*math.sqrt(2)),.25
    ax.add_patch(Polygon([[-x,0],[0,y],[x,0],[0,-y]],closed=True,facecolor=MINT,edgecolor=TEAL,lw=2))
    ax.plot([-x,x],[0,0],color=TEAL,ls="--",lw=1.4)
    ax.plot([0,0],[-y,y],color=TEAL,ls="--",lw=1.4)
    ax.text(-.032,-.085,r"$a/\sqrt{2}$",fontsize=13.2,ha="right",color=INK)
    ax.text(.039,.10,r"$a/2$",fontsize=13.2,ha="left",color=INK)
    text(fig,.377,.102,"Perpendicular diagonals",12,color=SUB)
    text(fig,.712,.58,r"$A_\mathrm{face}=\frac{a^2}{4\sqrt{2}}$",20)
    text(fig,.712,.439,f"{a*a/(4*math.sqrt(2)):.5f} nm²",20,"bold",TEAL)
    text(fig,.712,.336,r"at $a$ = "+f"{a:g} nm",13,color=SUB)
    text(fig,.712,.171,r"$S_{AB}=B_{AB}\,A_\mathrm{face}$",15)
    text(fig,.712,.090,"Count each A–B bond once.",11.5,color=SUB)
    fig.savefig(dest,dpi=205,facecolor=PAPER)
    plt.close(fig)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output","--out",dest="out",type=Path,required=True,help="Fresh directory for two plates and numerical receipt")
    args=parser.parse_args()
    args.out.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory(dir=args.out) as temp:
        os.environ["MPLCONFIGDIR"]=temp
        import matplotlib
        matplotlib.use("Agg"); matplotlib.rcParams.update({"font.family":"DejaVu Sans"})
        w=read_witness()
        a=.5
        faces, shape=fcc_polyhedron(a)
        cases=count_checks(a)
        results=dict(illustrative_a_nm=a, Wigner_Seitz=shape, graph_tests=cases,
                     area_per_AB_nm2=a*a/(4*math.sqrt(2)), site_volume_nm3=a**3/4,
                     inherited_size="k=5, 16,384 sites", witness_sites=[w["donor_site"],w["acceptor_site"]],
                     witness_change=[w["species_A_before"],w["species_A_after"]], signed_change=w["delta"],
                     energy_before=w["H_before"], energy_after=w["H_after_hypothetical_swap"],
                     conditional_uphill=[math.exp(-3/t) for t in w["temperatures"]], actual_observed_event=False,
                     original_witness_input_sha256=w["inputs_sha256"])
        local_plate(args.out/"local_exchange.png",w)
        interface_plate(args.out/"interface_geometry.png",a,faces)
        results["figure_sha256"]={n:digest(args.out/n) for n in ("local_exchange.png","interface_geometry.png")}
        (args.out/"verification.json").write_text(json.dumps(results,indent=2)+"\n",encoding="utf-8")
    print("Verified 12 Voronoi faces, one primitive volume, four independent periodic motif cuts and the archived k=5 witness.")


if __name__=="__main__":
    main()
