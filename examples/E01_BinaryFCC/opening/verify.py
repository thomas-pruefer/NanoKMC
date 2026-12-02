"""Check E01 open-bond colours independently on the dense periodic doubled grid."""
import argparse
import hashlib
from itertools import product
import json
from pathlib import Path

import numpy as np
from PIL import Image

from render import BOND_RGB, load_frame, sites_and_counts

def require(test, label):
    if not test:
        raise ValueError(label)

def grid_count(labels, dim):
    # Enumerate even parity by slicing eight sublattices; x, then y, then z.
    mask=np.zeros((dim,dim,dim),dtype=bool)
    for i,j,k in product((0,1),repeat=3):
        if (i+j+k)%2==0:
            mask[i::2,j::2,k::2]=True
    grid=np.full(mask.shape,255,np.uint8)
    grid[mask]=labels
    b=grid==1
    # In each of the xy, yz and zx planes there are four diagonal neighbours.
    count=np.zeros(grid.shape,np.uint8)
    for p,q in ((0,1),(1,2),(2,0)):
        for a,b_shift in product((-1,1),repeat=2):
            count+=np.roll(b,(a,b_shift),axis=(p,q))
    return grid,count

def checks(directory, receipt):
    report=[]
    for case,row in zip(("A20_T050","A20_T050","A20_T100"),receipt["frames"]):
        labels,dim,_=load_frame(directory/case,row["target_mcs"])
        grid,c=grid_count(labels,dim)
        is_a=grid==0
        xyz,classes=sites_and_counts(labels,dim)
        require(np.array_equal(xyz,np.argwhere(is_a)), "A coordinates or order")
        require(np.array_equal(classes,c[is_a]),"Any site colour differs")
        length=dim//2
        codes=c[:,:,length][is_a[:,:,length]]
        h=np.bincount(codes,minlength=13).tolist()
        require(row["section_open_degree_histogram"]==h,"Independent section differs")
        require(row["open_degree_histogram"]==np.bincount(c[is_a],minlength=13).tolist(),"Independent volume differs")
        require(row["occupation_sha256"]==hashlib.sha256(labels.tobytes()).hexdigest(),"Frame digest differs")
        report.append({"case":case,"target_mcs":row["target_mcs"],"A_sites_matched":len(classes),
                       "section_A_sites_matched":len(codes),"AB_edges_recounted":int(c[is_a].sum())})
    return report

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",type=Path,required=True)
    parser.add_argument("--figures",type=Path,required=True)
    parser.add_argument("--output",type=Path,required=True,help="New verification JSON file")
    args=parser.parse_args()
    receipt=json.loads((args.figures/"render_receipt.json").read_text(encoding="utf-8-sig"))
    require(receipt["palette_rgb"]==BOND_RGB.tolist() and len(set(map(tuple,BOND_RGB)))==13,"Palette entries")
    modes={n.replace(".png","") for n in receipt["images"]}
    require(modes=={"primary"},"Expected primary style")
    for name,item in receipt["images"].items():
        image=args.figures/name
        require(hashlib.sha256(image.read_bytes()).hexdigest()==item["sha256"],"Image digest: "+name)
        with Image.open(image) as im:
            require(list(im.size)==item["pixels"],"Image dimensions")
            im.verify()
    report=checks(args.runs,receipt)
    result={"checks":report,"method":"Dense periodic 3D grid and axis-plane rolls; compare positions and all colours to site-ID lookup",
            "compared_colour_classes":13,"verified_images":sorted(receipt["images"])}
    with args.output.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2)
        f.write("\n")
    print(f"Matched {sum(r['A_sites_matched'] for r in report):,} displayed A sites to full 3D degrees")

if __name__=="__main__":
    main()
