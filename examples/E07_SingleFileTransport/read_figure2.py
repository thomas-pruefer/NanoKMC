"""Optional extraction of selected solid-line readings from Grabsch et al., arXiv v2."""
import argparse
import csv
import hashlib
from pathlib import Path
import re
import numpy as np


def extract(pdf,out):
    from pypdf import PdfReader
    if hashlib.sha256(pdf.read_bytes()).hexdigest()!="768a404f13fa1394d5f97e66288cc8e0201b33a2c711971c09cda9d8a8c54aac":
        raise ValueError("Calibration applies to arXiv:2110.09269v2 only")
    plate=PdfReader(pdf).pages[2]["/Resources"]["/XObject"]["/Im2"]
    records=[]
    for number,rho,order in [(8,.5,1),(9,.5,3),(12,.75,2),(13,.5,2),(14,.25,2)]:
        obj=plate["/Resources"]["/XObject"]["/x"+str(number)]
        while True:
            stream=obj.get_data()
            match=re.search(rb"/(x\d+) Do",stream)
            if match is None:
                break
            obj=obj["/Resources"]["/XObject"]["/"+match[1].decode()]
        if b"[] 0.0 d" not in stream:
            raise ValueError("Expected the solid simulation path")
        xy=np.array([(float(x),-float(y)) for x,y in re.findall(
            rb"([0-9.]+)\s+(-[0-9.]+)\s+[ml]\b",stream)])
        if order==2:
            x0,y0,yscale=157.586,26.367,(71.141-26.367)/.8
        else:
            x0,y0,yscale=23.434,67.598,(67.598-31.031)/.4
        v=(xy[:,0]-x0)/(97.871/3)
        ordinate=(y0-xy[:,1])/yscale
        if not np.all(np.diff(v)>0):
            raise ValueError("Nonmonotone drawn path")
        for r0 in range(1,193,12):
            vv=np.arange(r0,r0+12)/np.sqrt(6000)
            if vv[0]>=v[0] and vv[-1]<=v[-1]:
                records.append((rho,order,r0,r0+11,float(vv.mean()),float(np.mean(np.interp(vv,v,ordinate)))))
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open("x",newline="") as f:
        writer=csv.writer(f,lineterminator="\n")
        writer.writerow(["rho","order","r0","r1","v","published_solid"])
        writer.writerows(records)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    extract(a.pdf,a.output)
