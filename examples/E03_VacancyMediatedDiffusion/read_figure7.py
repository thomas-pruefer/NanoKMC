"""Read plotted symbol centres from journal PDF p. 84 using its vector coordinates."""
import argparse
import csv
import hashlib
from pathlib import Path


def extract(pdf,output):
    from pypdf import PdfReader
    pdfhash=hashlib.sha256(pdf.read_bytes()).hexdigest()
    if pdfhash != SOURCE_SHA256:
        raise ValueError("This calibration requires the specified publisher PDF")
    state=(0,0,(0,0,0))
    stack=[]
    path=[]
    points=[]
    for args,op in PdfReader(pdf).pages[23].get_contents().operations:
        x,y,color=state
        if op==b"q":
            stack.append(state)
        elif op==b"Q":
            state=stack.pop()
        elif op==b"cm":
            a,b,c,d,tx,ty=map(float,args)
            if (a,b,c,d)!=(1,0,0,1):
                raise ValueError("Unexpected coordinate transformation")
            state=(x+tx,y+ty,color)
        elif op==b"rg":
            state=(x,y,tuple(map(float,args)))
        elif op in (b"m",b"l",b"c",b"re"):
            path.append((op,list(map(float,args))))
        elif op in (b"S",b"f"):
            marker=None
            if op==b"f" and len(path)==1 and path[0][0]==b"re":
                left,base,w,h=path[0][1]
                if 2.3<w<2.6 and 2.3<h<2.6:
                    marker=("B" if min(color)>.9 else "A",x+left+w/2,y+base+h/2)
            if op==b"S" and [o for o,_ in path]==[b"m"]+[b"c"]*4:
                # The four Bezier quadrants touch their geometric extrema.
                coords=[xy for _,args in path for xy in zip(args[::2],args[1::2])]
                xx,yy=zip(*coords)
                if 2.3<max(xx)-min(xx)<2.6:
                    marker=("V",x+(min(xx)+max(xx))/2,y+(min(yy)+max(yy))/2)
            if marker:
                sp,mx,my=marker
                ratio,x0,y0,dx,dy=(10,163.304,495.618,161.574,113.86) if my>480 else (100,163.387,341.229,161.573,113.861)
                points.append([ratio,sp,round((mx-x0)/dx,5),round((my-y0)/dy,5),round(mx,4),round(my,4)])
            path=[]
    with output.open("x",encoding="ascii",newline="") as stream:
        w=csv.writer(stream,lineterminator="\n")
        w.writerow(["ratio","species","x_B","factor","pdf_x_pt","pdf_y_pt"])
        w.writerows(sorted(points))


SOURCE_SHA256="8be5211ac3a3771cc01ac869e8b514a3cb1863188f2d9f15482882cadbc3ca2f"
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    extract(a.pdf,a.output)
