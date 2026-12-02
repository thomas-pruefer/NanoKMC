"""Recover blue 1.00 eV triangle centres from the original arXiv v2 vector PDF."""
import csv
from pathlib import Path
from surface import require,sha

PDF_SHA="0ce18e55e958eb9d8507adc11969e1ca22506da9afa8845305f9110ca8149829"


def extract(pdf,out):
    from pypdf import PdfReader
    require(sha(pdf)==PDF_SHA,"Calibration expects arXiv:1303.1044v2")
    ops=PdfReader(pdf).pages[3].get_contents().operations
    readings=[]
    # Printed tick coordinates in original path units (tenths of a PDF point).
    # Main x: R=1 to 10^12. Main y: 1e-6 to 1e-2. Inset x: 1e4 to 1e12.
    for name,i,x0,xspan,xlog,dxlog,y0,yspan,ylog,dylog in [
        ("islands",5105,892.355,2833.21-892.355,0,12,6015.93,7096.91-6015.93,-6,4),
        ("monomers",6946,1343.42,1825.93-1343.42,4,8,6468.71,6777.53-6468.71,-4,4)]:
        require(ops[i][1]==b"RG" and list(ops[i][0])==[0,0,1],"Expected blue symbol series")
        i+=1
        while [cmd for _,cmd in ops[i:i+6]]==[b"m",b"l",b"l",b"l",b"h",b"S"]:
            pts=[tuple(map(float,args)) for args,_ in ops[i:i+3]]
            x,y=[sum(axis)/3 for axis in zip(*pts)]
            r=10**(xlog+dxlog*(x-x0)/xspan)
            density=10**(ylog+dylog*(y-y0)/yspan)
            # Keep nearest bracketing points as well as the reported fit range.
            if 2.e4<=r<=2.e7:
                readings.append(dict(series=name,R=r,density=density,x_path=x,y_path=y))
            i+=6
    require(min(sum(row["series"]==s for row in readings) for s in ("islands","monomers"))>=8,"Too few markers")
    with out.open("x",newline="") as stream:
        writer=csv.DictWriter(stream,readings[0],lineterminator="\n")
        writer.writeheader()
        writer.writerows(readings)


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("pdf",type=Path)
    p.add_argument("output",type=Path)
    a=p.parse_args()
    extract(a.pdf,a.output)
