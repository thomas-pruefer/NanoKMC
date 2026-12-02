"""Recover both coloured data polylines from the accepted manuscript, Figure 4."""
import csv
import hashlib
from pathlib import Path
import re
import sys
from pypdf import PdfReader

def extract(pdf,out):
    if hashlib.sha256(Path(pdf).read_bytes()).hexdigest()!='887d2204288556cba8a9de59481ec3f26fbb186e0f55a5948606d55a1956aed8': raise ValueError('Expected accepted manuscript')
    src=PdfReader(pdf).pages[4]['/Resources']['/XObject']['/Im3'].get_data().decode('ascii',errors='replace')
    with Path(out).open('x',newline='') as f:
        writer=csv.writer(f);writer.writerow(('wall','form_x','form_y','attraction','degrees'))
        for label,color in [('smooth','0.8941 0.102 0.1098'),('rough','0.2157 0.4941 0.7216')]:
            path=src.split(color+' RG',1)[1].split('S ',1)[0]
            xy=re.findall(r'([\d.]+) ([\d.]+) [ml]\b',path)
            if len(xy)!=9: raise ValueError('Expected nine figure vertices')
            for xs,ys in xy:
                x,y=float(xs),float(ys)
                writer.writerow((label,x,y,.2+.8*(x-53.27837)/(202.1006-53.27837),150*(y-37.94968)/(188.27512-37.94968)))
if __name__=='__main__':extract(sys.argv[1],sys.argv[2])
