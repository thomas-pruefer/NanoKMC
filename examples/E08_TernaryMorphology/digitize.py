"""Recover filled marker coordinates from the published Figure 14 left vector panel."""
import csv
import hashlib
from pathlib import Path
import re
import sys
from pypdf import PdfReader

def extract(pdf,out):
    if hashlib.sha256(Path(pdf).read_bytes()).hexdigest()!='682d927e68dcefd1a06b9a82d37fdd67b7ed387b2d82ea18866f68d9335f61f6':
        raise ValueError('Expected the published handoff PDF')
    stream=PdfReader(pdf).pages[18]['/Resources']['/XObject']['/Fm41'].get_data().decode('ascii',errors='replace')
    number=r'(-?[\d.]+)'
    with Path(out).open('x',newline='') as f:
        writer=csv.writer(f);writer.writerow(('c','form_x','form_y','iteration','R'))
        for c,col in ((.1,'0 0 1'),(.4,'1 0 0'),(.8,'0 1 0')):
            part=re.split(r'\n[01] [01] [01] scn',stream.split(col+' scn',1)[1])[0]
            if c==.1:
                raw=re.findall(' '.join([number]*4)+r' re\nf',part)
                xy=[(float(x)+float(w)/2,float(y)+float(h)/2) for x,y,w,h in raw]
            else:
                pat=r'1 0 0 1 '+number+' '+number+r' cm\s+0 0 m\n'
                pat+=r'0 -[\d.]+ (-[\d.]+) -[\d.]+ -[\d.]+ 0 c' if c==.4 else r'[\d.]+ ([\d.]+) l\n'
                xy=[(float(x)+(float(d)/2 if c==.4 else 2.435),float(y)+(float(d)/3 if c==.8 else 0)) for x,y,d in re.findall(pat,part)]
            if len(xy)<20: raise ValueError(('marker count',c,len(xy)))
            for x,y in xy:
                t=1000*10**((x-51.33665)/(102.560995-51.33665))
                R=5*2**((y-31.543005)/(68.104155-31.543005))
                writer.writerow((c,x,y,t,R))
if __name__=='__main__': extract(sys.argv[1],sys.argv[2])
