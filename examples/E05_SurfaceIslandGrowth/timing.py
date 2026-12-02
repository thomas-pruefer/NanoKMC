"""Measure the interface round-trip floor with ordinary public session operations."""
import time
from pathlib import Path
import numpy as np
from validate import setup
from surface import write_json


def measure_ipc(worker,out):
    results={}
    with setup(worker,out,"calibration",8) as s:
        from nanokmc_session import Session
        operations=dict(advance=lambda:Session.advance_to(s,0),read=lambda:s.read([0]),
                        apply=lambda:s.apply([(0,0)]))
        for name,op in operations.items():
            blocks=[]
            for _ in range(9):
                start=time.perf_counter()
                for j in range(256):
                    op()
                blocks.append((time.perf_counter()-start)/256)
            results[name]=dict(median_s=float(np.median(blocks)),seconds_per_call=blocks)
    write_json(out/"roundtrips.json",results)


if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--worker",type=Path,required=True)
    a=p.parse_args()
    measure_ipc(a.worker.resolve(),a.out)
