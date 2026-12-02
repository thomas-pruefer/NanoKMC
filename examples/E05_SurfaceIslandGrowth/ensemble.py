"""Bounded E05 acquisition plans. Each path is independently seeded and owns a fresh session."""
import argparse
from concurrent.futures import ProcessPoolExecutor,as_completed
from pathlib import Path
import math
from controller import grow
from surface import D0,ES,F,KB,GRID


def plan(kind):
    if kind=="pilots":
        return [(40,500000,51001),(40,10000000,51002),(80,2000000,51003)]
    if kind=="morphology":
        return [(100,D0*math.exp(-ES/(KB*650))/F,51500)]
    if kind=="finite":
        return [(120,r,62000+i*100+j) for i,r in enumerate((GRID[0],GRID[-1])) for j in range(8)]
    if kind=="published_size":
        return [(512,r,63500+i*100+j) for i,r in enumerate((GRID[0],GRID[2])) for j in range(2)]
    return [(80,r,60000+i*100+j) for j in range(64) for i,r in enumerate(GRID)
            if j<(64 if i>=3 else 40)]


def path_name(L,r,key):
    return f"L{L}_R{round(r)}_s{key}"


def one(args):
    worker,out,kind,L,r,key=args
    folder=out/path_name(L,r,key)
    rec=grow(worker,folder,L,r,key,save_path=(kind=="pilots" or key%100==0),
             morphology=(kind=="morphology"),physical_cap=10. if kind=="morphology" else 5.,
             wall_cap=420. if kind=="published_size" else 180.)
    return f"{folder.name} {rec['status']} {rec['acquisition_wall_s']:.2f} s"


def run(worker,out,kind,jobs):
    out.mkdir(parents=True,exist_ok=False)
    work=[(worker.resolve(),out,kind,*spec) for spec in plan(kind)]
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        futures=[pool.submit(one,args) for args in work]
        for task in as_completed(futures):
            print(task.result(),flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("kind",choices=["pilots","primary","finite","published_size","morphology"])
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--worker",type=Path,required=True)
    p.add_argument("--jobs",type=int,default=1)
    a=p.parse_args()
    run(a.worker,a.out,a.kind,a.jobs)
