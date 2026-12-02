import argparse,os
from pathlib import Path
from measure import HERE,campaign,check

def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('mode',choices=('quick','full','figures-only','pilot'))
    parser.add_argument('--out',required=True,type=Path)
    parser.add_argument('--ordinary',type=Path,default=os.environ.get('NANOKMC_WORKER'))
    parser.add_argument('--instrumented',type=Path,default=os.environ.get('NANOKMC_PROFILE_WORKER'))
    parser.add_argument('--worker-cpu',type=int,default=2)
    parser.add_argument('--observer-cpu',type=int,default=4)
    parser.add_argument("--check-reference", action="store_true", help="Compare the seeded trajectory with the archived reference")
    a=parser.parse_args();out=a.out.resolve();out.mkdir(parents=True,exist_ok=False)
    os.environ.setdefault('MPLCONFIGDIR',str(out/'.mpl'))
    ref=HERE/'reference'
    if a.mode!='figures-only':
        check(a.ordinary and a.instrumented,'Supply paths to the ordinary and profiling-capable executables')
        workers=dict(ordinary=a.ordinary.resolve(strict=True),instrumented=a.instrumented.resolve(strict=True))
        campaign(a.mode,out/'runs',workers,a.worker_cpu,a.observer_cpu)
        if a.mode=='pilot':return
        from analyze import reduce
        ref=out/'measured'
        reduce(out/'runs',ref,workers['instrumented'],a.mode,a.check_reference)
    from figures import draw
    draw(ref,out/'figures')
if __name__=='__main__':main()
