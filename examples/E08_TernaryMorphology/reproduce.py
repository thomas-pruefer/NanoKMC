"""Run a new bounded cohort or render the reported figures from the compact record."""
import argparse,os
from pathlib import Path
from drive import campaign
from analysis import reduce
from model import HERE,check

def main():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=('quick','full','validate','paper-target','volume-pilot','figures-only'))
    p.add_argument('--worker',type=Path,default=os.environ.get('NANOKMC_WORKER'))
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--wall-budget',type=float,help='Optional maximum seconds per trajectory')
    p.add_argument("--check-reference", action="store_true", help="Compare the seeded trajectory with the archived reference")
    a=p.parse_args()
    if a.wall_budget is not None and a.wall_budget<0: p.error('Use a nonnegative time budget')
    a.out.mkdir(parents=True,exist_ok=False)
    os.environ.setdefault('MPLCONFIGDIR',str((a.out/'.mpl').resolve()))
    ref=HERE/'reference'
    if a.mode!='figures-only':
        check(a.worker is not None,'Supply an installed ordinary worker')
        if a.mode=='volume-pilot':
            import json
            from model import run
            observed=run(a.worker,a.out/'run',128,.4,42,[0,1,5],budget=240)
            if a.check_reference:
                check(observed['rows']==json.loads((ref/'volume-pilot.json').read_bytes())['rows'],'Volume pilot differs')
            return
        complete=campaign(a.mode,a.worker,a.out/'runs',a.wall_budget)
        if a.mode=='validate': return
        reduce(a.out/'runs',a.out/'measured')
        if not complete:
            print('Incomplete campaign. Requested and achieved targets are in measured/completion.json.')
            raise SystemExit(2)
        if a.mode=='full' and a.check_reference:
            check((a.out/'measured/growth.csv').read_bytes()==(ref/'growth.csv').read_bytes(),'Scientific replay differs')
        ref=a.out/'measured'
    from figures import draw
    draw(ref,HERE/'reference/figure14.csv',a.out/'figures')
if __name__=='__main__': main()
