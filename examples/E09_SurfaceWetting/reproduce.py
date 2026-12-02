"""Native reproduction and offline redraw of the finite-ridge study."""
import argparse,os
from pathlib import Path
from wetting import HERE,check
from verify import qualify
from drive import campaign
from analysis import reduce

def main():
    p=argparse.ArgumentParser()
    p.add_argument('mode',choices=('quick','full','validate','figures-only'))
    p.add_argument('--worker',type=Path,default=os.environ.get('NANOKMC_WORKER'))
    p.add_argument('--out',type=Path,required=True)
    p.add_argument("--check-reference", action="store_true", help="Compare the seeded trajectory with the archived reference")
    a=p.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    os.environ.setdefault('MPLCONFIGDIR',str((a.out/'.mpl').resolve()))
    ref=HERE/'reference'
    if a.mode!='figures-only':
        check(a.worker is not None,'Supply an installed ordinary NanoKMC worker')
        if a.mode=='validate':
            from verify_refinement import gate_fixtures,exact_control
            gate_fixtures();exact_control(a.worker,a.out/'restart-control')
            qualify(a.worker,a.out/'controls');return
        catalog,stages=campaign(a.mode,a.worker,a.out/'runs')
        reduce(catalog,a.out/'measured',stages)
        if a.mode=='full' and a.check_reference:
            for n in ('results.csv','window_fits.csv','geometry.csv','sensitivity.csv','conditions.csv','map_checks.csv','matched_controls.csv'):
                check((ref/n).read_bytes()==(a.out/'measured'/n).read_bytes(),'Scientific replay differs: '+n)
        ref=a.out/'measured'
    from figures import draw
    draw(ref,HERE/'reference/figure4.csv',a.out/'figures')
if __name__=='__main__':main()
