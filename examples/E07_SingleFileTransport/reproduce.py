"""E07 public entry point. Choose a fresh output directory for each run."""
import argparse
import json
import os
from pathlib import Path
import shutil
import sys
import numpy as np
from analysis import analyse
from assessment import assess,block_hashes,read
from blocks import campaign
from file_model import HERE,require
from illustrated_path import illustrate
from verify import qualify,check_estimators


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("action",choices=("figures","quick","full","validate","replay","pilot"))
    parser.add_argument("--out",type=Path,required=True)
    parser.add_argument("--worker",type=Path,default=os.environ.get("NANOKMC_WORKER"))
    parser.add_argument("--data",type=Path,help="Extracted E07_ResearchData directory for replay")
    parser.add_argument("--jobs",type=int,default=5)
    parser.add_argument("--check-reference", action="store_true", help="Compare the seeded trajectory with the archived reference")
    args=parser.parse_args()
    require(args.jobs>0,"A positive job count is required")
    if args.action in ("quick","full","validate","pilot"):
        require(args.worker is not None,"Supply the ordinary distribution with --worker or NANOKMC_WORKER")
        worker=Path(args.worker).resolve(strict=True)
    args.out.mkdir(parents=True,exist_ok=False)
    out=args.out.resolve(strict=True)
    os.environ.setdefault("MPLCONFIGDIR",str(out/".mplconfig"))
    sys.dont_write_bytecode=True
    lit=HERE/"literature/figure2.csv"
    ref=HERE/"reference"
    if args.action=="pilot":
        from observe import acquire
        from file_model import TIMES
        for n in (512,1024,2048):
            folder=out/"pilot"/str(n)
            pos,c,meta=acquire(worker,folder,n,n//2,[1,n,0],TIMES)
            np.savez_compressed(folder/"samples.npz",position=pos,counters=c)
            (folder/"path.json").write_text(json.dumps(meta,indent=2)+"\n")
        design=[dict(name=f"r{p}",code=12,n=1024,rho=p/100,paths=32,block_size=4) for p in (25,50,75)]
        campaign(worker,out/"statistical_pilot",design,args.jobs)
        analyse(out/"statistical_pilot",out/"pilot_summary")
        return
    if args.action=="validate":
        r=qualify(worker,out/"qualification")
        expected=json.loads((ref/"validation.json").read_text())
        require(r.keys()==expected.keys() and all(np.allclose(r[k],expected[k],rtol=1.e-10,atol=1.e-12)
                    for k in r),"Native qualification differs")
        check_estimators()
        print("Native identity, generator, clock and estimator checks passed")
        return
    if args.action!="figures":
        if args.action=="replay":
            require(args.data is not None,"Supply the extracted E07_ResearchData directory")
            raw=args.data/"production"
            opening=args.data/"illustrated/channel.npz"
        else:
            design=json.loads((HERE/"production.json").read_text())
            if args.action=="quick":
                for g in design: g.update(paths=8,block_size=4)
            raw=out/"production"
            campaign(worker,raw,design,args.jobs)
            opening=illustrate(worker,out/"illustrated")
        result=out/"reference"
        check_estimators()
        analyse(raw,result)
        assess(result,lit)
        got=read(result/"path_hashes.csv")
        if args.check_reference or args.action=="replay":
            expected={(r["group"],r["replica"]):(r["sha256"],r["seed"]) for r in read(ref/"path_hashes.csv")}
            require(all(expected[r["group"],r["replica"]]==(r["sha256"],r["seed"]) for r in got),"Observation digest")
            require(opening.read_bytes()==(ref/"channel.npz").read_bytes(),"Illustrated path differs")
            if args.action!="quick":
                require(len(got)==len(expected) and block_hashes(raw)==json.loads((ref/"block_hashes.json").read_text()),
                        "Block membership or moment files differ")
                for name in ("transport.csv","convergence.csv","distributions.csv","profile_bins.csv","profiles.csv.gz",
                             "figure2_comparison.csv","comparison.json"):
                    require((result/name).read_bytes()==(ref/name).read_bytes(),"Scientific replay differs: "+name)
        shutil.copyfile(opening,result/"channel.npz")
        shutil.copyfile(ref/"validation.json",result/"validation.json")
        print(f"Analysed {len(got)} native paths and the illustrated trajectory")
        ref=result
    from figures import draw
    draw(ref,out/"figures",lit)
    print("Figures in",out/"figures")


if __name__=="__main__":
    main()
