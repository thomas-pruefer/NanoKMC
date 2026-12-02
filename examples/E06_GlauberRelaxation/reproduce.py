"""Reproduce E06 in a fresh output directory. Set NANOKMC_WORKER or pass --worker."""
import argparse
import json
import os
from pathlib import Path
import sys
import time
from analysis import reduce
from checks import checks
from ensemble import run
from model import HERE,require
from qualify import validate


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=("figures","quick","full","validate","reanalyse"))
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--worker",type=Path,default=os.environ.get("NANOKMC_WORKER"))
    p.add_argument("--jobs",type=int,default=5)
    p.add_argument("--data",type=Path,help="Extracted production directory with campaign.json")
    p.add_argument("--check-reference", action="store_true", help="Compare the seeded trajectory with the archived reference")
    a=p.parse_args()
    require(a.jobs>0,"Use a positive number of jobs")
    a.out.mkdir(parents=True,exist_ok=False)
    a.out=a.out.resolve(strict=True)
    os.environ.setdefault("MPLCONFIGDIR",str(a.out/".mplconfig"))
    sys.dont_write_bytecode=True
    if a.action in ("quick","full","validate"):
        require(a.worker is not None,"Specify --worker or NANOKMC_WORKER")
        worker=Path(a.worker).resolve(strict=True)
    if a.action=="validate":
        validate(worker,a.out/"qualification")
        print("Passed generator, ordered table, event replay, zero-temperature and clock checks")
        return
    if a.action=="figures":
        source=HERE/"reference"
    else:
        if a.action=="reanalyse":
            require(a.data is not None,"Supply the production directory from the research archive")
            raw=a.data
        else:
            raw=a.out/"production"
            run(worker,raw,a.action=="quick",a.jobs)
        source=a.out/"reference"
        start=time.perf_counter()
        paths=reduce(raw,source,HERE/"reference"/"trajectory_hashes.csv" if a.check_reference or a.action=="reanalyse" else None)
        print(f"Analysed {paths} trajectories in {time.perf_counter()-start:.2f} s")
        campaign=json.loads((raw/"campaign.json").read_text())
        if not campaign["quick"]:
            result=checks(source)
            (source/"scientific_checks.json").write_text(json.dumps(result,indent=2)+"\n")
    from figures import draw
    draw(source,a.out/"figures")
    print("Figures in",a.out/"figures")


if __name__=="__main__":
    main()
