"""Reproduce the accepted E01 BinaryNN study from deterministic inputs or external frames."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
from zipfile import ZipFile

BASE = Path(__file__).resolve().parent
REFERENCE = BASE / "reference"
PUBLIC_FILES = ("run.json","resolved.json","observations.csv","occupations.u8")


def sha(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8-sig"))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def canonical_sha(obj):
    encoded=json.dumps(obj,sort_keys=True,separators=(",",":")).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def verify_case(folder, ref, worker_sha, resolved_fields, exact):
    run = read_json(folder/"run.json")
    resolved = read_json(folder/"resolved.json")
    require(run["worker"]["sha256"] == worker_sha and run["status"] == "completed" and
            run["clock"]=="mean_mcs" and run["variation"]=="binary_nn" and
            run["site_count"]==ref["sites"] and run["seed"]==1 and
            canonical_sha(run["model"])==ref["model_sha256"], "Run model or identity differs")
    require(resolved["worker"]["sha256"]==worker_sha and
            (not exact or canonical_sha({k:resolved[k] for k in resolved_fields})==ref["resolved_sha256"]),
            "Resolved model, inputs, selection or adapter identity differs")
    with (folder/"observations.csv").open(newline="", encoding="utf-8-sig") as f:
        rows=list(csv.DictReader(f))
    require(len(rows)==len(ref["frames"]), "Different number of saved observations")
    digest=hashlib.sha256()
    previous=(0, 0)
    with (folder/"occupations.u8").open("rb") as stream:
        for index,(row, expected) in enumerate(zip(rows,ref["frames"])):
            for key, value in expected["scalars"].items():
                if not exact and key not in ("target_mcs","count_0","count_1"):
                    continue
                require(row[key]==value,f"{folder.name} observation {index} differs in {key}")
            selected, accepted = int(row["selected_proposals"]), int(row["accepted_exchanges"])
            require(selected >= previous[0] and accepted >= previous[1] and accepted <= selected,
                    "Inconsistent cumulative exchange counts")
            require(float(row["actual_mcs"]) >= int(row["target_mcs"]) and
                    int(row["eligible_edges"]) == int(row["unlike_edges"]), "Clock or FCC eligibility")
            previous = selected, accepted
            require(int(row["frame_offset_bytes"])==stream.tell(),"Unexpected frame offset")
            raw=stream.read(ref["sites"])
            require(len(raw)==ref["sites"] and ((not exact and index > 0) or hashlib.sha256(raw).hexdigest()==expected["sha256"]),
                    f"{folder.name} observation {index} occupation differs")
            require(raw.count(0)==int(row["count_0"]) and raw.count(1)==int(row["count_1"]),
                    "Conserved populations differ")
            digest.update(raw)
        require(not stream.read(1) and (not exact or digest.hexdigest()==ref["stream_sha256"]),
                "Full occupation stream differs")
    return {"observations_verified":len(rows),"occupation_stream_sha256":digest.hexdigest()}


def archived_runs(data, scratch):
    if data.is_dir():
        return data
    record=read_json(REFERENCE/"data_archive.json")
    require(data.stat().st_size==record["bytes"] and sha(data)==record["sha256"],
            "The supplied frame archive differs from the accepted archive")
    dest=scratch/"external_frames"
    dest.mkdir()
    with ZipFile(data) as archive:
        for case in ("A20_T050","A20_T100"):
            (dest/case).mkdir()
            for filename in PUBLIC_FILES:
                with archive.open(f"{case}/{filename}") as inp, (dest/case/filename).open("xb") as out:
                    shutil.copyfileobj(inp,out)
    return dest


def compare_tables(new, ref):
    def records(path):
        with path.open(encoding="utf-8-sig",newline="") as stream:
            return list(csv.DictReader(stream))
    a,b=records(new),records(ref)
    require(a and len(a)==len(b),"Different number of scientific records")
    for idx,(row,baseline) in enumerate(zip(a,b)):
        require(row.keys()==baseline.keys(),"Different scientific columns")
        for key,v in baseline.items():
            if row[key]==v:
                continue
            if "." in v or "e" in v.lower():
                try:
                    if math.isclose(float(row[key]),float(v),rel_tol=1e-12,abs_tol=1e-13):
                        continue
                except ValueError:
                    pass
            raise ValueError(f"{new.name} row {idx} differs in {key}")
    return len(a)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode",required=True,choices=("prepare","quick","full","figures","verify"))
    parser.add_argument("--data",type=Path,help="Directory of both public k=7 results, or the optional E01 frame ZIP")
    parser.add_argument("--distribution",type=Path,help="NanoKMC installation prefix")
    parser.add_argument("--cutoff",type=int,default=12,help="Inclusive component size threshold (at least three)")
    parser.add_argument("--output",type=Path,required=True,help="Fresh output directory")
    parser.add_argument("--check-reference", action="store_true", help="Compare the seeded trajectory with the archived reference")
    args=parser.parse_args()
    if args.cutoff<3: parser.error("Use a cutoff >= 3 for the grouped figures")
    if (args.data is not None)!=(args.mode in ("figures","verify")):
        parser.error("--data is required for figures and verify modes only")
    if args.mode in ("quick","full") and not args.distribution:
        parser.error("Supply the NanoKMC installation prefix")
    output=args.output.resolve()
    data=args.data.resolve(strict=True) if args.data else None
    distribution=args.distribution.resolve(strict=True) if args.distribution else None
    if output.is_relative_to(BASE) and not output.is_relative_to(BASE/"generated"):
        parser.error("Inside this example use a new directory under generated/")
    if (data and data.is_dir() and output.is_relative_to(data)) or (distribution and output.is_relative_to(distribution)):
        parser.error("Choose output outside the source data and distribution")
    reference=read_json(REFERENCE/"trajectories.json")
    worker_sha=read_json(REFERENCE/"worker.json")["selected_worker"]["sha256"]
    if args.mode in ("quick","full"):
        worker=distribution/"bin"/("nanokmc.exe" if os.name=="nt" else "nanokmc")
        worker_sha=sha(worker)
    output.mkdir(parents=True,exist_ok=False)
    report={"mode":args.mode,"worker_sha256_for_trajectories":worker_sha,"checks":{},"steps":[]}
    with tempfile.TemporaryDirectory(dir=output) as temp:
        scratch=Path(temp)
        env=dict(os.environ,MPLCONFIGDIR=temp,MPLBACKEND="Agg",PYTHONDONTWRITEBYTECODE="1")
        def run(script,*arguments):
            start=time.perf_counter()
            subprocess.run([sys.executable,"-B",str(BASE/script),*map(str,arguments)],cwd=output,env=env,check=True)
            report["steps"].append({"script":script,"wall_seconds":time.perf_counter()-start})
        if args.mode in ("quick","prepare","full"):
            inputs=output/"inputs"
            quick=args.mode=="quick"
            run("simulation/prepare.py","--k",5 if quick else 7,"--output",inputs)
            require(sha(inputs/"sites.csv")==reference["sites_csv_sha256"]["quick" if quick else "full"],
                    "Generated coordinate CSV differs")
            for name in (("quick.toml",) if quick else ("A20_T050_full.toml","A20_T100_full.toml")):
                config=BASE/"config"/name
                if quick: shutil.copyfile(config,inputs/name)
                require(sha(inputs/name)==sha(config)==reference["configs"][name],"Model deck differs: "+name)
            report["checks"]["generated_sites_csv_sha256"]=sha(inputs/"sites.csv")
            if args.mode=="full":
                runs=output/"trajectories"
                run("simulation/run_pair.py","--distribution",distribution,"--profile","full","--inputs",inputs,"--output",runs)
            if quick:
                case=output/"A20_T050"
                quick_env=dict(env,PATH=str(Path(sys.executable).parent)+os.pathsep+env.get("PATH",""))
                start=time.perf_counter()
                subprocess.run([str(worker),"case",str(inputs/"quick.toml"),"--output",str(case)],check=True,env=quick_env,cwd=output)
                report["steps"].append({"script":"nanokmc.exe case quick.toml","wall_seconds":time.perf_counter()-start})
                report["checks"]["quick"]=verify_case(case,reference["cases"]["quick"],worker_sha,reference["resolved_fields"],args.check_reference or args.mode=="verify")
        if data:
            runs=archived_runs(data,scratch)
            worker_sha=read_json(runs/"A20_T050"/"run.json")["executable_sha256"]
            report["worker_sha256_for_trajectories"]=worker_sha
        if args.mode in ("figures","verify","full"):
            for name in ("cold","warm"):
                case=reference["cases"][name]
                report["checks"][name]=verify_case(runs/case["case"],case,worker_sha,reference["resolved_fields"],args.check_reference or args.mode=="verify")
        if args.mode in ("figures","full"):
            run("analysis/measure.py","--runs",runs,"--output",output/"analysis","--cutoff",args.cutoff)
            run("opening/render.py","--runs",runs,"--output",output/"opening")
            for script,subdir in (("results_figures/render.py","figures"),("results_figures/timeline.py","timeline")):
                run(script,"--runs",runs,"--analysis",output/"analysis","--cutoff",args.cutoff,"--output",output/subdir)
            run("physics/render.py","--output",output/"physics")
            run("opening/verify.py","--runs",runs,"--figures",output/"opening","--output",output/"opening_check.json")
            run("results_figures/verify.py","--analysis",output/"analysis","--figures",output/"figures",
                "--output",output/"figure_data_check.json")
            # The histogram is independent of the chosen resolution.
            if args.check_reference:
                names=["cluster_histogram.csv"]
                if args.cutoff==12:
                    names.extend(("metrics.csv","sensitivity.csv"))
                for name in names:
                    report["checks"][name]={"reference_rows_checked":compare_tables(output/"analysis"/name,REFERENCE/name)}
                if args.cutoff==12:
                    name="warm_cluster_timeline.csv"
                    report["checks"][name]={"reference_rows_checked":compare_tables(output/"timeline"/name,REFERENCE/name)}
            run("figures/optimize.py","--renders",output,"--output",output/"web")
    (output/"reproduction.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    print("Verified E01",args.mode,"in",output)


if __name__=="__main__":
    main()
