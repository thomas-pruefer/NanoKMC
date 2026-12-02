"""Check the exact attempted-trial clock against a fixed-state binomial experiment."""
if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import argparse
import csv
import hashlib
import json
import math
import re
import statistics
import struct
import subprocess
import tempfile
import zipfile
from pathlib import Path


def check(exe, run):
    source = Path(__file__).resolve().parents[1]
    template = source / "examples/active_filtered_binary_nn/nanokmc.in"
    settings = re.sub(r"kn([xyz])=4;", r"kn\1=3;", template.read_text())
    settings += "\nAttemptClock=exact;\nLocalExchangeProbabilitiesFile=p.dat;\n"
    (run / "nanokmc.in").write_text(settings)
    (run / "p.dat").write_text(" ".join(["0"]*15) + "\n")
    bits = run / "output/bit"
    bits.mkdir(parents=True)
    with zipfile.ZipFile(bits / "00000000.zip", "w") as archive:
        archive.writestr("00000000.dat", struct.pack("<8Q", 1, *([0]*7)))
    intervals = 100
    schedule = ["0;12;0;0;0;255;1;"] + [f"{t};0;0;0;0;0;0;" for t in range(1, intervals+1)]
    (run / "output/CalcData.csv").write_text("\n".join(schedule) + "\n")
    with (run / "console.log").open("w") as log:
        subprocess.run([str(exe), str(run)], cwd=run, stdout=log, stderr=subprocess.STDOUT, check=True)
    with (run / "evaluation/Benchmark.csv").open() as stream:
        rows = list(csv.DictReader(stream, delimiter=";"))
    assert len(rows) == intervals+1
    for t, row in enumerate(rows):
        assert float(row["CommonMCSExact"]) == t
        assert int(row["BondNumberInternal"]) == 12 and int(row["AtomNumber1"]) == 1
        assert int(row["NAcceptedRecord"]) == 0
    counts = [int(r["NJumpsRecord"]) for r in rows[1:]]
    # A fixed configuration and zero acceptance turn every original attempt into
    # an independent Bernoulli eligibility test: B/M = 12/(6*256) = 1/128.
    sites = 256
    q = 1/128
    mean = sites*q
    variance = sites*q*(1-q)
    p_empty = (1-q)**sites
    mean_z = (statistics.mean(counts)-mean) / math.sqrt(variance/intervals)
    empty_z = (counts.count(0)-intervals*p_empty) / math.sqrt(intervals*p_empty*(1-p_empty))
    assert abs(mean_z) < 5 and abs(empty_z) < 5 and counts.count(0) > 0
    assert max(counts) > 2 and min(counts) == 0
    report = dict(executable_sha256=hashlib.sha256(exe.read_bytes()).hexdigest(),
                  intervals=intervals, sites=sites, eligible=12, potential=1536,
                  expected_proposals_per_mcs=mean, observed_mean=statistics.mean(counts),
                  expected_variance=variance, observed_sample_variance=statistics.variance(counts),
                  expected_empty_intervals=intervals*p_empty, observed_empty_intervals=counts.count(0),
                  mean_z_score=mean_z, empty_intervals_z_score=empty_z, proposals_by_mcs=counts)
    (run / "results.json").write_text(json.dumps(report, indent=2)+"\n")
    print(json.dumps({k:v for k,v in report.items() if k != "proposals_by_mcs"}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    args = parser.parse_args()
    args.work_dir.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix="sparse_clock_", dir=args.work_dir)).resolve()
    print(folder, flush=True)
    check(args.exe.resolve(), folder)
