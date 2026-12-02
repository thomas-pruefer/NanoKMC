# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Exercise segment weighting, unsupported estimates and native time-budget closure."""
if not __debug__:
    raise RuntimeError("This validation requires Python assertions. Run without -O or PYTHONOPTIMIZE.")

import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "scripts"))
from nanokmc_profile_estimate import estimate


def segment(key, start, duration, mcs, n, hits):
    return dict(segment=key, start_ns=start, end_ns=start+int(duration*1e9), start_mcs=mcs,
                end_mcs=mcs+1, active_seconds=duration, sample_count=hits,
                proposals=n, accepted=n//2, energy_evaluations=n, structural_tests=0)


def fixture():
    a = segment(1, 0, 1., 0., 10, 10)
    b = segment(2, 2000000000, 4., 1., 20, 2)
    c = segment(3, 7000000000, 2., 2., 2, 0)
    series = []
    for seg,labels in ((a,["Selection"]*6 + ["Refresh"]*3 + ["Other"]),
                       (b,["Other","EnergyAcceptance"])):
        for i,label in enumerate(labels):
            series.append(dict(segment=seg["segment"],timestamp_ns=seg["start_ns"]+10000*(i+1),phase=label))
    case = ("newman_barkema","fcc_cached_binary_counts")
    measured = estimate([a,b], series, *case)
    sel = measured["phases"]["Selection"]
    assert sel["supported_seconds"]==0.6 and sel["operations"]==30 and sel["ms_per_mcs"]==300.0
    assert sel["ns_per_operation"]==2.e7
    assert measured["phases"]["Refresh"]["status"]=="sparse"
    assert measured["phases"]["AffectedRefresh"]["status"]=="no_phase_hits"
    assert measured["phases"]["StructuralTest"]["status"]=="absent_or_folded"
    assert measured["active_seconds"]==5 and measured["unallocated_seconds"]==0
    incomplete = estimate([a,b,c], series, *case)
    assert incomplete["phases"]["Selection"]["status"]=="unsampled_applicable_segment"
    assert incomplete["phases"]["Selection"]["supported_seconds"] is None
    assert incomplete["active_seconds"]==7 and incomplete["unallocated_seconds"]==2
    zero = estimate([segment(1,0,1,0,0,0)], [], *case)
    assert zero["phases"]["Selection"]["status"]=="zero_operations"
    assert zero["phases"]["Selection"]["ns_per_operation"] is None
    # Exact segment end is outside its half-open sample window.
    try:
        estimate([a,b], series+[dict(segment=1,timestamp_ns=a["end_ns"],phase="Other")], *case)
    except ValueError:
        pass
    else:
        raise AssertionError("Accepted a hit at the exclusive end boundary")
    return dict(status="passed", supported_selection_seconds=.6, supported_selection_ns_per_operation=2.e7,
                supported_selection_operations=30, measured=measured, with_unsampled_piece=incomplete)


if __name__ == "__main__":
    print(json.dumps(fixture(),indent=2,allow_nan=False))
