"""Compare Figure 11(a) plot readings with same-size measured domain lengths."""
import argparse
import csv
import math
from pathlib import Path


def interpolate(samples, t):
    """Interpolate length linearly in log(time) within a single saved interval."""
    for (before, left), (after, right) in zip(samples, samples[1:]):
        if t == before:
            return left
        if t == after:
            return right
        if before < t < after and before > 0 and left is not None and right is not None:
            return left + (right-left)*math.log(t/before)/math.log(after/before)
    return None


def compare(growth, readings, output):
    curves = {}
    with growth.open(encoding="utf-8", newline="") as stream:
        for row in csv.DictReader(stream):
            if row["form"] == "filtered":
                curve = curves.setdefault(int(row["L"]), [])
                curve.append((int(row["mcs"]), float(row["length"]) if row["length"] else None))
    for curve in curves.values():
        curve.sort()
    with readings.open(encoding="utf-8", newline="") as src, output.open("x", encoding="utf-8", newline="") as dst:
        header = "L reference_mcs source_length source_length_low source_length_high mcs_reading_half_width comparison measured_length difference percent_difference measured_at_low_mcs measured_at_high_mcs".split()
        writer = csv.writer(dst, lineterminator="\n")
        writer.writerow(header)
        for row in csv.DictReader(src):
            L, t, dt = (int(row[k]) for k in ("L","target_mcs","mcs_reading_half_width"))
            ref = float(row["ell_approx"])
            curve = curves.get(L, [])
            value = interpolate(curve, t)
            if not curve or t < curve[0][0] or t > curve[-1][0]:
                status = "outside_simulated_range"
            elif value is None:
                status = "no_resolved_crossing"
            else:
                status = "same_size_and_time"
            differences = [(value-ref), 100*(value/ref-1)] if value is not None else [None,None]
            values = [value, *differences, interpolate(curve,t-dt), interpolate(curve,t+dt)]
            writer.writerow([L,t,ref,row["ell_low"],row["ell_high"],dt,status,
                             *["" if v is None else format(v,".10g") for v in values]])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--growth", type=Path, required=True)
    parser.add_argument("--readings", type=Path, default=Path(__file__).resolve().parents[1]
                        / "references" / "fig11a_readings.csv")
    parser.add_argument("--output", type=Path, required=True, help="Fresh CSV path")
    args = parser.parse_args()
    compare(args.growth, args.readings, args.output)
