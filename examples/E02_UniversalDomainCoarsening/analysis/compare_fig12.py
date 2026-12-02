"""Compare a finite-window numerical derivative to the published L=64 curve."""
import argparse
import csv
from pathlib import Path


def compare(local_file, readings, output):
    with local_file.open(encoding="utf-8", newline="") as source:
        measured = [r for r in csv.DictReader(source) if int(r["L"]) == 64
                    and float(r["ell_s"]) == 2.5 and r["alpha_i"]]
    # Keep neighbouring times paired. Sorting noisy lengths could bridge an
    # unobserved branch if a finite box briefly stopped coarsening.
    measured.sort(key=lambda r: int(r["mcs"]))
    with readings.open(encoding="utf-8", newline="") as external, output.open("x", encoding="utf-8", newline="") as target:
        writer = csv.writer(target, lineterminator="\n")
        writer.writerow(["L", "ell_s", "inverse_shifted_length", "source_alpha", "source_low",
                         "source_high", "comparison", "local_mcs_1", "local_mcs_2", "local_alpha",
                         "local_minus_source"])
        for r in csv.DictReader(external):
            x = float(r["inv_shift_length"])
            matches = []
            for a, b in zip(measured, measured[1:]):
                xa, xb = float(a["inverse_shifted_length"]), float(b["inverse_shifted_length"])
                if min(xa, xb) < x < max(xa, xb):
                    ya, yb = float(a["alpha_i"]), float(b["alpha_i"])
                    matches.append((a["mcs"], b["mcs"], ya + (yb - ya) * (x - xa) / (xb - xa)))
            # An exact sample supersedes interpolation on either side.
            exact = [(a["mcs"], a["mcs"], float(a["alpha_i"])) for a in measured
                     if x == float(a["inverse_shifted_length"])]
            matches = exact or matches
            sample = [r["L"], r["ell_shift"], r["inv_shift_length"], r["alpha_approx"], r["alpha_low"], r["alpha_high"]]
            if len(matches) == 1:
                ta, tb, y = matches[0]
                writer.writerow([*sample, "inside_measured_range", ta, tb, f"{y:.8f}", f"{y-float(r['alpha_approx']):.8f}"])
            else:
                status = "multiple_local_crossings" if matches else "outside_measured_range"
                writer.writerow([*sample, status, "", "", "", ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--alpha", type=Path, required=True)
    parser.add_argument("--readings", type=Path, default=Path(__file__).resolve().parents[1] / "references" / "fig12_readings.csv")
    parser.add_argument("--output", type=Path, required=True, help="Fresh output CSV path")
    args = parser.parse_args()
    compare(args.alpha, args.readings, args.output)
