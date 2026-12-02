"""Summarize every existing E03 measurement window without selecting a new reference."""
import argparse
import csv
from pathlib import Path
from statistics import mean, median

HERE = Path(__file__).resolve().parent
WINDOWS = (64, 256, 1024, 4096, 16384, 32768)


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def report(main, long):
    factors = {
        (r["group"], r["species"], int(r["window"])): r
        for r in rows(main / "factors.csv")
        if r["split"] == "all" and r["group"].startswith("r")
    }
    matches = rows(main / "comparison.csv")
    populations = rows(main / "fixed_hops.csv")
    long_factors = {
        (r["group"], r["species"], int(r["window"])): r
        for r in rows(long / "factors.csv") if r["split"] == "all"
    }
    long_populations = rows(long / "fixed_hops.csv")
    groups = sorted({key[0] for key in factors},
                    key=lambda g: (int(factors[g, "A", 1024]["ratio"]),
                                   float(factors[g, "A", 1024]["x_B"])))

    def value(group, species, window):
        return float(factors[group, species, window]["factor"])

    yield "# Measurement-window comparison across the full composition sweep"
    yield ""
    yield ("All entries use existing saved events. The original 1,024-hop comparison "
           "remains the primary result. Uncertainty is the leave-one-realization-out "
           "standard error of the pooled factor. See [methods](./METHODS.md).")
    yield ""
    yield "## Matched published markers"
    yield ""
    yield ("The same 13 compositions per species are compared at every window. "
           "For each species, the entries give mean signed residual, mean absolute "
           "residual and number of estimates above the source marker. The signed "
           "residual is NanoKMC minus published correlation factor.")
    yield ""
    yield "| Window (hops/vacancy) | A: signed / absolute / above | B: signed / absolute / above | V: signed / absolute / above | Median V SE (all 14 settings) |"
    yield "|---:|---:|---:|---:|---:|"
    for window in WINDOWS:
        entries = []
        for species in "ABV":
            diff = [value(r["group"], species, window) - float(r["source_factor"])
                    for r in matches if r["species"] == species]
            entries.append(f"{mean(diff):+.4f} / {mean(map(abs, diff)):.4f} / "
                           f"{sum(x > 0 for x in diff)}/{len(diff)}")
        vacancy_se = median(float(factors[g, "V", window]["replica_se"]) for g in groups)
        yield f"| {window:,} | " + " | ".join(entries) + f" | {vacancy_se:.4f} |"
    yield ""
    yield "## All sampled mixtures"
    yield ""
    yield ("Each tracer and vacancy entry gives the estimates at 1,024; 16,384; and "
           "32,768 successful hops per vacancy, in that order. Window counts across "
           "the six replicas are given in the same order. Only complete windows "
           "are used, so increasing the window can also discard a different terminal "
           "portion of the trajectory. The full values and standard errors at all "
           "six windows are in [factors.csv](./reference/main/factors.csv).")
    yield ""
    yield "| Rate ratio | B site fraction | A factor | B factor | V factor | Complete windows |"
    yield "|---:|---:|---:|---:|---:|---:|"
    displayed = (1024, 16384, 32768)
    for group in groups:
        row = factors[group, "A", 1024]
        entries = [" / ".join(f"{value(group, sp, h):.3f}" for h in displayed) for sp in "ABV"]
        counts = " / ".join(factors[group, "A", h]["blocks"] for h in displayed)
        yield f"| {row['ratio']} | {float(row['x_B']):.2f} | " + " | ".join(entries) + f" | {counts} |"
    yield ""
    yield "## How many jumps does a slow tracer make?"
    yield ""
    yield ("At each setting, divide total A hops by complete windows and the number "
           "of A atoms per replica. The last three columns count the fraction of all "
           "A identity-realizations that contribute at least 4, 16 or 64 of their own "
           "successful jumps anywhere in the retained trajectory. Identities with "
           "no eligible window remain in the denominator, even when a fixed-hop "
           "output row is absent.")
    yield ""
    yield "| Rate ratio | B site fraction | Mean A hops/ID in 1,024 window | Mean A hops/ID in longest window | 4 own hops | 16 own hops | 64 own hops |"
    yield "|---:|---:|---:|---:|---:|---:|---:|"

    def coverage(row, group, fixed_rows, own_hops):
        n_a = round(int(row["sites"]) * (1 - float(row["x_V"]) - float(row["x_B"])))
        count = sum(int(r["identities"]) for r in fixed_rows if r["group"] == group
                    and r["species"] == "A" and int(r["identity_hops"]) == own_hops)
        return count / (int(row["replicas"]) * n_a)

    def hops_per_identity(row):
        n_a = round(int(row["sites"]) * (1 - float(row["x_V"]) - float(row["x_B"])))
        return int(row["hops"]) / (int(row["blocks"]) * n_a)

    for group in groups:
        row = factors[group, "A", 1024]
        longer = factors[group, "A", 32768]
        shares = [f"{100*coverage(row, group, populations, h):.1f}%" for h in (4, 16, 64)]
        yield (f"| {row['ratio']} | {float(row['x_B']):.2f} | {hops_per_identity(row):.3f} | "
               f"{hops_per_identity(longer):.3f} | " + " | ".join(shares) + " |")
    yield ""
    yield ("The targeted ratio-100 follow-ups use a longest window of 262,144 "
           "global vacancy hops, with four independently seeded trajectories per "
           "composition.")
    yield ""
    yield "| B site fraction | Mean A hops/ID in longest window | Complete windows | 4 own hops | 16 own hops | 64 own hops |"
    yield "|---:|---:|---:|---:|---:|---:|"
    for group in ("long_B200", "long_B450"):
        row = long_factors[group, "A", 262144]
        shares = [f"{100*coverage(row, group, long_populations, h):.1f}%" for h in (4, 16, 64)]
        yield (f"| {float(row['x_B']):.2f} | {hops_per_identity(row):.3f} | {row['blocks']} | "
               + " | ".join(shares) + " |")
    yield ""
    yield ("The table is regenerated by [window_review.py](./window_review.py) "
           "from the shipped main and long-window analysis tables.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--main", type=Path, default=HERE / "reference/main")
    parser.add_argument("--long", type=Path, default=HERE / "reference/long")
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with args.output.open("x", encoding="utf-8", newline="\n") as out:
        out.write("\n".join(report(args.main, args.long)) + "\n")
