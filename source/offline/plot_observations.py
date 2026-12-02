# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Plot recorded cumulative accepted exchanges against the reached MCS."""
import argparse
import io
import json
from pathlib import Path

from nanokmc_results import RunResult, safe_output


def plot(run_dir, output):
    run_dir = run_dir.resolve()
    if output.suffix.lower() != ".png":
        raise ValueError("Choose a new .png outside the result directory.")
    run = RunResult(run_dir)
    output = safe_output(output, run)
    observations = run.scalars()
    if not observations:
        raise ValueError("No scalar observations available for plotting.")
    points = [(row["actual_mcs"], row["accepted_exchanges"]) for row in observations]
    if any(x is None or y is None for x, y in points):
        raise ValueError("The selected series is missing a reached MCS or an exchange count.")
    clock = run.metadata["clock"]
    # Importing this optional dependency is confined to the plotting command.
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    figure = Figure(figsize=(7, 4.4), dpi=144, layout="constrained")
    canvas = FigureCanvasAgg(figure)
    ax = figure.subplots()
    ax.plot(*zip(*points), color="#195578", linewidth=1.3, marker="o", markersize=5)
    ax.set(xlabel=f"Reached time (MCS, {clock})", ylabel="Cumulative accepted exchanges (count)",
           title=f"{run_dir.name}  |  {run.metadata['model']['lattice']['preset'].upper()}  |  seed {run.metadata['seed']}")
    ax.grid(axis="y", color="0.88")
    ax.spines[["right", "top"]].set_visible(False)
    frame = None
    if run.frames:
        saved = run.frames[-1]
        codes = run.occupations(saved.ordinal)
        frame = {"ordinal": saved.ordinal, "target_mcs": saved.target_mcs,
                 "counts": {label: codes.count(code) for code, label in enumerate(run.species)}}
    image = io.BytesIO()
    canvas.print_png(image)
    with output.open("xb") as destination:
        destination.write(image.getvalue())
    return {"clock": clock, "columns": ["actual_mcs", "accepted_exchanges"], "points": points,
            "last_saved_frame": frame, "output": str(output)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("output", type=Path, help="New PNG outside the result directory")
    args = parser.parse_args()
    try:
        print(json.dumps(plot(args.run, args.output), indent=2))
    except (ValueError, OSError, ImportError) as error:
        parser.exit(2, f"Plot failed: {error}\n")
