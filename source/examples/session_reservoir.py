"""Run an exchange model coupled to a stochastic reservoir on one FCC plane."""

import argparse
from pathlib import Path
import random
import sys
import tempfile


SOURCE = Path(__file__).resolve().parents[1]


def run_example(executable, work_dir, solver):
    sys.path.insert(0, str(Path(executable).resolve().parent / "nanokmc_io"))
    from nanokmc_case_run import native_environment
    from nanokmc_session import Session

    template = SOURCE / "examples" / {
        "binary": "active_filtered_binary_nn",
        "generic": "active_filtered_generic",
    }[solver]
    work_dir.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix="reservoir_", dir=work_dir))
    (run / "output").mkdir()
    settings = (template / "nanokmc.in").read_text(encoding="utf-8")
    (run / "nanokmc.in").write_text(
        settings + "\nAttemptClock=exact;\nParticleTracking=off;\n", encoding="utf-8"
    )
    (run / "output/CalcData.csv").write_text("0;0;0;0;0;0;0;\n", encoding="ascii")
    reservoir_rng = random.Random(6251)

    with Session(executable, run, env=native_environment(executable, run)) as session:
        n = session.stats()["sites"]
        positions = session.coordinates(range(n))
        surface = [site for site, (_, _, z) in enumerate(positions) if z == 0]
        if not surface:
            raise RuntimeError("The selected lattice has no sites on the reservoir plane")
        for sweep in range(1, 5):
            session.advance_to(sweep * n)
            old = session.read(surface)
            new = [int(reservoir_rng.random() < 0.3) for _ in surface]
            edits = [(site, b) for site, a, b in zip(surface, old, new) if a != b]
            session.apply(edits)
            if session.read(surface) != new:
                raise RuntimeError("Reservoir occupations differ from the requested update")
            print(f"MCS {sweep}: {len(edits)} changed sites, {session.stats()['eligible']} eligible bonds")
        session.validate()
    print(f"Run directory: {run}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--solver", choices=("binary", "generic"), default="binary")
    args = parser.parse_args()
    run_example(args.exe.resolve(), args.work_dir.resolve(), args.solver)
