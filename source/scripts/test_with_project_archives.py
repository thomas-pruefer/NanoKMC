"""Run the standalone project's Windows CTest suite with its scoped ZIP adapter."""
import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    source = Path(__file__).resolve().parents[1]
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-dir", type=Path, default=source.parent / "build")
    parser.add_argument("--runs-dir", type=Path, help="Parent for a fresh CTest log and temporary files")
    args = parser.parse_args()
    build = args.build_dir.resolve()
    template = (build / "CTestTestfile.cmake").read_text(encoding="utf-8")
    source_header = "# Source directory: "
    source_paths = [Path(line[len(source_header):]).resolve() for line in template.splitlines()
                    if line.startswith(source_header)]
    if source_paths != [source]:
        parser.error(f"The CTest file in {build} does not register this source directory: {source}")
    if not any(line.startswith("add_test(") for line in template.splitlines()):
        parser.error(f"No tests registered in {build}")
    runs = (args.runs_dir or build / "Testing" / "archive-tests").resolve()
    if runs.is_relative_to(source):
        parser.error("Choose a run directory outside the source checkout with --runs-dir")
    runs.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix="repository_", dir=runs))
    # Absolute executable and fixture paths retain their original build bindings.
    (run / "CTestTestfile.cmake").write_text(template, encoding="utf-8")
    temp = run / "temp"
    temp.mkdir()
    env = dict(os.environ, TEMP=str(temp), TMP=str(temp), TMPDIR=str(temp),
               PYTHONDONTWRITEBYTECODE="1", PYTHONUTF8="1")
    env["PATH"] = os.pathsep.join((str(build / "nanokmc_io/tools"), str(Path(sys.executable).parent), env["PATH"]))
    print(run, flush=True)
    return subprocess.run(["ctest", "--test-dir", str(run), "--output-on-failure",
                           "--output-log", str(run / "ctest.log")], env=env).returncode


if __name__ == "__main__":
    raise SystemExit(main())
