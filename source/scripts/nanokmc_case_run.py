"""Public case-folder entry point. The native executable owns all evolution."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
from time import perf_counter

from nanokmc_case_input import prepare_case, sha256
from nanokmc_case_output import publish_json, run_metadata, write_outputs


def failed_run(result, error):
    publish_json(Path(result) / "run.json", {"schema": 1, "status": "failed", "error": str(error)})


def prepare_new(manifest_or_dir, result_dir, *, editable=False):
    manifest = Path(manifest_or_dir).resolve()
    if manifest.is_dir():
        manifest = manifest / "case.toml"
    if not manifest.is_file():
        raise ValueError(f"Cannot find case manifest: {manifest}")
    result = Path(result_dir).resolve()
    if result.is_relative_to(manifest.parent):
        raise ValueError("Choose a fresh output directory outside the input case folder.")
    result.mkdir(parents=True, exist_ok=False)
    native = result / "native"
    try:
        description = prepare_case(manifest, native, editable=editable)
    except Exception as error:
        failed_run(result, error)
        raise
    return description, native


def native_environment(executable, native_dir):
    env = os.environ.copy()
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    if os.name == "nt":
        tools = Path(executable).resolve().parent / "nanokmc_io" / "tools"
        env["PATH"] = str(tools) + os.pathsep + env.get("PATH", "")
        env["NANOKMC_CASE_NATIVE"] = str(Path(native_dir).resolve())
    return env


def identify_worker(executable, prepared):
    """Bind this staged case to a compatible worker and its companion tools."""
    query = subprocess.run([str(executable), "--worker-info"], capture_output=True,
                           encoding="utf-8", errors="replace")
    if query.returncode:
        raise ValueError(f"Worker does not support the public case interface: {executable}\n{query.stderr.strip()}")
    info = json.loads(query.stdout)
    if not isinstance(info, dict) or info.get("public_case_protocol") != 1:
        raise ValueError(f"Incompatible public case protocol in {executable}")
    if prepared["resolved_configuration"]["run"]["profile"] != "off" and not info["profiling"]:
        raise ValueError("Profiling requires an instrumented worker. Select the installed profiling executable "
                         "or set run.profile to off.")

    bundle = executable.parent / "nanokmc_io"
    names = ["nanokmc_case_input.py", "nanokmc_case_output.py", "nanokmc_case_run.py",
             "nanokmc_case_session.py", "nanokmc_profile_estimate.py", "nanokmc_session.py"]
    if os.name == "nt":
        names.extend(["tools/archive_adapter.py", "tools/unzip.cmd", "tools/zip.cmd"])
    hashes = {name: sha256(bundle / name) for name in sorted(names)}
    manifest = "".join(f"{digest}  {name}\n" for name, digest in hashes.items())
    if hashlib.sha256(manifest.encode("utf-8")).hexdigest() != info["case_bundle_sha256"]:
        raise ValueError(f"Companion files do not match the selected worker. Restore its complete nanokmc_io bundle: {bundle}")
    for name, digest in hashes.items():
        if not name.startswith("nanokmc_"):
            continue
        module = sys.modules.get(Path(name).stem)
        loaded = Path(module.__file__).resolve() if module is not None else None
        if name == "nanokmc_case_run.py":
            loaded = Path(__file__).resolve()
        if loaded and loaded != bundle / name and sha256(loaded) != digest:
            raise ValueError(f"Loaded Python adapter {loaded} does not match worker companion {bundle / name}")
    prepared["tools"] = hashes
    prepared["worker"] = dict(info, path=str(executable), sha256=sha256(executable))


def execute_case(executable, manifest, result_dir, *, validate_only):
    start = perf_counter()
    executable = Path(executable).resolve(strict=True)
    result = Path(result_dir).resolve()
    prepared, native = prepare_new(manifest, result)
    log = native / "console.log"
    try:
        identify_worker(executable, prepared)
        command = [str(executable), "--validate-native", str(native)] if validate_only else [str(executable), str(native)]
        with log.open("xb") as sink:
            launch = perf_counter()
            worker = subprocess.run(command, cwd=native, stdout=sink,
                                    stderr=subprocess.STDOUT, env=native_environment(executable, native))
            process_seconds = perf_counter() - launch
        if worker.returncode:
            text = log.read_text(encoding="utf-8", errors="replace").strip().splitlines()
            raise RuntimeError(f"Native solver exited with {worker.returncode}: " +
                               "\n".join(text[-5:]) + f"\nFull log: {log}")
        if validate_only:
            receipt = run_metadata(prepared, result, log)
            receipt.update(status="validated", observation_count=0)
            publish_json(result / "run.json", receipt)
            return receipt
        receipt = write_outputs(native, result, prepared,
                                process_seconds=process_seconds, native_log=log, started_at=start,
                                prepare_seconds=launch - start)
        return receipt
    except Exception as error:
        failed_run(result, error)
        raise


def validate_case(executable, manifest, result_dir):
    """Prepare case.toml and initialize the selected native model without advancing it."""
    return execute_case(executable, manifest, result_dir, validate_only=True)


def run_case(executable, manifest, result_dir):
    """Run case.toml with the selected installed worker; return its run.json receipt."""
    return execute_case(executable, manifest, result_dir, validate_only=False)


def main():
    cli = argparse.ArgumentParser(prog="nanokmc case", allow_abbrev=False,
                                  description="Run case.toml into a new result directory.")
    cli.add_argument("case", type=Path, help="case folder or case.toml")
    cli.add_argument("--output", type=Path, required=True, help="new result directory")
    cli.add_argument("--validate", action="store_true", help="prepare and validate the native model without advancing")
    cli.add_argument("--case-protocol", choices=["1"], help=argparse.SUPPRESS)
    cli.add_argument("--exe", type=Path, required=True, help=argparse.SUPPRESS)
    args = cli.parse_args()
    try:
        action = validate_case if args.validate else run_case
        receipt = action(args.exe, args.case, args.output)
    except (OSError, ValueError, RuntimeError, KeyError) as error:
        print(f"NanoKMC case: {error}", file=sys.stderr)
        return 2
    print(f"{receipt['status'].capitalize()}: {(args.output / 'run.json').resolve()}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
