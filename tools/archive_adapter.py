"""Project-local I/O adapter for the exact zip/unzip CLI used by NanoKMC.

No simulation logic. Supports lattice, geometry, and exact attempt checkpoints.
"""
from pathlib import Path
import os
import re
import shutil
import sys
import tempfile
import zipfile


TOOLS = Path(__file__).resolve().parent
CANDIDATE = TOOLS.parent
ROOT = CANDIDATE.parent.parent
RUNS = ROOT / "documentation" / "runs"
RUN = Path.cwd().resolve()
STATE = re.compile(r"\d{8,10}\.(?:dat|zip)$")
ATTEMPT = re.compile(r"\d{8,10}\.attempt$")


def local(value):
    path = (RUN / value).resolve()
    if not path.is_relative_to(RUN):
        raise ValueError(f"archive path escapes this run: {value}")
    return path


def zip_states(args):
    move = True
    if args[:3] == ["-o", "-q", "-m"] and len(args) in (5, 6):
        arc, source = map(local, args[3:5])
        if arc.parent != local("output/bit") or not STATE.fullmatch(arc.name):
            raise ValueError("invalid per-state archive")
        if source.parent != RUN or source.name != arc.stem + ".dat":
            raise ValueError("invalid per-state input")
        sources = [source]
        if len(args) == 6:
            geometry = local(args[5])
            if geometry.parent != RUN or geometry.name != arc.stem + ".geometry":
                raise ValueError("invalid packed geometry metadata")
            sources.append(geometry)
        compress = zipfile.ZIP_DEFLATED
    elif args[:4] == ["-0", "-o", "-q", "-m"] and len(args) == 6:
        arc = local(args[4])
        pattern = args[5].replace("\\", "/")
        if arc != local("output/bit/data.zip") or pattern not in ("output/bit/0*.zip", "output/bit/[0-9]*.zip"):
            raise ValueError("invalid consolidated archive arguments")
        sources = sorted(p.resolve() for p in arc.parent.glob(Path(pattern).name))
        if not sources or any(p.parent != arc.parent or not STATE.fullmatch(p.name) for p in sources):
            raise ValueError("invalid nested archive list")
        compress = zipfile.ZIP_STORED
    elif args[:2] == ["-0", "-q"] and len(args) == 5:
        arc = local(args[2])
        patterns = [arg.replace("\\", "/") for arg in args[3:]]
        if arc != local("output/bit/data.zip") or patterns != ["output/bit/[0-9]*.zip", "output/bit/*.attempt"]:
            raise ValueError("invalid clock archive arguments")
        sources = sorted(p.resolve() for p in arc.parent.glob("*.attempt"))
        if not sources or any(p.parent != arc.parent or not ATTEMPT.fullmatch(p.name) for p in sources):
            raise ValueError("invalid clock continuation list")
        lattices = sorted(p.resolve() for p in arc.parent.glob("[0-9]*.zip"))
        if not lattices or any(p.parent != arc.parent or not STATE.fullmatch(p.name) for p in lattices):
            raise ValueError("invalid clock lattice list")
        if {p.stem for p in sources} != {p.stem for p in lattices}:
            raise ValueError("every exact clock file must have a corresponding packed lattice")
        sources += lattices
        compress = zipfile.ZIP_STORED
        move = False
    else:
        raise ValueError(f"unsupported zip options: {args}")
    # Preserve sources unless the archive has been successfully written and checked.
    with tempfile.TemporaryDirectory(prefix=arc.name + "-", dir=arc.parent) as scratch:
        temp = Path(scratch) / "archive.partial"
        with zipfile.ZipFile(temp, "x", compression=compress) as z:
            if arc.exists():  # Preserve existing checkpoints for a resumed run, if applicable.
                names = {p.relative_to(RUN).as_posix() for p in sources}
                with zipfile.ZipFile(arc) as old:
                    for entry in old.infolist():
                        if entry.filename not in names:
                            z.writestr(entry, old.read(entry))
            for source in sources:
                z.write(source, source.relative_to(RUN).as_posix())
        with zipfile.ZipFile(temp) as z:
            if z.testzip() is not None:
                raise ValueError("archive CRC check failed")
        temp.replace(arc)
    if move:
        for source in sources:
            source.unlink()


def member_target(entry, arc, directory):
    member = Path(entry.filename.replace("\\", "/"))
    if member.is_absolute() or member.drive or ".." in member.parts or entry.is_dir():
        raise ValueError(f"unsupported archive member: {entry.filename}")
    if arc.name == "data.zip":
        valid = (member.parent == Path("output/bit")
                 and ((STATE.fullmatch(member.name) and member.suffix == ".zip")
                      or ATTEMPT.fullmatch(member.name)))
    else:
        valid = member.parent == Path(".") and member.name in (arc.stem + ".dat", arc.stem + ".geometry")
    if not valid:
        raise ValueError(f"unsupported archive member: {entry.filename}")
    return directory / member.name


def validate_packed(path):
    # An intact outer ZIP member may itself contain a truncated or corrupt
    # lattice archive. Verify it before displacing any loose recovery file.
    with zipfile.ZipFile(path) as packed:
        entries = packed.infolist()
        names = {member_target(entry, path, path.parent).name for entry in entries}
        if len(names) != len(entries) or path.stem + ".dat" not in names:
            raise ValueError(f"{path.name}: missing or duplicate packed checkpoint member")
        bad = packed.testzip()
        if bad is not None:
            raise ValueError(f"{path.name}: CRC check failed for {bad}")


def unzip_states(args):
    if args[:2] != ["-o", "-q"] or len(args) not in (3, 5):
        raise ValueError(f"unsupported unzip options: {args}")
    arc = local(args[2])
    if arc.parent != local("output/bit") or arc.suffix != ".zip" or not (arc.name == "data.zip" or STATE.fullmatch(arc.name)):
        raise ValueError("invalid archive input")
    directory = arc.parent if arc.name == "data.zip" else RUN
    if len(args) == 5:
        if (arc.name == "data.zip" or args[3] != "-d"
                or not re.fullmatch(r"\.nanokmc-restore-" + re.escape(arc.stem) + r"-[0-9]+", args[4])):
            raise ValueError("invalid packed checkpoint scratch directory")
        directory = RUN / args[4]
        if directory.resolve() != directory or not directory.is_dir():
            raise ValueError("expected a private checkpoint scratch directory")

    # Exclusive ownership serializes cooperating restores to this destination.
    work = directory / ".nanokmc-extract"
    work.mkdir()
    staged, backups = work / "staged", work / "backups"
    keep_backups = False
    committed = False
    try:
        staged.mkdir()
        backups.mkdir()
        targets = set()
        with zipfile.ZipFile(arc) as z:
            for entry in z.infolist():
                target = member_target(entry, arc, directory)
                if target in targets:
                    raise ValueError(f"duplicate checkpoint destination: {target.name}")
                if target.is_symlink() or (target.exists() and not target.is_file()):
                    raise ValueError(f"expected a regular checkpoint destination: {target.name}")
                targets.add(target)
                # Reading to EOF verifies the ZIP member CRC before publication.
                with z.open(entry) as source, (staged / target.name).open("xb") as output:
                    shutil.copyfileobj(source, output)
                if target.suffix == ".zip":
                    validate_packed(staged / target.name)
        if arc.name == "data.zip":
            if not any(p.suffix == ".zip" for p in targets):
                raise ValueError("checkpoint archive has no packed lattices")
            if any(p.with_suffix(".zip") not in targets for p in targets if p.suffix == ".attempt"):
                raise ValueError("checkpoint continuation has no matching packed lattice")
        elif directory / (arc.stem + ".dat") not in targets:
            raise ValueError("packed checkpoint is missing its occupation member")

        # Journal each successful rename. Prior files stay on the same volume
        # and retain their data and metadata. Reverse both kinds of operation.
        replaced = []
        published = []
        try:
            for target in sorted(targets):
                if target.exists():
                    target.rename(backups / target.name)
                    replaced.append(target)
                (staged / target.name).rename(target)
                published.append(target)
            committed = True
        except OSError:
            try:
                for target in reversed(published):
                    target.unlink()
                for target in reversed(replaced):
                    (backups / target.name).rename(target)
            except OSError as recovery_error:
                keep_backups = True
                raise OSError(f"checkpoint rollback failed; preserve recovery files in {work}") from recovery_error
            raise
    finally:
        if not keep_backups:
            try:
                shutil.rmtree(work)
            except OSError as error:
                if not committed:
                    raise
                print(f"NanoKMC archive adapter: extraction complete; could not clean {work}: {error}", file=sys.stderr)


if __name__ == "__main__":
    try:
        validation = (CANDIDATE / "source/validation").resolve()
        testing = (CANDIDATE / "build/Testing").resolve()
        package_runs = (CANDIDATE / "runs").resolve()
        validation_parts = RUN.relative_to(validation).parts if RUN.is_relative_to(validation) else ()
        case_native = os.environ.get("NANOKMC_CASE_NATIVE")
        allowed = ((case_native and RUN == Path(case_native).resolve())
                   or (RUN.is_relative_to(RUNS.resolve()) and RUN != RUNS.resolve())
                   or (validation_parts and validation_parts[0].startswith("_"))
                   or (RUN.is_relative_to(testing) and RUN != testing)
                   or (RUN.is_relative_to(package_runs) and RUN != package_runs))
        if not allowed:
            raise ValueError("archive operation outside the active case or a project run directory")
        if sys.argv[1] == "zip":
            zip_states(sys.argv[2:])
        elif sys.argv[1] == "unzip":
            unzip_states(sys.argv[2:])
        else:
            raise ValueError("unsupported operation")
    except (OSError, ValueError, IndexError, zipfile.BadZipFile) as error:
        print(f"NanoKMC archive adapter: {error}", file=sys.stderr)
        sys.exit(1)
