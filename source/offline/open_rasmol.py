# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Open a prepared RasMol view with a process-local Windows profile and PATH."""
import argparse
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def raswin_environment(app, profile):
    keep = ("SystemRoot", "WINDIR", "USERNAME", "ComSpec", "SystemDrive", "ProgramFiles")
    env = {key: os.environ[key] for key in keep if key in os.environ}
    for key in ("TEMP", "TMP", "HOME", "USERPROFILE", "APPDATA", "LOCALAPPDATA", "RASMOLFLAGPATH"):
        env[key] = str(profile)
    env["RASMOLPATH"] = str(app.parent)
    env["PATH"] = os.path.join(os.environ["SystemRoot"], "System32")
    return env


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("view", type=Path, help="derived directory created by rasmol_view.py")
    parser.add_argument("--app", type=Path, required=True, help="installed raswin.exe")
    parser.add_argument("--profile-parent", type=Path, required=True, help="existing short writable scratch directory")
    args = parser.parse_args()
    app, view = args.app.resolve(), args.view.resolve()
    try:
        if not app.is_file() or not all((view / f).is_file() for f in ("view.rsm", "sites.xyz", "legend.json")):
            parser.error("Expected raswin.exe and a complete prepared view directory")
        parent = args.profile_parent.resolve(strict=True)
        if any((p / name).is_file() for p in (parent, *parent.parents)
               for name in ("case.toml", "run.json", "nanokmc.in")):
            parser.error("Choose a profile parent outside source cases and results")
        with TemporaryDirectory(prefix="rw", dir=parent) as profile:
            cp = subprocess.run([app, "-noconnect", "-script", "view.rsm"], cwd=view,
                                env=raswin_environment(app, profile))
    except OSError as error:
        parser.exit(2, f"Cannot open RasMol: {error}\n")
    raise SystemExit(cp.returncode)


if __name__ == "__main__":
    main()
