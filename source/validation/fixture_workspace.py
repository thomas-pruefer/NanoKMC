# SPDX-FileCopyrightText: 2026 Thomas Prüfer
# SPDX-License-Identifier: BSD-3-Clause

"""Prepare private, writable copies of small validation input trees."""
import os
from pathlib import Path
import shutil


def copy_case(source, destination):
    # Preserve fixture bytes, including empty directories. The new run needs
    # writable files and directories even when the source is read-only.
    for directory, _, files in os.walk(source):
        target = destination / Path(directory).relative_to(source)
        target.mkdir(parents=True, exist_ok=True)
        for name in files:
            shutil.copyfile(Path(directory) / name, target / name)
