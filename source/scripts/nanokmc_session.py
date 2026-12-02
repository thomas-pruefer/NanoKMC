"""Drive a persistent native NanoKMC exchange session from Python.

Use a separate run directory for each session with a time-zero configuration,
AttemptClock=exact and particle identity tracking disabled. The child inherits
the environment by default. On Windows the installed compiler runtime DLLs and
the project's zip.cmd/unzip.cmd adapters must be on its PATH; an explicit
subprocess environment may also be supplied via env. Use a context manager.
Snapshots and any external driver RNG state are the controller's responsibility.
"""

import operator
import subprocess
from collections import deque
from pathlib import Path


class Session:
    """The native process owns the lattice, its active list and the exchange RNG.

    A session has one synchronous controller. Each call completes before the
    next begins. Site IDs are zero based and remain stable throughout the run.
    """

    def __init__(self, executable, run_directory, *, env=None):
        self._process = subprocess.Popen(
            [str(Path(executable).resolve()), "--session", str(Path(run_directory).resolve())],
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            env=env,
        )
        self._messages = deque(maxlen=8)
        try:
            if self._reply() != b"READY":
                raise RuntimeError("Unexpected NanoKMC session greeting")
        except BaseException:
            self._discard()
            raise

    def _discard(self):
        process = self._process
        if process is None:
            return
        if process.poll() is None:
            process.kill()
        process.wait()
        process.stdin.close()
        process.stdout.close()
        self._process = None

    def _reply(self):
        for line in self._process.stdout:
            if line.startswith(b"NKMC1 "):
                return line[6:].rstrip(b"\r\n")
            self._messages.append(line.decode("utf-8", errors="replace").strip())
        code = self._process.wait()
        diagnostics = "\n".join(self._messages)
        raise RuntimeError(f"NanoKMC exited with code {code} before replying\n{diagnostics}")

    def _command(self, command):
        if self._process is None:
            raise RuntimeError("The NanoKMC session is closed")
        try:
            self._process.stdin.write(command + b"\n")
            self._process.stdin.flush()
        except (BrokenPipeError, OSError) as error:
            self._discard()
            raise RuntimeError("NanoKMC closed its command pipe") from error
        reply = self._reply()
        if reply == b"OK":
            return b""
        if reply.startswith(b"OK "):
            return reply[3:]
        if reply.startswith(b"ERROR "):
            raise ValueError(reply[6:].decode("utf-8", errors="replace"))
        raise RuntimeError(f"Invalid NanoKMC session reply {reply!r}")

    @staticmethod
    def _site_query(command, sites):
        ids = [str(operator.index(site)) for site in sites]
        return f"{command} {len(ids)} {' '.join(ids)}".encode("ascii")

    def advance_to(self, attempt):
        """Complete every original trial through the absolute integer target."""
        self._command(f"advance {operator.index(attempt)}".encode("ascii"))

    def read(self, sites):
        """Read the occupation labels of the requested sites in input order."""
        return list(map(int, self._command(self._site_query("read", sites)).split()))

    def apply(self, changes):
        """Commit unique (site ID, replacement species ID) pairs as one batch."""
        edits = [f"{operator.index(site)} {operator.index(label)}" for site, label in changes]
        self._command(f"apply {len(edits)} {' '.join(edits)}".encode("ascii"))

    def stats(self):
        """Return the original attempts, eligible bonds, bulk counters and site count."""
        values = self._command(b"stats").split()
        if len(values) != 5:
            raise RuntimeError("Incomplete NanoKMC session statistics")
        return dict(zip(("attempt", "eligible", "accepted", "selected", "sites"), map(int, values)))

    def inventory(self):
        """Return the current number of occupied sites per declared species."""
        return list(map(int, self._command(b"inventory").split()))

    def coordinates(self, sites):
        """Return FCC half-cell coordinates or integer configured-grid coordinates."""
        values = map(int, self._command(self._site_query("coordinates", sites)).split())
        return list(zip(values, values, values))

    def species_names(self):
        """Return names from the input in zero-based species-ID order."""
        names = self._command(b"names").split()
        return [bytes.fromhex(name[1:].decode("ascii")).decode("utf-8") for name in names]

    def validate(self):
        """Audit the native population, active list and enabled acceptance caches."""
        self._command(b"validate")

    def close(self):
        """Release the native session; read the desired final occupations first."""
        if self._process is None:
            return
        try:
            self._command(b"close")
            self._process.wait()
        finally:
            self._discard()

    def __enter__(self):
        return self

    def __exit__(self, exc_type, exc, traceback):
        if exc_type is None:
            self.close()
        else:
            self._discard()
