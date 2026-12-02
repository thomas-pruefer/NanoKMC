"""A three-site periodic ring represents one logical spin. Rows use public site IDs."""
import hashlib
import itertools
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def adapter(worker):
    worker = Path(worker).resolve(strict=True)
    helpers = str(worker.parent / "nanokmc_io")
    if helpers not in sys.path:
        sys.path.insert(0, helpers)
    from nanokmc_case_session import CaseSession
    return CaseSession


def labels(spins):
    require(set(spins) <= {-1, 1} and len(spins) >= 3, "Invalid logical ring")
    first = (1 - np.asarray(spins, dtype=np.int8)) // 2
    return np.column_stack((first, 1 - first, np.full(len(first), 2))).astype(np.uint8)


def decode(frame):
    rings = np.asarray(frame, dtype=np.int8).reshape(-1, 3)
    require(np.all(rings[:, 2] == 2) and np.all((rings[:, 0] == 0) | (rings[:, 0] == 1))
            and np.all(rings[:, 1] == 1 - rings[:, 0]), "Invalid complementary occupations")
    return 1 - 2 * rings[:, 0]


def table(gamma):
    require(0 <= gamma <= 1, "Invalid interaction")
    values = []
    for a, b, left, right in itertools.product(range(3), repeat=4):
        if {a,b} != {0,1} or 2 in (left,right):
            values.append(0.)
        else:
            local_field = (1 - 2*a) * ((1 - 2*left) + (1 - 2*right))
            values.append(.5 * (1 - .5 * gamma * local_field))
    return values


def inputs(folder, spins, gamma, seed, max_mcs, events=False):
    folder.mkdir(parents=True, exist_ok=False)
    species = ("A", "B", "pad")
    order = labels(spins).ravel()
    (folder/"sites.csv").write_bytes(("site_id,label\n" + "".join(
        f"{i},{species[v]}\n" for i,v in enumerate(order))).encode())
    (folder/"stencil.dat").write_bytes(b"0 -1 0 0\n0 1 0 0\n")
    (folder/"table.dat").write_bytes(("".join(f"{p:.17g}\n" for p in table(gamma))).encode())
    template = (HERE/"case.toml.in").read_text()
    for k,v in dict(N=len(spins), SEED=seed, UNTIL=max_mcs,
                    EVENT=",accepted_events=true" if events else "").items():
        template = template.replace("@"+k+"@", str(v))
    (folder/"case.toml").write_bytes(template.encode())
    return folder/"case.toml"


def schedule(times, n, key):
    """Fixed observation times, expressed in units of 1/alpha."""
    times = np.asarray(times, dtype=float)
    require(times[0] == 0 and np.all(np.isfinite(times)) and np.all(np.diff(times) >= 0),
            "Times must start at zero and increase")
    native, clock = np.random.SeedSequence(key).spawn(2)
    seed = int(native.generate_state(1)[0]) % 2147483646 + 1
    counts = np.random.default_rng(clock).poisson(3*n*np.diff(times))
    return seed, np.r_[0, np.cumsum(counts)].astype(np.int64)
