"""Acquire immutable native spin trajectories at independently Poissonized observation indices."""
import json
import time
from pathlib import Path
import numpy as np
from model import digest, adapter, decode, inputs, require, schedule


def trajectory(worker, folder, spins, gamma, times, key, *, events=False, targets=None):
    worker, folder = Path(worker).resolve(), Path(folder)
    folder.mkdir(parents=True, exist_ok=False)
    n = len(spins)
    session_type = adapter(worker)
    seed, attempts = schedule(times,n,key)
    if targets is not None:  # Exact-attempt partition controls only.
        attempts = np.asarray(targets,dtype=np.int64)
    begin = time.perf_counter()
    case = inputs(folder/"input", spins, gamma, seed, int(attempts[-1])//(3*n)+2, events)
    frames, counters = [], []
    advance_s = read_s = 0.
    with session_type(worker, case, folder/"run", controller=dict(name="E06 fixed-time observations",
                      key=list(key), native_seed=seed)) as session:
        for index in attempts:
            start = time.perf_counter()
            session.advance_to(int(index))
            advance_s += time.perf_counter()-start
            start = time.perf_counter()
            frame = decode(session.read(range(3*n)))
            stats = session.stats()
            require(stats["attempt"] == index and stats["eligible"] == n, "Attempt/eligibility mismatch")
            frames.append(frame)
            counters.append([index, stats["selected"], stats["accepted"]])
            read_s += time.perf_counter()-start
        session.validate()
        require(session.inventory() == [n,n,n] and np.array_equal(frames[0], spins),
                "Inventory or initial-state mismatch")
    wall_s = time.perf_counter()-begin
    spins_out = np.array(frames, dtype=np.int8)
    np.savez_compressed(folder/"observations.npz", times=times, spins=spins_out, counters=counters)
    metadata = dict(key=list(key), native_seed=seed, worker=digest(worker), n=n, gamma=gamma,
                    path_wall_s=wall_s, advance_wall_s=advance_s, read_decode_stats_wall_s=read_s,
                    attempts=int(attempts[-1]), selected=int(counters[-1][1]), flips=int(counters[-1][2]))
    (folder/"path.json").write_text(json.dumps(metadata,indent=2)+"\n")
    return metadata
