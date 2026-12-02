"""Measure A components and A–B Wigner–Seitz faces in saved periodic FCC frames."""
import argparse
import csv
from dataclasses import dataclass
import gzip
import hashlib
import io
import itertools
import json
import math
from pathlib import Path
import platform
import tempfile
import time

import numpy as np


OFFSETS = tuple(v for v in itertools.product((-1, 0, 1), repeat=3) if sum(i*i for i in v) == 2)
FORWARD = tuple(v for v in OFFSETS if v > (0, 0, 0))


def require(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def observations(run_dir):
    with (Path(run_dir)/"observations.csv").open(newline="", encoding="utf-8-sig") as f:
        return list(csv.DictReader(f))


def load_frame(run_dir, target_mcs):
    """Read the recorded frame offset; the fixed-site ordering is x,y,z (z fastest)."""
    run_dir = Path(run_dir)
    resolved = json.loads((run_dir/"resolved.json").read_text(encoding="utf-8-sig"))
    geometry = resolved["lattice"]
    require(resolved["species"] == ["A", "B"] and geometry["preset"] == "fcc"
            and geometry["boundary"] == "periodic", "Expected E01 periodic FCC with A,B species")
    dims = tuple(int(d) for d in geometry["dimensions"])
    frames = [r for r in observations(run_dir) if int(r["target_mcs"]) == target_mcs]
    require(len(frames) == 1, f"Missing or duplicate scalar observation at {target_mcs}")
    row = frames[0]
    offset = int(row["frame_offset_bytes"])
    n = math.prod(dims)//2
    require(n == geometry["site_count"] and offset >= 0 and offset % n == 0, "Invalid frame offset")
    with (run_dir/"occupations.u8").open("rb") as stream:
        stream.seek(offset)
        codes = np.frombuffer(stream.read(n), dtype=np.uint8)
    require(len(codes) == n and np.all(codes <= 1), "Incomplete frame or unsupported labels")
    n_b = int(codes.sum(dtype=np.int64))
    require(n_b == int(row["count_1"]) and n-n_b == int(row["count_0"]), "Frame/scalar inventory mismatch")
    return row, dims, codes


@dataclass
class Components:
    """Atom vectors follow ascending A site ID; component arrays follow ascending minimum site ID."""
    a_ids: np.ndarray
    a_xyz: np.ndarray
    open_bonds: np.ndarray
    component_id: np.ndarray
    sizes: np.ndarray
    component_open: np.ndarray
    min_site_ids: np.ndarray


def classify(codes, dims):
    """Build A-A components and their A–B face counts, with minimum-image periodic wrapping."""
    require(len(dims) == 3 and all(d >= 4 and d % 2 == 0 for d in dims),
            "Use even FCC half-grid extents of at least four on every axis")
    codes = np.asarray(codes)
    n = math.prod(dims)//2
    require(codes.shape == (n,) and np.all((codes == 0) | (codes == 1)), "Expected a binary FCC frame")
    ids = np.flatnonzero(codes == 0).astype(np.int32)
    nx, ny, nz = dims
    x = ids // (ny*(nz//2))
    y = (ids // (nz//2)) % ny
    z = 2*(ids % (nz//2)) + ((x+y) & 1)
    xyz = np.column_stack((x, y, z))
    rank = np.full(n, -1, dtype=np.int32)
    rank[ids] = np.arange(len(ids), dtype=np.int32)
    degree = np.zeros(len(ids), dtype=np.uint8)
    sources, destinations = [], []
    for dx, dy, dz in OFFSETS:
        neighbour = (((x+dx) % nx)*ny + (y+dy) % ny)*(nz//2) + ((z+dz) % nz)//2
        adjacent = rank[neighbour]
        matched = adjacent >= 0
        degree += matched
        if (dx, dy, dz) in FORWARD:
            sources.append(np.flatnonzero(matched).astype(np.int32))
            destinations.append(adjacent[matched])
    left, right = np.concatenate(sources), np.concatenate(destinations)
    require(2*len(left) == int(degree.sum(dtype=np.int64)), "A-A incidence mismatch")
    # Each iteration links the larger of two neighbouring roots to a lower root.
    # Following parent pointers therefore terminates at the minimum ID in the component.
    parent = np.arange(len(ids), dtype=np.int32)
    while len(left):
        left, right = parent[left], parent[right]
        different = left != right
        if not different.any():
            break
        left, right = left[different], right[different]
        np.minimum.at(parent, np.maximum(left, right), np.minimum(left, right))
        while True:
            shorter = parent[parent]
            if np.array_equal(shorter, parent):
                break
            parent = shorter
    roots, membership, sizes = np.unique(parent, return_inverse=True, return_counts=True)
    opened = 12-degree
    # int64 addition preserves integer face counts; each unlike edge has exactly one A endpoint.
    cuts = np.zeros(len(sizes), dtype=np.int64)
    np.add.at(cuts, membership, opened)
    require(int(sizes.sum()) == len(ids) and int(cuts.sum()) == int(opened.sum()), "Incomplete partition")
    return Components(ids, xyz, opened, membership.astype(np.int32), sizes, cuts, ids[roots])


def summarize(frame, n_sites, cutoff, a_nm):
    require(cutoff >= 1 and math.isfinite(a_nm) and a_nm > 0, "Invalid cutoff or lattice constant")
    n_a = len(frame.a_ids)
    n_b = n_sites-n_a
    sizes, cuts = frame.sizes, frame.component_open
    resolved = sizes >= cutoff
    populations = sizes[resolved]
    r_count = len(populations)
    r_a = int(populations.sum())
    unresolved = n_a-r_a
    matrix = n_b+unresolved
    face = a_nm*a_nm/(4*math.sqrt(2))
    site_volume = a_nm**3/4
    radii = np.cbrt(3*populations*site_volume/(4*math.pi))
    faces = int(cuts.sum())
    resolved_faces = int(cuts[resolved].sum())
    n1 = int((sizes==1).sum())
    n2 = int((sizes==2).sum())
    return dict(cutoff=cutoff, sites=n_sites, A_sites=n_a, B_sites=n_b,
                all_components=len(sizes), resolved_clusters=r_count, A_resolved=r_a,
                monomers=n1, dimers=n2, small_aggregate_sites=int(sizes[(sizes>=3)&(~resolved)].sum()),
                small_aggregates=int(np.count_nonzero((sizes>=3)&(~resolved))),
                A_dissolved=unresolved, matrix_sites=matrix,
                dissolved_A_fraction=(unresolved/matrix if matrix else None),
                A_monomer_fraction_in_matrix=(n1/matrix if matrix and cutoff>1 else None),
                mean_resolved_size=(r_a/r_count if r_count else None),
                mean_radius_nm=(float(radii.mean()) if r_count else None),
                resolved_volume_nm3=r_a*site_volume, largest_cluster=int(sizes.max(initial=0)),
                AB_bonds=faces, resolved_AB_bonds=resolved_faces, unresolved_AB_bonds=faces-resolved_faces,
                total_area_nm2=faces*face, resolved_area_nm2=resolved_faces*face,
                unresolved_area_nm2=(faces-resolved_faces)*face,
                interfacial_A=int(np.count_nonzero(frame.open_bonds)))


def peak_rss_bytes():
    """OS peak resident working set for the analysis Python process, including imports and I/O."""
    if platform.system() == "Windows":
        import ctypes
        from ctypes import wintypes
        class MemoryCounters(ctypes.Structure):
            _fields_ = [("cb", wintypes.DWORD), ("PageFaultCount", wintypes.DWORD)] + [
                (name, ctypes.c_size_t) for name in
                ("PeakWorkingSetSize","WorkingSetSize","QuotaPeakPagedPoolUsage","QuotaPagedPoolUsage",
                 "QuotaPeakNonPagedPoolUsage","QuotaNonPagedPoolUsage","PagefileUsage","PeakPagefileUsage")]
        counters = MemoryCounters()
        counters.cb = ctypes.sizeof(counters)
        get_handle = ctypes.windll.kernel32.GetCurrentProcess
        get_handle.restype = wintypes.HANDLE
        read_memory = ctypes.windll.psapi.GetProcessMemoryInfo
        read_memory.argtypes = [wintypes.HANDLE, ctypes.POINTER(MemoryCounters), wintypes.DWORD]
        read_memory.restype = wintypes.BOOL
        ok = read_memory(get_handle(),ctypes.byref(counters),counters.cb)
        return int(counters.PeakWorkingSetSize) if ok else None
    import resource
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)*(1 if platform.system()=="Darwin" else 1024)


def csv_writer(stream, fields):
    writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    return writer


def write_rows(path, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        csv_writer(stream, rows[0].keys()).writerows(rows)


def process(runs, out, cutoff, alternatives, a_nm):
    start = time.perf_counter()
    case_dirs = sorted(p.parent for p in Path(runs).glob("*/run.json"))
    require(case_dirs, "Expected case folders containing NanoKMC run.json")
    reports, sensitivity, histogram, geometries = [], [], [], []
    frames, sources = [], {}
    condition_starts = {}
    schedules = []
    cuts = sorted(set([cutoff, *alternatives]))
    site_vol = a_nm**3/4
    face = a_nm**2/(4*math.sqrt(2))
    with (out/"component_measurements.csv.gz").open("xb") as binary:
        with gzip.GzipFile(filename="", fileobj=binary, mode="wb", compresslevel=6, mtime=0) as compressed:
            with io.TextIOWrapper(compressed, encoding="utf-8", newline="") as stream:
                writer = csv.writer(stream, lineterminator="\n")
                writer.writerow(("condition","target_mcs","component_id","min_site_id","size","volume_nm3",
                                 "radius_nm","AB_bonds","area_nm2"))
                for folder in case_dirs:
                    case = folder.name
                    run = json.loads((folder/"run.json").read_text(encoding="utf-8-sig"))
                    require(run["worker"]["sha256"] == run["executable_sha256"] and run["method"] == "newman_barkema"
                            and run["variation"] == "binary_nn" and run["clock"] == "mean_mcs"
                            and run["model"]["law"]["pair_matrix"] == [[-0.5,0],[0,-0.5]],
                            "Analysis requires the accepted E01 BinaryNN model")
                    scalar = observations(folder)
                    targets = [int(row["target_mcs"]) for row in scalar]
                    expected = run["model"]["observe"]["at"]
                    require(targets == expected and targets[0] == 0 and all(b>a for a,b in zip(targets,targets[1:])),
                            "Observation sequence differs from run input")
                    schedules.append(targets)
                    sources[case] = {n:sha(folder/n) for n in ("occupations.u8","observations.csv","run.json","resolved.json")}
                    sources[case]["worker_sha256"] = run["executable_sha256"]
                    for i,t in enumerate(targets):
                        row, dims, codes = load_frame(folder,t)
                        require(int(row["frame_offset_bytes"])==i*len(codes), "Unexpected frame ordering")
                        frame = classify(codes,dims)
                        digest = hashlib.sha256(codes).hexdigest()
                        if i==0:
                            condition_starts[case] = digest
                            geometries.append(dims)
                        fields = dict(condition=case,target_mcs=t,reached_mcs=float(row["actual_mcs"]))
                        faces = int(frame.component_open.sum())
                        require(faces == int(row["unlike_edges"]) == int(row["eligible_edges"]),
                                f"Independent FCC and native cuts differ at {case}/{t}")
                        require(len(frame.a_ids)==run["initial_species_counts"][0], "A population changed")
                        frames.append(dict(**fields,sha256=digest))
                        for c in cuts:
                            values = {**fields, **summarize(frame,len(codes),c,a_nm)}
                            sensitivity.append(values)
                            if c==cutoff:
                                reports.append(values)
                        numbers = np.bincount(frame.sizes)
                        by_size = np.zeros(len(numbers),dtype=np.int64)
                        np.add.at(by_size,frame.sizes,frame.component_open)
                        for s in np.flatnonzero(numbers):
                            histogram.append(dict(condition=case,target_mcs=t,size=int(s),components=int(numbers[s]),
                                A_sites=int(s*numbers[s]),AB_bonds=int(by_size[s])))
                        radii = np.cbrt(3*site_vol*frame.sizes/(4*math.pi))
                        for j,(representative,size,bonds,radius) in enumerate(zip(
                                frame.min_site_ids,frame.sizes,frame.component_open,radii)):
                            writer.writerow((case,t,j,int(representative),int(size),size*site_vol,radius,int(bonds),bonds*face))
    require(len(set(geometries))==1 and len(set(condition_starts.values()))==1
            and all(s==schedules[0] for s in schedules),"Cases must share start, geometry and targets")
    for filename, rows in [("metrics.csv",reports),("sensitivity.csv",sensitivity),("cluster_histogram.csv",histogram)]:
        write_rows(out/filename,rows)
    checksums = {p.name:sha(p) for p in sorted(out.iterdir())}
    provenance = dict(schema=1, python=platform.python_version(), numpy=np.__version__,
                     dimensions_halfgrid=geometries[0], a_nm=a_nm, cutoff=cutoff, sensitivity_cutoffs=cuts,
                     face_area_nm2=face,site_volume_nm3=site_vol, source_hashes=sources, frames=frames,
                     output_hashes=checksums,command_elapsed_seconds=time.perf_counter()-start,
                     peak_analysis_working_set_bytes=peak_rss_bytes())
    (out/"provenance.json").write_text(json.dumps(provenance,indent=2,allow_nan=False)+"\n",encoding="utf-8")
    print(f"{len(frames)} frames, {len(reports)} summary rows; "
          f"{provenance['command_elapsed_seconds']:.2f} s, peak {provenance['peak_analysis_working_set_bytes']} bytes")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",type=Path,required=True,help="Directory containing case folders")
    parser.add_argument("--output",type=Path,required=True,help="New output directory outside the results")
    parser.add_argument("--cutoff",type=int,default=12,help="Minimum A component size, inclusive")
    parser.add_argument("--sensitivity",type=int,nargs="+",default=[6,8,12,24,48])
    parser.add_argument("--a-nm",type=float,default=0.5)
    args = parser.parse_args()
    require(args.cutoff>=1 and min(args.sensitivity)>=1 and math.isfinite(args.a_nm) and args.a_nm>0,
            "Cutoffs and length must be positive")
    dst = args.output.resolve()
    require(not dst.exists() and not dst.is_relative_to(args.runs.resolve()), "Use fresh output outside the raw cases")
    dst.parent.mkdir(parents=True,exist_ok=True)
    with tempfile.TemporaryDirectory(dir=dst.parent,prefix=".measure-") as tmp:
        stage = Path(tmp)/"result"
        stage.mkdir()
        process(args.runs,stage,args.cutoff,args.sensitivity,args.a_nm)
        stage.rename(dst)


if __name__=="__main__":
    main()

