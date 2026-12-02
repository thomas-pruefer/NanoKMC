"""Measure U01 coarsening on saved simple-cubic occupations. Lengths use the SC spacing."""
import argparse
import csv
from functools import lru_cache
import gzip
import json
from pathlib import Path
import re
import numpy as np

BOOTSTRAPS = 1000
BOOTSTRAP_SEED = 2602
FORMS = ("raw", "filtered", "filtered_uncentred")
# Parameters reported for Fig. 11(b), and finite windows selected before the main calculations.
T0, ELL0, ALPHA, X0 = 10., 2.5, .35, 5.
FIT_WINDOWS = ((50, 500), (100, 1000), (300, 3000))


def majoritize(spins):
    """Replace each site by the majority of its old spin and its six periodic neighbours."""
    votes = spins.copy()
    for axis in range(3):
        votes += np.roll(spins, 1, axis) + np.roll(spins, -1, axis)
    return np.sign(votes)


@lru_cache(maxsize=8)
def radial_shells(L, full_box=False):
    coords = np.arange(L)
    coords = np.minimum(coords, L - coords)
    sq = coords**2
    distance2 = sq[:, None, None] + sq[None, :, None] + sq[None, None, :]
    ball = np.ones_like(distance2, dtype=bool) if full_box else distance2 <= (L / 2)**2
    labels = np.floor(np.sqrt(distance2[ball]) + .5).astype(int)
    return ball, labels, np.bincount(labels)


def pair_sums(spins, full_box=False):
    """Integer sums over origins and minimum-image displacements in each radial shell."""
    L = len(spins)
    ball, labels, multiplicities = radial_shells(L, full_box)
    power = np.fft.rfftn(spins)
    pairs = np.fft.irfftn(np.abs(power)**2, s=spins.shape, axes=(0, 1, 2))
    nearest = np.rint(pairs[ball])
    if np.max(np.abs(pairs[ball] - nearest)) > 1e-5:
        raise ArithmeticError("FFT pair sums differ from integers")
    sums = np.bincount(labels, weights=nearest).astype(np.int64)
    return sums, multiplicities * spins.size


def radial_correlation(spins):
    """Connected radial correlation for one spin frame (bin centres 0 to L/2)."""
    sums, pairs = pair_sums(spins)
    return sums / pairs - spins.mean()**2


def first_zeros(curves):
    """Vectorized first downward crossing. A missing crossing stays undefined."""
    left, right = curves[..., :-1], curves[..., 1:]
    crossings = (left > 0) & (right <= 0)
    k = np.argmax(crossings, axis=-1)[..., None]
    a = np.take_along_axis(left, k, axis=-1)[..., 0]
    b = np.take_along_axis(right, k, axis=-1)[..., 0]
    fraction = np.divide(a, a-b, out=np.zeros_like(a, dtype=float), where=a!=b)
    return np.where(crossings.any(axis=-1), k[..., 0] + fraction, np.nan)


def first_zero(curve):
    return float(first_zeros(np.asarray(curve, dtype=float)))


def log_slope(t, lengths):
    """Centred log secant of the two observations on either side of the plotted time."""
    result = np.full_like(lengths, np.nan, dtype=float)
    for k in range(1, len(t)-1):
        times = t[k-1:k+2] - T0
        if times[0] <= 0:
            continue
        window = lengths[..., k-1:k+2]
        valid = np.all(window > 0, axis=-1)
        logs = np.log(np.where(window > 0, window, 1.))
        derivative = (logs[..., 2]-logs[..., 0]) / np.log(times[2]/times[0])
        result[..., k] = np.where(valid, derivative, np.nan)
    return result


def detect_plateau(t, y):
    """Conservative descriptive plateau over a terminal factor-of-three time interval."""
    take = t >= t[-1]/3
    # Include the immediately preceding sample if the boundary falls between observations.
    idx = np.flatnonzero(take)[0]
    if t[idx] > t[-1]/3 and idx > 0:
        take[idx-1] = True
    block = y[take]
    if (t[-1] < 3000 or take.sum() < 3 or not np.isfinite(block).all()
            or np.ptp(block) > .05 * np.mean(block)):
        return None, None
    return float(np.mean(block)), float(t[take][0])


def fields(folder, L, rep, evidence, full_box=False):
    with (folder/"observations.csv").open(newline="", encoding="utf-8-sig") as src:
        rows = list(csv.DictReader(src))
    times = np.array([int(r["target_mcs"]) for r in rows])
    if times[0] != 0 or np.any(np.diff(times) <= 0):
        raise ValueError(f"Unordered observation targets in {folder.name}")
    N = L**3
    frame_file = folder/"occupations.u8"
    if frame_file.stat().st_size != len(rows)*N:
        raise ValueError(f"Occupation length mismatch in {folder.name}")
    frames = np.memmap(frame_file, mode="r", dtype="u1", shape=(len(rows), L, L, L))
    curves = []
    for i, (row, occ) in enumerate(zip(rows, frames)):
        if int(row["frame_offset_bytes"]) != i*N or float(row["actual_mcs"]) != times[i]:
            raise ValueError(f"Frame offset or attempted clock mismatch in {folder.name}")
        if np.count_nonzero(occ==0) != N//2 or np.count_nonzero(occ==1) != N//2:
            raise ValueError(f"Conserved spins mismatch in {folder.name}")
        original = (1-2*occ.astype(np.int8))
        unlike = sum(np.count_nonzero(original != np.roll(original, 1, axis=a)) for a in range(3))
        if unlike != int(row["unlike_edges"]):
            raise ValueError(f"Raw graph mismatch {folder.name}, {times[i]}")
        values = []
        for form, spins in [("raw", original), ("filtered", majoritize(original))]:
            magnetization = float(spins.mean())
            sums, npairs = pair_sums(spins, full_box)
            plain = sums / npairs
            values.append(plain - magnetization**2)
            if form == "filtered":
                values.append(plain)
            if evidence:
                for radius, (total, count) in enumerate(zip(sums, npairs)):
                    evidence.writerow([L, rep, times[i], form, magnetization, unlike, -3+2*unlike/N,
                                       radius, total, count])
        curves.append(values)
    return times, np.array(curves)


def interval(dist, replicas):
    finite = dist[np.isfinite(dist)]
    # Avoid quoting an interval conditional on a large missing fraction.
    if replicas < 2 or finite.size < .95*len(dist):
        return np.nan, np.nan
    return np.quantile(finite, (.025, .975))


def analyze_size(L, history, times, out):
    # replicas x time x form x radial bin. Draw full histories as indivisible blocks.
    count = len(history)
    weights = np.random.default_rng(BOOTSTRAP_SEED+L).multinomial(
        count, np.full(count, 1/count), size=BOOTSTRAPS) / count
    for j, form in enumerate(FORMS):
        cube = history[:, :, j, :]
        mean = cube.mean(axis=0)
        ell = first_zeros(mean)
        boot = first_zeros(np.tensordot(weights, cube, axes=(1, 0)))
        ellmax, start = detect_plateau(times, ell)
        plateau_samples = (boot[:,times >= start].mean(axis=-1)
                           if start is not None else np.full(len(boot),np.nan))
        for k, t in enumerate(times):
            for r, value in enumerate(mean[k]):
                out["correlation"].append(dict(L=L, mcs=t, form=form, radius=r, C=value))
            dt = t-T0
            Y = (ell[k]-ELL0)/dt**ALPHA if dt>0 else np.nan
            x = (ellmax-ELL0)/dt**ALPHA if ellmax is not None and dt>0 and ellmax>ELL0 else np.nan
            lo, hi = interval(boot[:,k], count)
            bands_y = ((np.asarray([lo,hi])-ELL0) / dt**ALPHA if dt>0 else [np.nan,np.nan])
            if dt>0 and start is not None:
                bx = (plateau_samples-ELL0)/dt**ALPHA
                bands_x = interval(np.where(bx>0,bx/(bx+X0),np.nan), count)
            else:
                bands_x = [np.nan,np.nan]
            out["growth"].append(dict(L=L,mcs=t,replicas=count,form=form,length=ell[k],
                ci_low=lo,ci_high=hi,m_over_L=ell[k]/L,ell_max=ellmax,plateau_start_mcs=start,
                Y=Y,X_plot=x/(x+X0),Y_low=bands_y[0],Y_high=bands_y[1],
                X_low=bands_x[0],X_high=bands_x[1],
                bootstrap_crossings=np.isfinite(boot[:,k]).sum()))
        if form == "filtered":
            for shift in (0., 2.5, 5.):
                derivative = log_slope(times, ell-shift)
                sample = log_slope(times, boot-shift)
                for k, value in enumerate(derivative):
                    if np.isfinite(value):
                        lo, hi = interval(sample[:,k], count)
                        out["alpha"].append(dict(L=L,mcs=times[k],replicas=count,ell_s=shift,
                            inverse_shifted_length=1/(ell[k]-shift),alpha_i=value,ci_low=lo,ci_high=hi,
                            window_begin=times[k-1],window_end=times[k+1]))
        for low, high in FIT_WINDOWS:
            valid = (times>=low)&(times<=high)
            values = ell[valid]-ELL0
            if (low not in times or high not in times or valid.sum()<3
                    or not np.all(values>0)):
                continue
            x = np.log(times[valid]-T0)
            x -= x.mean()
            def slopes(delta):
                finite = np.all(delta > 0, axis=-1)
                logvalues = np.log(np.where(delta > 0, delta, 1))
                return np.where(finite, logvalues @ x/(x@x), np.nan)
            estimate = slopes(values)
            lo, hi = interval(slopes(boot[:,valid]-ELL0),count)
            out["fits"].append(dict(L=L,form=form,replicas=count,mcs_min=low,mcs_max=high,
                observations=int(valid.sum()),alpha=estimate,ci_low=lo,ci_high=hi))


def save(path, records, kind):
    fallback = dict(alpha="L mcs replicas ell_s inverse_shifted_length alpha_i ci_low ci_high window_begin window_end",
                    fits="L form replicas mcs_min mcs_max observations alpha ci_low ci_high")
    fields = list(records[0]) if records else fallback[kind].split()
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer=csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for row in records:
            formatted = {}
            for key, value in row.items():
                if isinstance(value, (str, int, np.integer)):
                    formatted[key] = value
                elif value is None or not np.isfinite(value):
                    formatted[key] = ""
                else:
                    formatted[key] = format(float(value), ".12g")
            writer.writerow(formatted)


def analyze(runs, output, evidence_dir=None):
    folders = {}
    for folder in sorted(runs.iterdir()):
        match = re.fullmatch(r"L(\d+)_r(\d+)",folder.name)
        if folder.is_dir() and match:
            L, rep = map(int, match.groups())
            folders.setdefault(L, []).append((rep, folder))
    if not folders:
        raise ValueError("No Lxxx_rxx case directories found")
    output.mkdir(parents=True,exist_ok=False)
    out = {k:[] for k in ["growth","correlation","alpha","fits"]}
    stream = None
    try:
        if evidence_dir:
            evidence_dir.mkdir(parents=True,exist_ok=False)
            stream = gzip.open(evidence_dir/"pair_sums.csv.gz","xt",encoding="utf-8",newline="")
        writer=csv.writer(stream) if stream else None
        if writer:
            writer.writerow("L replica mcs form magnetization raw_unlike_edges raw_H_per_site_J radius spin_product_sum ordered_pairs".split())
        frame_count=0
        for L, entries in sorted(folders.items()):
            histories = []
            for rep, folder in entries:
                t, values=fields(folder,L,rep,writer)
                if histories and not np.array_equal(t,times):
                    raise ValueError(f"L={L} replicas have different observation schedules")
                times=t
                histories.append(values)
                frame_count += len(t)
            analyze_size(L,np.array(histories),times,out)
    finally:
        if stream: stream.close()
    for kind, records in out.items():
        save(output/(kind+".csv"),records,kind)
    summary = dict(frames=frame_count,replicas_by_L={str(L):len(v) for L,v in folders.items()},
        bootstrap_resamples=BOOTSTRAPS, bootstrap_seed_base=BOOTSTRAP_SEED,
        first_zero="positive to nonpositive, linear between integer shell centres",
        plateau_criterion="terminal window spans factor >=3, >=3 observations, final t>=3000, peak-to-peak <=5% of mean",
        fit_windows=FIT_WINDOWS,fit_ell0=ELL0,fit_t0=T0)
    (output/"summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    print(f"Measured {frame_count} frames over {sum(map(len,folders.values()))} replicas.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--runs",type=Path,required=True)
    p.add_argument("--output",type=Path,required=True)
    p.add_argument("--evidence",type=Path,help="Fresh optional directory for the complete per-replica pair sums")
    a=p.parse_args()
    analyze(a.runs,a.output,a.evidence)
