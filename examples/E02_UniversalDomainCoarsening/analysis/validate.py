"""Independent small-crystal controls for E02 correlation and growth measurements."""
import itertools
from pathlib import Path
import numpy as np
from analyze import first_zero, first_zeros, majoritize, radial_correlation, pair_sums, log_slope


def check(ok, label):
    if not ok: raise ValueError(label)


def direct(spins, full_box=False):
    """Enumerate all ordered pairs, including each origin, on a small periodic cube."""
    L = len(spins)
    xyz = np.array(list(itertools.product(range(L), repeat=3)))
    distance = np.abs(xyz[:, None, :] - xyz[None, :, :])
    distance = np.minimum(distance, L-distance)
    square = (distance**2).sum(axis=2)
    product = spins.ravel()[:,None] * spins.ravel()[None,:]
    radii = np.sqrt(square)
    sums, counts = [], []
    last_radius = int(np.floor(radii.max()+.5)) if full_box else L//2
    for r in range(last_radius+1):
        keep = (radii>=r-.5) & (radii<r+.5)
        if not full_box:
            keep &= radii<=L/2
        sums.append(int(product[keep].sum()))
        counts.append(int(keep.sum()))
    # Build neighbour graph by direct distance, then reconstruct the simultaneous vote.
    neighbours = (square==1)
    votes = spins.ravel() + neighbours.astype(int) @ spins.ravel()
    return np.array(sums), np.array(counts), np.sign(votes).reshape(spins.shape)


def run():
    rng = np.random.default_rng(42)
    for L in (4,6,8):
        for i in range(3):
            s = rng.choice([-1,1],(L,L,L)).astype(np.int8)
            sums, counts, filtered = direct(s)
            for original, test in ((s, False),(filtered, True)):
                if test: sums, counts, _ = direct(filtered)
                a, b = pair_sums(original)
                check(np.array_equal(a,sums) and np.array_equal(b,counts), "Origin/pair sum")
                check(np.allclose(radial_correlation(original),sums/counts-original.mean()**2), "Covariance")
                check(np.allclose(radial_correlation(np.roll(original,2,axis=1)),radial_correlation(original)), "Periodicity")
            check(np.array_equal(majoritize(s),filtered),"Majority vote")
            extended_sums, extended_counts, _ = direct(s, full_box=True)
            a,b = pair_sums(s, full_box=True)
            check(np.array_equal(a,extended_sums) and np.array_equal(b,extended_counts)
                  and b.sum()==s.size**2, "All minimum-image displacement vectors")
    s = np.ones((8,8,8), dtype=np.int8); s[0,0,0] = -1
    check((majoritize(s)==1).all() and s[0,0,0]==-1, "Thermal island or input mutation")
    slab = np.ones((8,8,8), dtype=np.int8); slab[:4] = -1
    check(np.array_equal(majoritize(slab),slab), "Flat interface")
    check(abs(first_zero([1,.25,-.75,-.3])-1.25)<1e-14, "Interpolated first zero")
    check(first_zero([1,.5,0,-1])==2 and np.isnan(first_zero([1,.5,.1])), "Exact/missing zero")
    # Averaging the functions first gives a different answer from averaging the two crossings.
    c = np.array([[1,.5,-.5],[1,-.5,-1.]])
    check(first_zero(c.mean(axis=0))==1 and not np.isclose(first_zeros(c).mean(),1), "Ensemble order")
    t = np.array([11.,30,100,300,600,1000])
    ell = 2.5+.24*(t-10)**.35
    check(np.allclose(log_slope(t,ell-2.5)[1:-1],.35), "Nonuniform shifted derivative")
    print("Validated ordered-pair and majority oracles on 9 fields, exact/missing zeros, estimator order, and analytic logarithmic slope.")

if __name__=="__main__":
    run()
