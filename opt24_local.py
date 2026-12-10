"""Trust-region stage of the 2.4 GHz optimization.

The global DOE showed several resonance families; the one that covers the ISM band is the large-loop mode of
d25 (band 2.27-2.49 GHz) and r1_0 (main dip 2.48 GHz). This stage restricts the search to the region around
them, adds a local Latin hypercube, and runs surrogate (PCA + GP on S11 curves) + NSGA-II rounds trained only on
designs inside the region, where S11 varies smoothly with the dimensions.

  python opt24_local.py make [n]        local LHS designs (ids t00..), appended to opt24/doe.csv
  python opt24_local.py infill r [n]    local surrogate + NSGA-II round r (ids L<r>_<j>)
  python opt24_local.py loo             leave-one-out accuracy of the local surrogate on the ISM objective
"""
import sys

import numpy as np

import opt24 as O

LOCAL = {"L_center": (12.0, 20.0), "R_curve": (7.4, 8.5), "W_trace": (1.2, 2.4), "W_f": (2.0, 3.2),
         "g_couple": (0.6, 1.2), "margin": (5.5, 8.5), "gap_gnd": (-0.5, 1.5)}
LLO = np.array([LOCAL[k][0] for k in O.NAMES])
LHI = np.array([LOCAL[k][1] for k in O.NAMES])


def in_region(x, pad=0.05):
    w = LHI - LLO
    return np.all(x >= LLO - pad * w) and np.all(x <= LHI + pad * w)


def local_set():
    X, Y, ids = O.dataset()
    m = np.array([in_region(x) for x in X])
    return X[m], Y[m], [i for i, k in zip(ids, m) if k]


def use_local_bounds():
    O.LO, O.HI = LLO, LHI


def make(n=10, seed=11):
    from scipy.stats import qmc
    pts = qmc.scale(qmc.LatinHypercube(d=len(O.NAMES), seed=seed).random(n * 4), LLO, LHI)
    rs = O.rows()
    k = 0
    for x in pts:
        if O.valid(x) and O.slot_clearance(x) > -0.5:
            rs.append(O.row_of(f"t{k:02d}", x, 10))
            k += 1
        if k == n:
            break
    O.write_rows(rs)
    print(k, "local designs added")


def infill(rnd, n=4):
    use_local_bounds()
    X, Y, ids = local_set()
    model = O.Surrogate().fit(X, Y)
    PX, PF = O.pareto(model, seed=100 + rnd)
    new = O.pick(PX, PF, X, n)
    rs = O.rows()
    for j, x in enumerate(new):
        rs.append(O.row_of(f"L{rnd}_{j}", x, 10 + rnd))
        w, s = O.objectives(model, np.atleast_2d(x))
        print(f"L{rnd}_{j}: predicted worst S11 (2.38-2.505) {w[0]:.1f} dB, board {s[0]:.1f} mm")
    O.write_rows(rs)


def loo():
    use_local_bounds()
    X, Y, ids = local_set()
    errs = []
    for k in range(len(X)):
        m = np.ones(len(X), bool)
        m[k] = False
        mod = O.Surrogate().fit(X[m], Y[m])
        yp = mod.predict(X[k])[0]
        t = np.clip(Y[k], O.CLIP, 0)[O.SEL].max()
        errs.append((ids[k], round(float(t), 2), round(float(yp[O.SEL].max()), 2)))
    e = np.array([abs(a[1] - a[2]) for a in errs])
    print(f"local LOO on {len(X)} designs: worst-in-band S11 error median {np.median(e):.2f} dB, max {e.max():.2f} dB")
    for a in errs:
        print(a)
    return errs


if __name__ == "__main__":
    c = sys.argv[1]
    if c == "make":
        make(int(sys.argv[2]) if len(sys.argv) > 2 else 10)
    elif c == "infill":
        infill(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 4)
    elif c == "loo":
        loo()
