"""AI-assisted optimization of the Kolam-Knot + complementary DGS antenna for the 2.4 GHz ISM band (IoT).

Target: S11 <= -10 dB over 2.400-2.4835 GHz (Wi-Fi / Bluetooth LE / Zigbee), with a 20 MHz margin on both sides,
on FR-4 (er 4.4, tand 0.02, h 1.6 mm), on the smallest board.

Design vector (7 variables, mm):
  L_center, R_curve, W_trace, W_f, g_couple  -- kolam-knot radiator and feed
  margin  -- clearance from the radiator to the board edge (sets the board size)
  gap_gnd -- distance from the top of the partial ground to the bottom loop (sets L_gnd)
Derived: board W_sub = L_sub = 2*(D + R_curve + W_trace/2 + margin), with D = L_center/2 + sqrt(2)*R_curve;
L_gnd = W_sub/2 - (D + R_curve) - gap_gnd; DGS crescent scales with the loops (R_dgs = 1.4 R_curve,
W_slot = dgs_offset = 0.47 R_curve).

Pipeline (same method as before, new target):
  python opt24.py make [n]         Latin-hypercube DOE -> opt24/doe.csv
  python opt24.py run [jobs]       simulate every design not yet done (parallel jobs)
  python opt24.py infill r [n]     fit surrogate (PCA + GP) -> NSGA-II -> append n new designs as round r
  python opt24.py status           table of simulated designs with ISM metrics
"""
import csv
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import kolam_geometry as kg  # noqa: E402
from ism import ism_metrics, load  # noqa: E402

D = HERE / "opt24"
NAMES = ["L_center", "R_curve", "W_trace", "W_f", "g_couple", "margin", "gap_gnd"]
BOUNDS = {"L_center": (8.0, 20.0), "R_curve": (4.5, 8.5), "W_trace": (1.0, 2.5), "W_f": (2.0, 4.0),
          "g_couple": (0.4, 1.2), "margin": (1.5, 10.0), "gap_gnd": (-1.0, 4.0)}
LO = np.array([BOUNDS[k][0] for k in NAMES])
HI = np.array([BOUNDS[k][1] for k in NAMES])
SIM = dict(res=0.5, fmin=1.5, fmax=3.5)
FG = np.linspace(1.8, 3.2, 141)       # surrogate frequency grid (10 MHz)
CLIP = -20.0
T_LO, T_HI = 2.38, 2.505               # ISM band + 20 MHz margin each side
NCOMP = 6


def derive(x):
    v = dict(zip(NAMES, [float(t) for t in x]))
    R, Lc, Wt = v["R_curve"], v["L_center"], v["W_trace"]
    Dd = Lc / 2 + math.sqrt(2) * R
    half = Dd + R + Wt / 2 + v["margin"]
    p = {"L_center": Lc, "R_curve": R, "W_trace": Wt, "W_f": v["W_f"], "g_couple": v["g_couple"],
         "W_sub": round(2 * half, 3), "L_sub": round(2 * half, 3),
         "L_gnd": round(half - (Dd + R) - v["gap_gnd"], 3),
         "R_dgs": round(1.4 * R, 3), "W_slot": round(0.47 * R, 3), "dgs_offset": round(0.47 * R, 3),
         "L_dgs": round(1.86 * R, 3)}
    return {k: round(val, 4) for k, val in p.items()}


def slot_clearance(x):
    """distance (mm) from the bottom of the DGS crescent to the board's bottom edge, minus 1 mm"""
    v = dict(zip(NAMES, x))
    R = v["R_curve"]
    return v["margin"] + v["W_trace"] / 2 - 0.87 * R - 1.0


def board(x):
    return derive(x)["W_sub"]


def sets(x):
    return [f"{k}={v}" for k, v in derive(x).items()]


def rows():
    f = D / "doe.csv"
    if not f.exists():
        return []
    with open(f) as fh:
        return list(csv.DictReader(fh))


def write_rows(rs):
    D.mkdir(exist_ok=True)
    with open(D / "doe.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["id", "round", *NAMES, "board_mm", "L_gnd"])
        w.writeheader()
        w.writerows(rs)


def row_of(i, x, rnd):
    d = derive(x)
    return {"id": i, "round": rnd, **{k: round(float(v), 4) for k, v in zip(NAMES, x)},
            "board_mm": d["W_sub"], "L_gnd": d["L_gnd"]}


def valid(x):
    d = derive(x)
    p = kg.KolamParams(**d)
    top, _ = kg.stage3_knot(p)
    bad = [m for m in kg.check(p, top) if m.startswith("FAIL") and "DGS" not in m]
    # with a partial ground only the crescent that cuts the ground matters: it must stay inside the board
    from shapely.geometry import box
    slot = kg.dgs_slots(p).intersection(kg.ground_outline(p))
    inside = slot.is_empty or (slot.bounds[1] > -p.L_sub / 2 + 0.5 and abs(slot.bounds[0]) < p.W_sub / 2 - 0.5)
    return d["L_gnd"] > 1.0 and not bad and inside


def make(n=28, seed=24):
    from scipy.stats import qmc
    pts = qmc.scale(qmc.LatinHypercube(d=len(NAMES), seed=seed).random(n * 3), LO, HI)
    rs = []
    for x in pts:
        if valid(x):
            rs.append(row_of(f"d{len(rs):02d}", x, 0))
        if len(rs) == n:
            break
    write_rows(rs)
    print(f"{len(rs)} designs; boards {min(r['board_mm'] for r in rs):.1f}-{max(r['board_mm'] for r in rs):.1f} mm")


def done_ids():
    return {p.stem.replace("_s11", "") for p in D.glob("*_s11.csv")}


def run(jobs=2):
    todo = [r for r in rows() if r["id"] not in done_ids()]
    running = []
    t0 = time.time()
    while todo or running:
        while todo and len(running) < jobs:
            r = todo.pop(0)
            x = [float(r[k]) for k in NAMES]
            cmd = [sys.executable, str(HERE / "simulate.py"), "4", "--res", str(SIM["res"]), "--fmin",
                   str(SIM["fmin"]), "--fmax", str(SIM["fmax"]), "--out", str(D), "--tag", r["id"], "--set", *sets(x)]
            lf = open(D / f"{r['id']}.log", "w")
            running.append((r["id"], subprocess.Popen(cmd, stdout=lf, stderr=subprocess.STDOUT, cwd=HERE), lf))
        time.sleep(3)
        for item in running[:]:
            if item[1].poll() is not None:
                item[2].close()
                running.remove(item)
                m = metrics(item[0])
                print(f"[{time.time() - t0:6.0f}s] {item[0]}: {m}", flush=True)


def metrics(i):
    try:
        f, s = load(D / f"{i}_s11.csv")
    except Exception:  # noqa: BLE001
        return None
    m = ism_metrics(f, s)
    sel = (f >= T_LO) & (f <= T_HI)
    m["worst_margin_dB"] = round(float(s[sel].max()), 2)
    return m


def dataset():
    X, Y, ids = [], [], []
    for r in rows():
        p = D / f"{r['id']}_s11.csv"
        if p.exists():
            f, s = load(p)
            X.append([float(r[k]) for k in NAMES])
            Y.append(np.interp(FG, f, s))
            ids.append(r["id"])
    return np.array(X), np.array(Y), ids


class Surrogate:
    def __init__(self, n_comp=NCOMP):
        self.n_comp = n_comp

    def fit(self, X, Y):
        from sklearn.decomposition import PCA
        from sklearn.gaussian_process import GaussianProcessRegressor
        from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
        Yc = np.clip(Y, CLIP, 0)
        self.pca = PCA(n_components=min(self.n_comp, len(X) - 1)).fit(Yc)
        Z = self.pca.transform(Yc)
        self.gps = []
        for k in range(Z.shape[1]):
            kern = ConstantKernel(1.0, (1e-3, 1e4)) * Matern(np.ones(len(NAMES)) * 0.5, (0.05, 20), nu=2.5) \
                + WhiteKernel(1e-3, (1e-6, 1e1))
            gp = GaussianProcessRegressor(kern, normalize_y=True, n_restarts_optimizer=3, random_state=k)
            self.gps.append(gp.fit((X - LO) / (HI - LO), Z[:, k]))
        return self

    def predict(self, x):
        Xs = (np.atleast_2d(x) - LO) / (HI - LO)
        Z = np.column_stack([gp.predict(Xs) for gp in self.gps])
        return self.pca.inverse_transform(Z)


SEL = (FG >= T_LO) & (FG <= T_HI)


def objectives(model, X):
    Yp = model.predict(X)
    worst = Yp[:, SEL].max(axis=1)
    size = np.array([board(x) for x in X])
    return worst, size


def pareto(model, seed=None):
    from pymoo.algorithms.moo.nsga2 import NSGA2
    from pymoo.core.problem import Problem
    from pymoo.optimize import minimize

    class P(Problem):
        def __init__(self):
            super().__init__(n_var=len(NAMES), n_obj=2, n_ieq_constr=2, xl=LO, xu=HI)

        def _evaluate(self, x, out, *a, **k):
            w, s = objectives(model, x)
            out["F"] = np.column_stack([w, s])
            out["G"] = np.column_stack([[-(derive(xx)["L_gnd"] - 1.5) for xx in x],
                                        [-slot_clearance(xx) for xx in x]])

    res = minimize(P(), NSGA2(pop_size=80), ("n_gen", 100),
                   seed=int(seed if seed is not None else np.random.randint(1e6)), verbose=False)
    return res.X, res.F


def pick(PX, PF, Xknown, n):
    """n diverse designs from the predicted front that meet the target with margin, spread over board size."""
    ok = PF[:, 0] < -11.0
    if ok.sum() < n:
        ok = np.zeros(len(PF), bool)
        ok[np.argsort(PF[:, 0])[: max(n * 2, 8)]] = True
    cand, cf = PX[ok], PF[ok]
    order = list(np.argsort(cf[:, 1]))  # smallest board first
    chosen = []
    for thr in (0.08, 0.04, 0.02, 0.0):
        for q in order:
            x = cand[q]
            if any(np.allclose(x, c) for c in chosen):
                continue
            dist = np.min(np.linalg.norm((np.vstack([Xknown] + chosen) - x) / (HI - LO), axis=1))
            if dist > thr and valid(x):
                chosen.append(x)
            if len(chosen) == n:
                return chosen
    return chosen


def infill(rnd, n=4):
    X, Y, ids = dataset()
    model = Surrogate().fit(X, Y)
    PX, PF = pareto(model, seed=rnd)
    new = pick(PX, PF, X, n)
    rs = rows()
    for j, x in enumerate(new):
        rs.append(row_of(f"r{rnd}_{j}", x, rnd))
        w, s = objectives(model, np.atleast_2d(x))
        print(f"r{rnd}_{j}: predicted worst S11 {w[0]:.1f} dB on {s[0]:.1f} mm board")
    write_rows(rs)
    log = D / "infill_log.json"
    L = json.loads(log.read_text()) if log.exists() else []
    L.append({"round": rnd, "n_train": len(X), "front": PF.tolist(),
              "picked": [x.tolist() for x in new]})
    log.write_text(json.dumps(L))


def loo(model_n=NCOMP):
    """Leave-one-out check of the surrogate on the ISM objective."""
    X, Y, ids = dataset()
    out = []
    for k in range(len(X)):
        m = np.ones(len(X), bool)
        m[k] = False
        mod = Surrogate(model_n).fit(X[m], Y[m])
        yp = mod.predict(X[k])[0]
        out.append((ids[k], float(np.clip(Y[k], CLIP, 0)[SEL].max()), float(yp[SEL].max()),
                    float(np.sqrt(np.mean((np.clip(Y[k], CLIP, 0) - yp) ** 2)))))
    return out


def status():
    for r in rows():
        m = metrics(r["id"])
        if m:
            print(f"{r['id']:6s} board {float(r['board_mm']):5.1f}  worst(2.38-2.505) {m['worst_margin_dB']:6.1f}  "
                  f"worst ISM {m['worst_ism_dB']:6.1f}  band {m['fL']}-{m['fH']}  dip {m['f_dip']} {m['dip_dB']}")


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "make":
        make(int(sys.argv[2]) if len(sys.argv) > 2 else 28)
    elif cmd == "run":
        run(int(sys.argv[2]) if len(sys.argv) > 2 else 2)
    elif cmd == "infill":
        infill(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 4)
    elif cmd == "status":
        status()


# ------------------------------------------------------------------ feature surrogate (main resonance)
def main_mode(f, s, thr=-10.0):
    """Deepest resonance in 1.9-3.3 GHz and its -10 dB edges (None if it does not reach -10 dB)."""
    sel = (f > 1.9) & (f < 3.3)
    k = np.where(sel)[0][np.argmin(s[sel])]
    if s[k] >= thr:
        return float(f[k]), float(s[k]), None, None
    i = j = k
    while i > 0 and s[i - 1] < thr:
        i -= 1
    while j < len(s) - 1 and s[j + 1] < thr:
        j += 1
    return float(f[k]), float(s[k]), float(f[i]), float(f[j])


def features():
    X, F, ids = [], [], []
    for r in rows():
        p = D / f"{r['id']}_s11.csv"
        if p.exists():
            f, s = load(p)
            X.append([float(r[k]) for k in NAMES])
            F.append(main_mode(f, s))
            ids.append(r["id"])
    return np.array(X), F, ids


class FeatureModel:
    """GPs on the lower / upper -10 dB edge of the main resonance (designs whose main mode reaches -10 dB)."""

    def fit(self, X, F):
        from sklearn.gaussian_process import GaussianProcessRegressor
        from sklearn.gaussian_process.kernels import ConstantKernel, Matern, WhiteKernel
        ok = np.array([x[2] is not None for x in F])
        self.Xs = (X[ok] - LO) / (HI - LO)
        self.gps = []
        for col in (2, 3):
            y = np.array([F[i][col] for i in np.where(ok)[0]])
            kern = ConstantKernel(1.0, (1e-3, 1e3)) * Matern(np.ones(len(NAMES)), (0.05, 50), nu=2.5) \
                + WhiteKernel(1e-4, (1e-7, 1e-1))
            self.gps.append(GaussianProcessRegressor(kern, normalize_y=True, n_restarts_optimizer=5,
                                                     random_state=col).fit(self.Xs, y))
        self.n = int(ok.sum())
        return self

    def predict(self, x, std=False):
        Xs = (np.atleast_2d(x) - LO) / (HI - LO)
        out = [gp.predict(Xs, return_std=True) for gp in self.gps]
        if std:
            return out[0][0], out[1][0], out[0][1], out[1][1]
        return out[0][0], out[1][0]


def margin_obj(model, X, kappa=1.0):
    fl, fh, sl, sh = model.predict(X, std=True)
    # MHz margin below 2.400 and above 2.4835, pessimistic by kappa standard deviations
    return np.minimum((F_LO_T - (fl + kappa * sl)), ((fh - kappa * sh) - F_HI_T)) * 1000


F_LO_T, F_HI_T = 2.400, 2.4835


def pareto_feat(model, seed=0, kappa=1.0):
    from pymoo.algorithms.moo.nsga2 import NSGA2
    from pymoo.core.problem import Problem
    from pymoo.optimize import minimize

    class P(Problem):
        def __init__(self):
            super().__init__(n_var=len(NAMES), n_obj=2, n_ieq_constr=2, xl=LO, xu=HI)

        def _evaluate(self, x, out, *a, **k):
            out["F"] = np.column_stack([-margin_obj(model, x, kappa), [board(xx) for xx in x]])
            out["G"] = np.column_stack([[-(derive(xx)["L_gnd"] - 1.5) for xx in x],
                                        [-slot_clearance(xx) for xx in x]])

    res = minimize(P(), NSGA2(pop_size=100), ("n_gen", 150), seed=seed, verbose=False)
    return res.X, res.F


def infill_feat(rnd, n=4, kappa=1.0):
    X, F, ids = features()
    model = FeatureModel().fit(X, F)
    PX, PF = pareto_feat(model, seed=rnd, kappa=kappa)
    # want a real margin (>= 15 MHz each side predicted), then spread over board size
    good = -PF[:, 0] >= 15
    if good.sum() < n:
        good = np.argsort(PF[:, 0])[: n * 3]
        cand, cf = PX[good], PF[good]
    else:
        cand, cf = PX[good], PF[good]
    order = np.argsort(cf[:, 1])
    chosen = []
    for thr in (0.06, 0.03, 0.0):
        for q in order:
            x = cand[q]
            if any(np.allclose(x, c) for c in chosen) or not valid(x):
                continue
            dist = np.min(np.linalg.norm((np.vstack([X] + chosen) - x) / (HI - LO), axis=1))
            if dist > thr:
                chosen.append(x)
            if len(chosen) == n:
                break
        if len(chosen) == n:
            break
    rs = rows()
    for j, x in enumerate(chosen):
        rs.append(row_of(f"r{rnd}_{j}", x, rnd))
        fl, fh = model.predict(x)
        print(f"r{rnd}_{j}: predicted band {fl[0]:.3f}-{fh[0]:.3f} GHz, board {board(x):.1f} mm")
    write_rows(rs)
    log = D / "infill_log.json"
    L = json.loads(log.read_text()) if log.exists() else []
    L.append({"round": rnd, "model": "feature-GP", "n_train": model.n, "front": PF.tolist(),
              "picked": [x.tolist() for x in chosen]})
    log.write_text(json.dumps(L))


def loo_feat():
    X, F, ids = features()
    ok = [i for i in range(len(F)) if F[i][2] is not None]
    err = []
    for k in ok:
        m = np.ones(len(X), bool)
        m[k] = False
        mod = FeatureModel().fit(X[m], [F[i] for i in range(len(F)) if m[i]])
        fl, fh = mod.predict(X[k])
        err.append((ids[k], F[k][2], float(fl[0]), F[k][3], float(fh[0])))
    return err


if __name__ == "__main__" and sys.argv[1] in ("infill2", "loo2"):
    if sys.argv[1] == "infill2":
        infill_feat(int(sys.argv[2]), int(sys.argv[3]) if len(sys.argv) > 3 else 4)
    else:
        e = loo_feat()
        dl = np.array([abs(a[1] - a[2]) for a in e]) * 1000
        dh = np.array([abs(a[3] - a[4]) for a in e]) * 1000
        print(f"LOO on {len(e)} designs: |error| f_L median {np.median(dl):.0f} MHz, f_H median {np.median(dh):.0f} MHz")
        for a in e:
            print(a)
