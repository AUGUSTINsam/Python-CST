"""Tuning of the guide-layout V2 antenna (kolam_v2.py) to the 2.4 GHz ISM band with openEMS.

Objective: the whole ISM band 2.400-2.4835 GHz below -10 dB, i.e. minimise the worst-case |S11| in the band
(`worst_dB`); secondary, the width of the contiguous -10 dB band around the centre.

Usage (openEMS venv):
  python opt_v2guide.py sweep            one-at-a-time sensitivity sweep around the current best
  python opt_v2guide.py search N         N rounds of pattern search (coordinate moves, step halving)
  python opt_v2guide.py run k=v ...      a single run with overrides
Results: opt_v2guide/tuning.jsonl (one JSON line per run) and the S11 CSV/PNG of each run.
"""
import json
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / "opt_v2guide"
PY = "/opt/openEMS/venv/bin/python"
ISM = (2.400, 2.4835)
WORKERS = 2

sys.path.insert(0, str(HERE))
import kolam_v2 as kv  # noqa: E402

# variables, bounds (mm) and initial step
VARS = {
    "W_f": (1.5, 5.0, 0.8),
    "W_trace": (0.8, 3.0, 0.4),
    "R_curve": (6.0, 10.0, 0.5),
    "L_center": (8.0, 20.0, 2.0),
    "s_band": (2.2, 5.0, 0.6),
    "g_couple": (0.25, 1.5, 0.3),
    "W_slot": (1.5, 7.0, 1.0),
    "R_dgs": (6.0, 16.0, 2.0),
    "L_dgs": (4.0, 24.0, 3.0),
    "dgs_offset": (-6.0, 6.0, 2.0),
    "L_gnd": (6.0, 30.0, 3.0),
}
# variables moved by the pattern search (the full VARS set is used by the sweep)
SEARCH = ["W_f", "L_gnd", "W_trace", "R_curve", "L_center", "g_couple", "s_band"]


def metrics(csv):
    d = np.loadtxt(csv, delimiter=",", skiprows=1)
    f, s = d[:, 0], d[:, 1]
    band = (f >= ISM[0]) & (f <= ISM[1])
    worst = float(s[band].max())
    i0 = int(np.argmin(abs(f - sum(ISM) / 2)))
    lo = hi = i0
    if s[i0] < -10:
        while lo > 0 and s[lo - 1] < -10:
            lo -= 1
        while hi < len(f) - 1 and s[hi + 1] < -10:
            hi += 1
        bw = (f[hi] - f[lo]) * 1000
        edges = (round(float(f[lo]), 4), round(float(f[hi]), 4))
    else:
        bw, edges = 0.0, None
    i = int(np.argmin(s))
    return {"worst_dB": round(worst, 2), "bw_MHz": round(float(bw), 1), "band_GHz": edges,
            "f_min_GHz": round(float(f[i]), 4), "S11_min_dB": round(float(s[i]), 2)}


def score(m):
    """Lower is better: worst in-band S11, with a bonus for extra bandwidth once the band is covered."""
    return m["worst_dB"] - (0.02 * max(0.0, m["bw_MHz"] - 83.5) if m["worst_dB"] < -10 else 0.0)


def run(params, tag, res=0.5):
    OUT.mkdir(exist_ok=True)
    p = kv.V2Params(**params)
    chk = kv.check(p)
    if [c for c in chk if c.startswith("FAIL")]:
        rec = {"tag": tag, "params": params, "invalid": chk}
    else:
        cmd = [PY, str(HERE / "simulate.py"), "5", "--res", str(res), "--fmin", "1.5", "--fmax", "3.5",
               "--out", str(OUT), "--tag", tag, "--set"] + [f"{k}={v}" for k, v in params.items()]
        with open(OUT / f"{tag}.log", "w") as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, cwd=OUT)
        csv = OUT / f"{tag}_s11.csv"
        if not csv.exists():
            rec = {"tag": tag, "params": params, "failed": True}
        else:
            m = metrics(csv)
            rec = {"tag": tag, "params": params, **m, "score": round(score(m), 3)}
    with open(OUT / "tuning.jsonl", "a") as fh:
        fh.write(json.dumps(rec) + "\n")
    print(json.dumps(rec), flush=True)
    return rec


def results():
    f = OUT / "tuning.jsonl"
    return [json.loads(x) for x in f.read_text().splitlines()] if f.exists() else []


def best():
    ok = [r for r in results() if "score" in r]
    return min(ok, key=lambda r: r["score"]) if ok else None


def base_params():
    b = best()
    if b:
        return dict(b["params"])
    p = kv.V2Params()
    return {k: getattr(p, k) for k in VARS}  # note: L_gnd 0 = full ground


def batch(jobs):
    with ThreadPoolExecutor(WORKERS) as ex:
        return list(ex.map(lambda j: run(*j), jobs))


def sweep():
    b = base_params()
    jobs, n = [], len(results())
    for k, (lo, hi, st) in VARS.items():
        for sgn in (-1, 1):
            v = round(min(hi, max(lo, b[k] + sgn * st)), 4)
            if v != b[k]:
                jobs.append(({**b, k: v}, f"s{n + len(jobs):03d}_{k}{'+' if sgn > 0 else '-'}"))
    batch(jobs)


def search(rounds):
    steps = {k: v[2] for k, v in VARS.items()}
    for r in range(rounds):
        b = best()
        bp, bs = dict(b["params"]), b["score"]
        improved = False
        for k in SEARCH:
            lo, hi, _ = VARS[k]
            n = len(results())
            cands = []
            for sgn in (-1, 1):
                v = round(min(hi, max(lo, bp[k] + sgn * steps[k])), 4)
                if v != bp[k]:
                    cands.append(({**bp, k: v}, f"p{n + len(cands):03d}_{k}"))
            recs = [x for x in batch(cands) if "score" in x]
            if recs:
                top = min(recs, key=lambda x: x["score"])
                if top["score"] < bs - 0.05:
                    bp, bs, improved = dict(top["params"]), top["score"], True
                    continue
            steps[k] /= 2
        print(f"round {r}: best score {bs:.2f}", flush=True)
        if not improved and max(steps[k] / VARS[k][2] for k in SEARCH) < 0.13:
            break


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "sweep"
    if cmd == "sweep":
        if not results():
            run(base_params(), "s000_base")
        sweep()
    elif cmd == "search":
        search(int(sys.argv[2]) if len(sys.argv) > 2 else 3)
    elif cmd == "run":
        ov = dict(a.split("=") for a in sys.argv[2:])
        run({**base_params(), **{k: float(v) for k, v in ov.items()}}, f"r{len(results()):03d}")
