"""2.4 GHz ISM-band metrics and a batch runner for exploration.

ISM band (Wi-Fi 802.11b/g/n, Bluetooth/BLE, Zigbee): 2.400-2.4835 GHz.
  python ism.py <outdir> <tag> stage res k=v k=v ...   -> runs simulate.py and prints the ISM summary
  python ism.py summary <csv> [...]                    -> ISM summary of existing results
"""
import subprocess
import sys
from pathlib import Path

import numpy as np

F_LO, F_HI = 2.400, 2.4835
F0 = (F_LO + F_HI) / 2


def ism_metrics(f, s):
    f, s = np.asarray(f), np.asarray(s)
    inb = (f >= F_LO) & (f <= F_HI)
    worst = float(s[inb].max())
    # the -10 dB band that contains (or is closest to) the ISM centre
    m = s < -10
    k = int(np.argmin(np.abs(f - F0)))
    if m[k]:
        i = j = k
        while i > 0 and m[i - 1]:
            i -= 1
        while j < len(m) - 1 and m[j + 1]:
            j += 1
        fl, fh = float(f[i]), float(f[j])
    else:
        fl = fh = None
    near = (f > 1.9) & (f < 3.0)
    kk = np.where(near)[0][np.argmin(s[near])]
    return {"worst_ism_dB": round(worst, 2), "fL": fl, "fH": fh,
            "bw_MHz": round((fh - fl) * 1000, 1) if fl else 0.0,
            "fbw_%": round(200 * (fh - fl) / (fh + fl), 2) if fl else 0.0,
            "covers": bool(worst < -10), "f_dip": round(float(f[kk]), 4), "dip_dB": round(float(s[kk]), 2)}


def load(path):
    a = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    return a[:, 0], a[:, 1]


def run(out, tag, stage, res, sets, fmin=1.5, fmax=3.5, extra=()):
    here = Path(__file__).parent
    cmd = [sys.executable, str(here / "simulate.py"), str(stage), "--res", str(res), "--fmin", str(fmin), "--fmax",
           str(fmax), "--out", out, "--tag", tag, "--set", *sets, *extra]
    log = Path(out) / f"{tag}.log"
    Path(out).mkdir(exist_ok=True)
    with open(log, "w") as fh:
        r = subprocess.run(cmd, stdout=fh, stderr=subprocess.STDOUT, cwd=here)
    f, s = load(Path(out) / f"{tag}_s11.csv")
    return ism_metrics(f, s)


if __name__ == "__main__":
    if sys.argv[1] == "summary":
        for p in sys.argv[2:]:
            print(Path(p).stem, ism_metrics(*load(p)))
    else:
        out, tag, stage, res = sys.argv[1:5]
        print(tag, run(out, tag, int(stage), float(res), sys.argv[5:]), flush=True)
