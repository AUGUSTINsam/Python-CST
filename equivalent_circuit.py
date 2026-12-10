"""Equivalent circuit of the optimized Kolam-Knot V2 (r2_1), fitted to the full-wave input impedance.

Topology (series chain, all elements positive):
    Zin = R0 + j*w*L0 + 1/(j*w*C0) + sum_k  Z_tank,k
    Z_tank,k = R_k / (1 + j*Q_k*(f/f_k - f_k/f))      (parallel R_k L_k C_k, one per resonance)
with L_k = R_k / (2*pi*f_k*Q_k),  C_k = Q_k / (2*pi*f_k*R_k).
Each tank stands for one resonant mode of the kolam sections; L0/C0 model the feed line and the
capacitive coupling to the partial ground. Fitted by least squares on complex Zin, 1-13 GHz.

Usage: python equivalent_circuit.py final/r2_1_verify_s11.csv mech
"""
import json
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402

src, out = Path(sys.argv[1]), Path(sys.argv[2])
# optional: fit range, error band and design name, e.g. ... 1.5 3.5 2.2 2.7 K24
FMIN, FMAX, BLO, BHI = (float(v) for v in (sys.argv[3:7] if len(sys.argv) >= 7 else (1.0, 13.0, 3.5, 12.5)))
NAME = sys.argv[7] if len(sys.argv) >= 8 else "r2_1"
out.mkdir(exist_ok=True)
d = np.loadtxt(src, delimiter=",", skiprows=1)
sel = (d[:, 0] >= FMIN) & (d[:, 0] <= FMAX)
f = d[sel, 0]
Z = d[sel, 2] + 1j * d[sel, 3]
w = 2 * np.pi * f * 1e9


def model(theta, f, n):
    w = 2 * np.pi * f * 1e9
    R0, L0, C0 = np.exp(theta[:3]) * np.array([1.0, 1e-9, 1e-12])
    z = R0 + 1j * w * L0 + 1 / (1j * w * C0)
    for k in range(n):
        Rk, fk, Qk = np.exp(theta[3 + 3 * k: 6 + 3 * k])
        z = z + Rk / (1 + 1j * Qk * (f / fk - fk / f))
    return z


def fit(n, f0s):
    theta0 = [np.log(5.0), np.log(1.0), np.log(5.0)]
    for fk in f0s[:n]:
        theta0 += [np.log(80.0), np.log(fk), np.log(4.0)]
    weight = 1 / (np.abs(Z) + 50)  # relative-ish error, so low-|Z| regions (the matched band) count
    res = least_squares(lambda t: np.concatenate([((model(t, f, n) - Z) * weight).real,
                                                  ((model(t, f, n) - Z) * weight).imag]),
                        theta0, method="trf", max_nfev=20000)
    return res.x


def s11_db(z):
    return 20 * np.log10(np.abs((z - 50) / (z + 50)))


# starting resonances: local maxima of Re(Zin)
R = Z.real
peaks = [f[i] for i in range(1, len(R) - 1) if R[i] > R[i - 1] and R[i] > R[i + 1] and R[i] > 30]
results = {}
for n in range(1, max(len(peaks), 1) + 1):
    th = fit(n, peaks)
    zf = model(th, f, n)
    band = (f >= BLO) & (f <= BHI)
    results[n] = {"theta": th, "rms_S11_dB_band": float(np.sqrt(np.mean((s11_db(zf[band]) - s11_db(Z[band])) ** 2))),
                  "rms_Z_ohm": float(np.sqrt(np.mean(np.abs(zf - Z) ** 2)))}
    print(n, "tanks:", round(results[n]["rms_S11_dB_band"], 2), "dB rms S11 error,",
          round(results[n]["rms_Z_ohm"], 1), "ohm rms Z error")

# smallest network within 0.3 dB of the best S11 error
best = min(r["rms_S11_dB_band"] for r in results.values())
n = min(k for k, r in results.items() if r["rms_S11_dB_band"] <= best + 0.3)
th = results[n]["theta"]
R0, L0, C0 = np.exp(th[:3]) * np.array([1.0, 1e-9, 1e-12])
tanks = []
for k in range(n):
    Rk, fk, Qk = np.exp(th[3 + 3 * k: 6 + 3 * k])
    tanks.append({"f_res_GHz": round(fk, 3), "R_ohm": round(Rk, 1), "Q": round(Qk, 2),
                  "L_nH": round(Rk / (2 * np.pi * fk * 1e9 * Qk) * 1e9, 3),
                  "C_pF": round(Qk / (2 * np.pi * fk * 1e9 * Rk) * 1e12, 3)})
tanks.sort(key=lambda t: t["f_res_GHz"])
summary = {"design": NAME, "fit_range_GHz": [FMIN, FMAX], "error_band_GHz": [BLO, BHI], "n_tanks": n, "R0_ohm": round(R0, 2), "L0_nH": round(L0 * 1e9, 3), "C0_pF": round(C0 * 1e12, 3),
           "tanks": tanks, "rms_S11_error_dB_band": round(results[n]["rms_S11_dB_band"], 2),
           "rms_Z_error_ohm": round(results[n]["rms_Z_ohm"], 1)}
(out / "equivalent_circuit.json").write_text(json.dumps(summary, indent=2))
print(json.dumps(summary, indent=2))

zf = model(th, f, n)
fig, ax = plt.subplots(1, 2, figsize=(12, 4.2))
ax[0].plot(f, Z.real, color="#c0392b", label="Re Zin, full-wave")
ax[0].plot(f, zf.real, "--", color="#c0392b", label="Re Zin, circuit")
ax[0].plot(f, Z.imag, color="#1f4e9a", label="Im Zin, full-wave")
ax[0].plot(f, zf.imag, "--", color="#1f4e9a", label="Im Zin, circuit")
ax[0].set_ylim(-150, 300)
ax[0].set_ylabel("Ohm")
ax[0].set_title("Input impedance")
ax[1].plot(f, s11_db(Z), color="#333333", label="full-wave (openEMS)")
ax[1].plot(f, s11_db(zf), "--", color="#e0a030", lw=2, label=f"equivalent circuit ({n} RLC tanks)")
ax[1].axhline(-10, ls=":", color="gray")
ax[1].set_ylim(-40, 0)
ax[1].set_ylabel("|S11| (dB)")
ax[1].set_title("Reflection coefficient")
for a in ax:
    a.set_xlabel("Frequency (GHz)")
    a.grid(alpha=0.3)
    a.legend(fontsize=8)
fig.suptitle(f"Equivalent circuit of design {NAME} vs full-wave simulation", fontsize=11)
fig.tight_layout()
fig.savefig(out / "equivalent_circuit_fit.png", dpi=150)
