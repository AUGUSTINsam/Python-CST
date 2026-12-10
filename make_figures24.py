"""Report / slide figures for the 2.4 GHz design K24 -> fig24/*.png"""
import glob
import json
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

import design24 as D24  # noqa: E402
from ism import ism_metrics, load  # noqa: E402

OUT = Path("fig24")
OUT.mkdir(exist_ok=True)
INK, ACC, SAF, MUT = "#16213E", "#B8432E", "#E0A458", "#8a94a6"
plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3, "axes.edgecolor": "#888"})
ISM = D24.ISM


def shade(ax):
    ax.axvspan(*ISM, color=SAF, alpha=0.3, lw=0, label="ISM 2.400–2.4835 GHz")


def s11_evolution():
    fig, ax = plt.subplots(figsize=(8, 4.4))
    shade(ax)
    for lab, p, kw in (("Stage 1: circular patch (reference)", "sim/s1_ref_final_s11.csv", {}),
                       ("Stage 2: continuous kolam path, full ground", "final24/stage2_full_s11.csv", {}),
                       ("Stage 3: coupled-gap knot, full ground", "final24/stage3_full_s11.csv", {}),
                       ("Stage 4: knot + DGS, full ground (client drawing)", "final24/stage4_full_s11.csv", {}),
                       ("K24: partial ground + DGS, AI-optimized", "final24/K24_verify_s11.csv",
                        dict(color=ACC, lw=2.6))):
        f, s = load(p)
        ax.plot(f, s, label=lab, **({"lw": 1.3} | kw))
    ax.axhline(-10, color="k", ls="--", lw=0.7)
    ax.set_xlim(1.5, 3.5)
    ax.set_ylim(-45, 0)
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("S11 (dB)")
    ax.legend(fontsize=8, loc="lower right")
    ax.set_title("Design evolution at the 2.4 GHz scale")
    fig.tight_layout()
    fig.savefig(OUT / "s11_evolution.png", dpi=160)


def final_s11():
    f, s = load("final24/K24_verify_s11.csv")
    m = ism_metrics(f, s)
    g = np.clip(10 ** (s / 20), 0, 0.999)
    v = (1 + g) / (1 - g)
    fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
    for a in ax:
        shade(a)
        a.set_xlim(2.0, 2.9)
        a.set_xlabel("Frequency (GHz)")
    ax[0].plot(f, s, color=ACC, lw=2.2, label="K24 (openEMS, 0.25 mm mesh)")
    ax[0].axhline(-10, color="k", ls="--", lw=0.7)
    ax[0].annotate(f"−10 dB band {m['fL']:.3f}–{m['fH']:.3f} GHz\n{m['bw_MHz']:.0f} MHz ({m['fbw_%']:.1f} %)",
                   (m["fH"], -10), (2.62, -22), fontsize=9, arrowprops=dict(arrowstyle="->", color=INK))
    ax[0].set_ylim(-45, 0)
    ax[0].set_ylabel("S11 (dB)")
    ax[0].legend(fontsize=8, loc="lower left")
    ax[0].set_title(f"Reflection coefficient: worst in ISM band {m['worst_ism_dB']:.1f} dB")
    ax[1].plot(f, v, color=INK, lw=2)
    ax[1].axhline(2, color="k", ls="--", lw=0.7)
    ax[1].set_ylim(1, 4)
    ax[1].set_ylabel("VSWR")
    sel = (f >= ISM[0]) & (f <= ISM[1])
    ax[1].set_title(f"VSWR: at most {v[sel].max():.2f} across the ISM band")
    fig.tight_layout()
    fig.savefig(OUT / "final_s11_vswr.png", dpi=160)


def mesh():
    fig, ax = plt.subplots(figsize=(7, 4))
    shade(ax)
    for lab, p, c in (("0.30 mm", "final24/K24_v03_s11.csv", MUT), ("0.25 mm (reported)", "final24/K24_verify_s11.csv", ACC),
                      ("0.22 mm", "final24/K24_v022_s11.csv", INK)):
        f, s = load(p)
        m = ism_metrics(f, s)
        ax.plot(f, s, color=c, lw=1.8, label=f"{lab}: {m['fL']:.3f}–{m['fH']:.3f} GHz")
    ax.axhline(-10, color="k", ls="--", lw=0.7)
    ax.set_xlim(2.1, 2.8)
    ax.set_ylim(-50, 0)
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("S11 (dB)")
    ax.set_title("Mesh convergence of K24")
    ax.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(OUT / "mesh_convergence.png", dpi=160)


def optimization():
    import opt24 as O
    X, Y, ids = O.dataset()
    w = np.array([O.metrics(i)["worst_margin_dB"] for i in ids])
    b = np.array([O.board(x) for x in X])
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    for pre, lab, mk, col in (("d", "Global DOE (28, Latin hypercube)", "o", MUT), ("r", "Global AI infill (5)", "s", "#2B6CB0"),
                              ("t", "Trust-region DOE (10)", "^", "#2F855A"), ("L", "Trust-region AI infill (12)", "D", ACC)):
        m = np.array([i.startswith(pre) for i in ids])
        ax.scatter(b[m], w[m], s=34, marker=mk, c=col, label=lab)
    k = ids.index("L2_3")
    ax.scatter([b[k]], [w[k]], s=300, marker="*", c=SAF, ec="k", zorder=5, label="L2_3 (selected)")
    ax.axhline(-10, color="k", ls="--", lw=0.7)
    ax.set_xlabel("Board size (mm)")
    ax.set_ylabel("Worst S11 in 2.38–2.505 GHz (dB)")
    ax.set_title("All 55 full-wave designs of the optimization (0.5 mm mesh)")
    ax.legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    fig.savefig(OUT / "optimization.png", dpi=160)


def pattern3d():
    d = np.load("final24/K24_verify_pattern3d.npz")
    k = int(np.argmin(np.abs(d["f_GHz"] - 2.44)))
    off = d["realized_gain_dBi"][k] - d["directivity_dBi"][k].max()
    G = d["directivity_dBi"][k] + off
    th, ph = np.radians(d["theta_deg"]), np.radians(d["phi_deg"])
    T, P = np.meshgrid(th, ph, indexing="ij")
    rng = 30
    r = np.clip(G - (G.max() - rng), 0, None) / rng
    fig = plt.figure(figsize=(6.5, 5.5))
    ax = fig.add_subplot(111, projection="3d")
    cm = matplotlib.colormaps["jet"]
    nrm = matplotlib.colors.Normalize(G.max() - rng, G.max())
    ax.plot_surface(r * np.sin(T) * np.cos(P), r * np.sin(T) * np.sin(P), r * np.cos(T), facecolors=cm(nrm(G)),
                    rstride=1, cstride=1, linewidth=0, antialiased=False, shade=False)
    fig.colorbar(matplotlib.cm.ScalarMappable(nrm, cm), ax=ax, shrink=0.6, pad=0.1, label="Realized gain (dBi)")
    for a in "xyz":
        getattr(ax, f"set_{a}lim")(-1, 1)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(22, -55)
    ax.set_title(f"K24 3D realized-gain pattern at {d['f_GHz'][k]:.2f} GHz (max {G.max():.2f} dBi)")
    fig.tight_layout()
    fig.savefig(OUT / "pattern3d_2p44.png", dpi=160)


def tolerance():
    files = sorted(glob.glob("final24/K24_tol_*_s11.csv"))
    if not files:
        return
    fig, ax = plt.subplots(figsize=(8, 4.4))
    shade(ax)
    for p in files:
        f, s = load(p)
        ax.plot(f, s, lw=1, alpha=0.85, label=Path(p).stem.replace("K24_tol_", "").replace("_s11", ""))
    f, s = load("final24/K24_v03_s11.csv")
    ax.plot(f, s, color="k", lw=2.2, label="nominal (0.30 mm mesh)")
    ax.axhline(-10, color="k", ls="--", lw=0.7)
    ax.set_xlim(2.1, 2.8)
    ax.set_ylim(-55, 0)
    ax.set_xlabel("Frequency (GHz)")
    ax.set_ylabel("S11 (dB)")
    ax.set_title("Manufacturing tolerance of K24")
    ax.legend(fontsize=7, ncol=2, loc="lower right")
    fig.tight_layout()
    fig.savefig(OUT / "tolerance.png", dpi=160)


if __name__ == "__main__":
    for fn in (s11_evolution, final_s11, mesh, optimization, pattern3d, tolerance):
        fn()
        print("ok", fn.__name__)
