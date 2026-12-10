"""openEMS (FDTD) simulation of any design stage of the Kolam-Knot antenna.

Usage (inside the openEMS venv):
  python simulate.py <stage> [--res 0.5] [--fmin 1] [--fmax 4] [--out sim]
  stage: 1 = circular patch, 2 = continuous kolam path, 3 = coupled-gap knot, 4 = V2 with offset complementary DGS,
         5 = guide-layout V2 (kolam_v2.py: alpha-loop lobes, double bands, full ground + DGS)

The top copper and ground are taken from kolam_geometry.py, so the simulated model is the same
geometry as the DXF layouts. Excitation: 50-ohm lumped port between ground and the feed line at the board edge.
Output: S11 data (CSV) and an S11 plot.
"""
import argparse
import os
import sys
from pathlib import Path

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from CSXCAD import ContinuousStructure  # noqa: E402
from openEMS import openEMS  # noqa: E402
from openEMS.physical_constants import C0  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import kolam_geometry as kg  # noqa: E402

UNIT = 1e-3  # mm


def polys(geom):
    return list(geom.geoms) if hasattr(geom, "geoms") else [geom]


def add_polygons(prop_metal, prop_hole, geom, z, prio):
    """CSXCAD polygons have no holes: draw each exterior as metal, then each interior as a
    higher-priority non-metal patch on the same plane."""
    for poly in polys(geom):
        xs, ys = poly.exterior.coords.xy
        prop_metal.AddPolygon([np.array(xs), np.array(ys)], "z", z, priority=prio)
        for ring in poly.interiors:
            xs, ys = ring.coords.xy
            prop_hole.AddPolygon([np.array(xs), np.array(ys)], "z", z, priority=prio + 10)


def build_and_run(stage, res, fmin, fmax, out, overrides=None, tag=None, ff=None, jdump=None):
    if stage == 5:
        import kolam_v2 as kv
        p = kv.V2Params()
    else:
        p = kg.KolamParams()
    for k, v in (overrides or {}).items():
        setattr(p, k, float(v))
    tag = tag or f"stage{stage}"
    gnd_geom = None
    if stage == 5:
        top, gnd_geom = kv.radiator(p), kv.ground(p, True)
    elif stage == 1:
        top, with_dgs = kg.stage1_patch(p), False
    elif stage == 2:
        top, with_dgs = kg.stage2_continuous_path(p), False
    elif stage == 3:
        top, with_dgs = kg.stage3_knot(p)[0], False
    else:
        top, with_dgs = kg.stage3_knot(p)[0], True

    er, tand = 4.4, 0.02
    f0 = (fmin + fmax) / 2 * 1e9
    fc = (fmax - fmin) / 2 * 1e9
    h = p.h_sub

    FDTD = openEMS(NrTS=60000, EndCriteria=1e-4)
    FDTD.SetGaussExcite(f0, fc)
    FDTD.SetBoundaryCond(["MUR"] * 6)
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(UNIT)

    # Substrate (loss from tan d at f0)
    kappa = tand * 2 * np.pi * f0 * 8.854e-12 * er
    sub = CSX.AddMaterial("FR4", epsilon=er, kappa=kappa)
    sub.AddBox([-p.W_sub / 2, -p.L_sub / 2, 0], [p.W_sub / 2, p.L_sub / 2, h], priority=0)

    air = CSX.AddMaterial("air_patch", epsilon=1.0)
    fr4_plane = CSX.AddMaterial("FR4_slot", epsilon=er, kappa=kappa)
    gnd = CSX.AddMetal("ground")
    # ground (full or partial) with DGS slots as holes; holes are filled with substrate material
    add_polygons(gnd, fr4_plane, gnd_geom if gnd_geom is not None else kg.ground(p, with_dgs), 0, 10)
    patch = CSX.AddMetal("radiator")
    add_polygons(patch, air, top, h, 10)

    # Mesh: uniform in-plane resolution over the board, graded into the air box
    lam_max = C0 / (fmin * 1e9) / UNIT
    air_pad = lam_max / 4
    x = np.arange(-p.W_sub / 2, p.W_sub / 2 + res / 2, res)
    y = np.arange(-p.L_sub / 2, p.L_sub / 2 + res / 2, res)
    mesh.AddLine("x", x)
    mesh.AddLine("y", y)
    mesh.AddLine("x", [-p.W_sub / 2 - air_pad, p.W_sub / 2 + air_pad])
    mesh.AddLine("y", [-p.L_sub / 2 - air_pad, p.L_sub / 2 + air_pad])
    mesh.AddLine("z", np.linspace(0, h, 5))
    mesh.AddLine("z", [-air_pad, h + air_pad])
    lam_min = C0 / (fmax * 1e9) / UNIT
    mesh.SmoothMeshLines("all", lam_min / 20, 1.4)

    # 50-ohm lumped port at the feed edge
    y0 = -p.L_sub / 2
    fx = getattr(p, "feed_x", 0.0)
    port = FDTD.AddLumpedPort(1, 50, [fx - p.W_f / 2, y0, 0], [fx + p.W_f / 2, y0 + res, h], "z", excite=True)

    nf2ff = FDTD.CreateNF2FFBox() if ff else None
    if jdump:
        # frequency-domain total current density on the radiator plane (HDF5), for surface-current plots
        jd = CSX.AddDump("Jt_top", dump_type=13, file_type=1, frequency=np.array(jdump) * 1e9)
        jd.AddBox([-p.W_sub / 2, -p.L_sub / 2, h], [p.W_sub / 2, p.L_sub / 2, h])

    out = os.path.abspath(out)
    os.makedirs(out, exist_ok=True)
    sim_path = os.path.abspath(os.path.join(out, f"{tag}_run"))
    print("cells:", len(mesh.GetLines("x")) * len(mesh.GetLines("y")) * len(mesh.GetLines("z")), flush=True)
    FDTD.Run(sim_path, cleanup=True, verbose=1)

    f = np.linspace(fmin * 1e9, fmax * 1e9, 1201)
    port.CalcPort(sim_path, f)
    s11 = port.uf_ref / port.uf_inc
    s11_db = 20 * np.log10(np.abs(s11))
    zin = port.uf_tot / port.if_tot

    np.savetxt(os.path.join(out, f"{tag}_s11.csv"),
               np.column_stack([f / 1e9, s11_db, zin.real, zin.imag]),
               delimiter=",", header="f_GHz,S11_dB,Re_Zin,Im_Zin", comments="")

    i = int(np.argmin(s11_db))
    below = f[s11_db < -10]
    summary = {"run": tag, "f_min_S11_GHz": round(f[i] / 1e9, 4), "S11_min_dB": round(float(s11_db[i]), 2),
               "Zin_at_min": f"{zin[i].real:.1f} {zin[i].imag:+.1f}j ohm"}
    if below.size:
        # contiguous -10 dB band around the minimum
        mask = s11_db < -10
        lo = i
        while lo > 0 and mask[lo - 1]:
            lo -= 1
        hi = i
        while hi < len(f) - 1 and mask[hi + 1]:
            hi += 1
        if mask[i]:
            bw = 2 * (f[hi] - f[lo]) / (f[hi] + f[lo]) * 100  # standard fractional bandwidth
            summary.update({"band_-10dB_GHz": f"{f[lo]/1e9:.3f}-{f[hi]/1e9:.3f}", "fractional_BW_%": round(bw, 2)})
    else:
        summary["band_-10dB_GHz"] = "none (not matched below -10 dB)"

    if ff:
        summary["far_field"] = far_field(nf2ff, port, sim_path, ff, out, tag, h)

    plt.figure(figsize=(7, 4))
    plt.plot(f / 1e9, s11_db, lw=1.8, color="#c0562a")
    plt.axhline(-10, color="gray", ls="--", lw=0.8)
    plt.xlabel("Frequency (GHz)")
    plt.ylabel("|S11| (dB)")
    plt.title(f"{tag}: simulated S11 (openEMS, {res} mm mesh)")
    plt.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out, f"{tag}_s11.png"), dpi=150)
    return summary


def far_field(nf2ff, port, sim_path, ff_ghz, out, tag, h):
    """Peak directivity, radiation efficiency, gain, realized gain and two pattern cuts per frequency.
    Cuts: phi = 0 deg (xz plane) and phi = 90 deg (yz plane, contains the feed axis)."""
    freqs = np.array(ff_ghz) * 1e9
    port.CalcPort(sim_path, freqs)
    theta = np.arange(-180.0, 181.0, 2.0)
    phi = [0.0, 90.0]
    r = nf2ff.CalcNF2FF(sim_path, freqs, theta, phi, center=[0, 0, h / 2 * UNIT], read_cached=False)
    rows, results = [], []
    fig, axes = plt.subplots(1, len(freqs), subplot_kw={"projection": "polar"}, figsize=(4.2 * len(freqs), 4.2))
    axes = np.atleast_1d(axes)
    for i, fq in enumerate(freqs):
        D = float(r.Dmax[i])
        p_acc = float(np.real(port.P_acc[i]))
        p_inc = float(np.real(port.P_inc[i]))
        eff = float(r.Prad[i]) / p_acc
        gain = 10 * np.log10(D * eff)
        realized = 10 * np.log10(D * float(r.Prad[i]) / p_inc)
        results.append({"f_GHz": fq / 1e9, "directivity_dBi": round(10 * np.log10(D), 2),
                        "rad_efficiency_%": round(eff * 100, 1), "gain_dBi": round(gain, 2),
                        "realized_gain_dBi": round(realized, 2)})
        E = r.E_norm[i]  # shape (theta, phi)
        Ddb = 20 * np.log10(E / E.max() + 1e-12) + 10 * np.log10(D)
        for j, ph in enumerate(phi):
            axes[i].plot(np.radians(theta), np.clip(Ddb[:, j], -30, None),
                         label=f"phi={ph:.0f} deg ({'xz' if ph == 0 else 'yz'})")
            for t, v in zip(theta, Ddb[:, j]):
                rows.append([fq / 1e9, ph, t, v])
        axes[i].set_title(f"{fq/1e9:.2f} GHz  (D = {10*np.log10(D):.1f} dBi)", fontsize=9)
        axes[i].set_rlim(-30, max(5, 10 * np.log10(D) + 1))
        axes[i].set_theta_zero_location("N")  # theta = 0 (broadside, +z) at the top
        axes[i].set_theta_direction(-1)
        axes[i].tick_params(labelsize=7)
    axes[0].legend(fontsize=7, loc="lower left", bbox_to_anchor=(-0.15, -0.15))
    fig.suptitle(f"{tag}: directivity patterns (dBi)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, f"{tag}_patterns.png"), dpi=150)
    plt.close(fig)
    np.savetxt(os.path.join(out, f"{tag}_patterns.csv"), np.array(rows), delimiter=",",
               header="f_GHz,phi_deg,theta_deg,directivity_dBi", comments="")
    # full-sphere pattern (for 3D plots in the GUI): directivity in dBi on a 5-degree grid
    th3 = np.arange(0.0, 181.0, 5.0)
    ph3 = np.arange(0.0, 361.0, 5.0)
    r3 = nf2ff.CalcNF2FF(sim_path, freqs, th3, ph3, center=[0, 0, h / 2 * UNIT], read_cached=False,
                         outfile="nf2ff_3d.h5")
    d3 = np.array([20 * np.log10(r3.E_norm[i] / r3.E_norm[i].max() + 1e-12) + 10 * np.log10(float(r3.Dmax[i]))
                   for i in range(len(freqs))])
    np.savez(os.path.join(out, f"{tag}_pattern3d.npz"), f_GHz=freqs / 1e9, theta_deg=th3, phi_deg=ph3,
             directivity_dBi=d3, efficiency=np.array([x["rad_efficiency_%"] / 100 for x in results]),
             realized_gain_dBi=np.array([x["realized_gain_dBi"] for x in results]))
    return results


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", type=int, choices=[1, 2, 3, 4, 5])
    ap.add_argument("--res", type=float, default=0.5)
    ap.add_argument("--fmin", type=float, default=1.0)
    ap.add_argument("--fmax", type=float, default=4.0)
    ap.add_argument("--out", default="sim")
    ap.add_argument("--set", nargs="*", default=[], help="parameter overrides, e.g. L_gnd=6 g_couple=0.3")
    ap.add_argument("--tag", default=None, help="name for the output files")
    ap.add_argument("--ff", nargs="*", type=float, default=None, help="far-field frequencies in GHz")
    ap.add_argument("--jdump", nargs="*", type=float, default=None, help="surface-current dump frequencies in GHz")
    a = ap.parse_args()
    a.out = os.path.abspath(a.out)          # fix the folder before openEMS changes the working directory
    start_dir = os.getcwd()
    ov = dict(kv.split("=") for kv in a.set)
    res = build_and_run(a.stage, a.res, a.fmin, a.fmax, a.out, ov, a.tag, a.ff, a.jdump)
    print(res)
    os.chdir(start_dir)
    with open(os.path.join(a.out, "results.jsonl"), "a") as fh:
        fh.write(repr(res) + "\n")
