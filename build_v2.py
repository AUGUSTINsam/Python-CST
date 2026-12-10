"""Build every output of the guide-layout V2 design from design_v2.json.

Writes:
  out_v2/V2_<variant>.dxf                layouts (substrate, top copper, ground) for each variant
  out_v2/V2_geometry_report.json         parameters, derived values, ring centres, crossings, strand coordinates
  out_v2/V2_strand_coordinates.csv       the strand centreline coordinates as a table
  cst/kolam_V2_guide.bas                 CST macro, primary design (partial ground)
  cst/kolam_V2_guide_fullground.bas      CST macro, guide panel (b) full ground (comparison)
  cst/cst_V2_build_and_solve.py          CST Python driver for the primary design
  fig_v2/V2_guide_layout_sheet.png       guide-style five-panel figure with the values
Usage: python build_v2.py
"""
import csv
import json
import sys
from dataclasses import asdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import cst_bridge as cb  # noqa: E402
import kolam_geometry as kg  # noqa: E402
import kolam_v2 as kv  # noqa: E402
import make_figures_v2 as mf  # noqa: E402

DESIGN = HERE / "design_v2.json"


def load():
    d = json.loads(DESIGN.read_text())
    return d, kv.V2Params(**d["params_mm"])


def refresh_s11_metrics(d):
    """Update the S11 numbers in design_v2.json from the latest final_v2 CSVs (after `run_project.py v2`)."""
    import numpy as np
    ver, full = HERE / "final_v2" / "V2G_verify_s11.csv", HERE / "final_v2" / "V2G_fullground_s11.csv"
    if ver.exists():
        f, s, re_, im_ = np.loadtxt(ver, delimiter=",", skiprows=1).T
        band = (f >= 2.4) & (f <= 2.4835)
        i, j = int(np.argmin(s)), int(np.argmin(abs(f - 2.44)))
        lo = hi = j
        while lo > 0 and s[lo - 1] < -10:
            lo -= 1
        while hi < len(f) - 1 and s[hi + 1] < -10:
            hi += 1
        v = d.setdefault("verified", {})
        if s[j] < -10:
            v.update(band_GHz=[round(float(f[lo]), 3), round(float(f[hi]), 3)], bw_MHz=round(float(f[hi] - f[lo]) * 1000))
        v.update(worst_dB=round(float(s[band].max()), 2), S11_at_2p44_dB=round(float(s[j]), 2),
                 f_min_GHz=round(float(f[i]), 4), S11_min_dB=round(float(s[i]), 2),
                 Zin_at_2p44_ohm=[round(float(re_[j]), 1), round(float(im_[j]), 1)])
    if full.exists():
        f, s = np.loadtxt(full, delimiter=",", skiprows=1)[:, :2].T
        band = (f >= 2.4) & (f <= 2.4835)
        d.setdefault("full_ground_comparison", {}).update(
            S11_min_dB=round(float(s.min()), 2), f_min_GHz=round(float(f[int(np.argmin(s))]), 4),
            worst_in_ISM_dB=round(float(s[band].max()), 2))
    DESIGN.write_text(json.dumps(d, indent=1))
    return d


def main():
    d, p = load()
    d = refresh_s11_metrics(d)
    out = HERE / "out_v2"
    out.mkdir(exist_ok=True)
    pf = kv.V2Params(**{**asdict(p), "L_gnd": 0.0})
    variants = {"primary_partial_ground": (kv.radiator(p), kv.ground(p, True)),
                "guide_full_ground": (kv.radiator(pf), kv.ground(pf, True)),
                "step2_continuous_path": (mf.continuous_path(p), kv.ground(p, False)),
                "step3_knot_no_dgs": (kv.radiator(p), kv.ground(p, False))}
    for name, (top, bot) in variants.items():
        kg.export_dxf(out / f"V2_{name}.dxf", p, top, bot)
    rep = kv.report(p)
    rep["design"] = d.get("name", "V2-guide")
    rep["verified"] = d.get("verified")
    (out / "V2_geometry_report.json").write_text(json.dumps(rep, indent=2))
    with open(out / "V2_strand_coordinates.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["strand", "point", "x_mm", "y_mm"])
        for name, pts in rep["strand_centrelines_mm"].items():
            for i, (x, y) in enumerate(pts):
                w.writerow([name, i, x, y])
    (HERE / "cst").mkdir(exist_ok=True)
    title = f"Kolam-Knot V2 guide layout ({d.get('name', 'V2-guide')})"
    cb.write_macro(HERE / "cst" / "kolam_V2_guide.bas", cb.make_history(p, stage=5), title=title)
    cb.write_macro(HERE / "cst" / "kolam_V2_guide_fullground.bas", cb.make_history(pf, stage=5),
                   title=title + " - full ground (guide panel b)")
    cb.write_python_driver(HERE / "cst" / "cst_V2_build_and_solve.py", cb.make_history(p, stage=5),
                           cst_file="kolam_V2_guide.cst", csv_name="cst_V2_guide_s11.csv")
    (HERE / "fig_v2").mkdir(exist_ok=True)
    fgc = d.get("full_ground_comparison")
    note = (f"Full-ground comparison (same dimensions): S11 min {fgc['S11_min_dB']:.1f} dB,\nno -10 dB band "
            "-> full ground cannot cover the ISM band." if fgc else None)
    mf.sheet(p, HERE / "fig_v2" / "V2_guide_layout_sheet.png", mf.perf_lines(d.get("verified")), note)
    mf.sheet(pf, HERE / "fig_v2" / "V2_guide_full_ground_sheet.png", None)
    print("V2 outputs written:", out, HERE / "cst", HERE / "fig_v2")
    print("checks:", kv.check(p))


def s11_comparison(out=HERE / "fig_v2" / "V2_s11_comparison.png"):
    """S11 of the verified V2 design, the same design with the guide's full ground, and K24."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np
    curves = [("V2 guide layout, partial ground (0.25 mm mesh)", HERE / "final_v2" / "V2G_verify_s11.csv", "#c0562a", "-"),
              ("V2 guide layout, full ground as in panel (b) (0.5 mm mesh)", HERE / "final_v2" / "V2G_fullground_s11.csv", "#2f5d3a", "--"),
              ("K24 (previous design, 0.25 mm mesh)", HERE / "final24" / "K24_verify_s11.csv", "#4a6fa5", ":")]
    plt.figure(figsize=(8, 4.6))
    plt.axvspan(2.400, 2.4835, color="#f2d16b", alpha=0.35, label="ISM 2.400-2.4835 GHz")
    for lab, path, c, ls in curves:
        if path.exists():
            d = np.loadtxt(path, delimiter=",", skiprows=1)
            plt.plot(d[:, 0], d[:, 1], color=c, ls=ls, lw=1.8, label=lab)
    plt.axhline(-10, color="gray", lw=0.8, ls="--")
    plt.xlim(1.5, 3.5)
    plt.xlabel("Frequency (GHz)")
    plt.ylabel("|S11| (dB)")
    plt.title("Kolam-Knot V2 (guide layout): simulated S11, openEMS")
    plt.grid(alpha=0.3)
    plt.legend(fontsize=8, loc="lower left")
    plt.tight_layout()
    plt.savefig(out, dpi=150)
    plt.close()


if __name__ == "__main__":
    main()
    s11_comparison()
