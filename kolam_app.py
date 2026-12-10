"""Kolam-Knot Coupled Resonator Antenna Studio: desktop application.

Run:  py -3.13 kolam_app.py      (Windows)      python kolam_app.py   (Linux)

Tabs
  Overview        headline results and the workflow of the project
  Antenna Design  parametric 2D layout of every design stage with dimensions; edit parameters, export DXF
  3D Model        rotatable 3D model of substrate, kolam-knot radiator, partial ground and DGS slot
  S-Parameters    S11, return loss, VSWR, input impedance and Smith chart for every simulated design
  Radiation       2D pattern cuts, full 3D radiation pattern, gain and efficiency
  AI Optimization the trained surrogate model (PCA + Gaussian processes), live prediction, NSGA-II
  How It Works    surface currents and equivalent circuit
  Simulation Lab  run a new openEMS full-wave simulation from the GUI and watch it run
  CST Studio      CST model generation (VBA macro / Python API), CST run, import and comparison of CST results
"""
import ast
import glob
import json
import math
import os
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
os.chdir(HERE)
sys.path.insert(0, str(HERE))
os.environ.setdefault("QT_API", "pyside6")

import numpy as np  # noqa: E402
import matplotlib  # noqa: E402

matplotlib.use("QtAgg")
from matplotlib.figure import Figure  # noqa: E402
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT  # noqa: E402
from matplotlib.patches import PathPatch, Rectangle, Circle  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402,F401
from PySide6 import QtCore, QtGui, QtWidgets  # noqa: E402
from shapely.geometry import MultiPolygon, Polygon  # noqa: E402
import shapely  # noqa: E402

import kolam_geometry as kg  # noqa: E402
import cst_bridge as cb  # noqa: E402
import design24 as D24  # noqa: E402
import kolam_v2 as kv  # noqa: E402
import json  # noqa: E402
from dataclasses import fields as dc_fields  # noqa: E402
from ism import ism_metrics  # noqa: E402

# ----------------------------------------------------------------------------------------------- style
INK, PAPER, PAPER2, ACCENT, MUTED, SAFFRON = "#16213E", "#FAF7F0", "#EFE9DD", "#B8432E", "#4A5568", "#E0A458"
COPPER, COPPER_DK, FR4, SLOT = "#C9822F", "#9A5B1E", "#5E8C4A", "#FAF7F0"
CYCLE = [ACCENT, "#2B6CB0", "#2F855A", "#B7791F", "#6B46C1", "#C05621", "#2C7A7B", "#97266D", "#4A5568"]
matplotlib.rcParams.update({"axes.prop_cycle": matplotlib.cycler(color=CYCLE), "font.size": 9,
                            "axes.titlesize": 10, "axes.grid": True, "grid.alpha": 0.3,
                            "figure.facecolor": "white", "axes.edgecolor": "#888"})

FINAL = dict(D24.PARAMS)          # previous design K24
FN = D24.NAME
ISM = D24.ISM
try:                               # final design: the guide's V2 layout (kolam_v2.py, design_v2.json)
    V2D = json.loads((HERE / "design_v2.json").read_text())
except Exception:  # noqa: BLE001
    V2D = {"params_mm": {}}
V2FINAL = dict(V2D.get("params_mm", {}))
VN = "V2"
F_V2 = "final_v2/V2G_verify_s11.csv"
F_V2_FULL = "final_v2/V2G_fullground_s11.csv"
PRESETS = {
    "Final design V2: guide layout (2.4 GHz ISM, partial ground + DGS)": (5, V2FINAL),
    "V2 guide layout with the guide's full ground (panel b, comparison)": (5, {**V2FINAL, "L_gnd": 0.0}),
    f"Previous design {FN} (2.4 GHz ISM: partial ground + DGS)": (4, FINAL),
    "Stage 1: reference circular patch (2.4 GHz)": (1, {}),
    "Stage 2: continuous kolam path (full ground)": (2, D24.FULL_GROUND),
    "Stage 3: coupled-gap kolam knot (full ground)": (3, D24.FULL_GROUND),
    "Stage 4: knot + complementary DGS, full ground (client drawing)": (4, D24.FULL_GROUND),
}
F_VERIFY = "final24/K24_verify_s11.csv"
PARAM_INFO = [  # name, label, min, max, step
    ("W_sub", "Substrate width W_sub", 20, 120, 0.5), ("L_sub", "Substrate length L_sub", 20, 120, 0.5),
    ("h_sub", "Substrate height h", 0.4, 3.2, 0.1), ("W_f", "Feed width W_f", 0.5, 5, 0.05),
    ("W_trace", "Trace width W_trace", 0.3, 4, 0.05), ("R_curve", "Loop radius R_curve", 2, 14, 0.05),
    ("s_band", "Double-band pitch s_band (V2)", 1, 8, 0.05),
    ("g_couple", "Coupling gap g_couple", 0.1, 2, 0.05), ("L_center", "Centre diamond L_center", 4, 26, 0.05),
    ("L_gnd", "Ground length L_gnd (0 = full)", 0, 60, 0.05), ("W_slot", "DGS slot width W_slot", 0.5, 8, 0.05),
    ("R_dgs", "DGS crescent radius R_dgs", 2, 18, 0.05), ("dgs_offset", "DGS offset", 0, 10, 0.05),
    ("L_dgs", "DGS diamond size L_dgs", 2, 24, 0.05), ("patch_radius", "Patch radius (stage 1)", 8, 25, 0.05),
    ("inset", "Inset depth (stage 1)", 0, 16, 0.5),
]


# ----------------------------------------------------------------------------------------------- data
def load_s11(path):
    a = np.loadtxt(path, delimiter=",", skiprows=1, ndmin=2)
    z = a[:, 2] + 1j * a[:, 3] if a.shape[1] >= 4 and "S11_re" not in open(path).readline() else None
    return {"f": a[:, 0], "s": a[:, 1], "z": z}


def bands(f, s, thr=-10.0):
    m = s < thr
    out, i = [], 0
    while i < len(m):
        if m[i]:
            j = i
            while j + 1 < len(m) and m[j + 1]:
                j += 1
            out.append((f[i], f[j]))
            i = j + 1
        else:
            i += 1
    return out


def metrics(f, s):
    b = bands(f, s)
    k = int(np.argmin(s))
    if not b:
        return {"band": "none", "fL": None, "fH": None, "fbw": 0.0, "smin": s[k], "fmin": f[k]}
    fL, fH = max(b, key=lambda t: t[1] - t[0])
    return {"band": f"{fL:.2f}-{fH:.2f}", "fL": fL, "fH": fH, "fbw": 200 * (fH - fL) / (fH + fL), "smin": s[k],
            "fmin": f[k], "nb": len(b)}


def vswr(s_db):
    g = np.clip(10 ** (s_db / 20), 0, 0.999)
    return (1 + g) / (1 - g)


def parse_results(path):
    out = []
    if not os.path.exists(path):
        return out
    for ln in open(path):
        ln = re.sub(r"np\.float64\(([^)]*)\)", r"\1", ln.strip())
        if ln.startswith("{"):
            try:
                out.append(ast.literal_eval(ln))
            except Exception:
                pass
    return out


def first(*paths):
    for p in paths:
        if os.path.exists(p):
            return p
    return None


def discover():
    """Every simulated S11 data set on disk: (group, label, path)."""
    D = []

    def add(group, label, *paths):
        p = first(*paths)
        if p:
            D.append((group, label, p))

    add("Final design", "V2 guide layout final (2.4 GHz ISM)", F_V2)
    add("Final design", f"Previous design {FN} (2.4 GHz ISM)", F_VERIFY, "final24/K24_v022_s11.csv")
    g = "V2 guide layout"
    add(g, "V2 guide layout, full ground (panel b comparison)", F_V2_FULL)
    for p in sorted(glob.glob("opt_v2guide/[ptv]*_s11.csv")):
        D.append(("V2 guide layout: tuning runs", Path(p).stem.replace("_s11", ""), p))
    g = "Design evolution"
    add(g, "Stage 1: reference circular patch", "sim/s1_ref_final_s11.csv")
    for st, n in ((2, "continuous path"), (3, "coupled-gap knot"), (4, "knot + DGS (client drawing)")):
        add(g, f"Stage {st}: {n}, full ground", f"final24/stage{st}_full_s11.csv")
    g = "Mesh convergence"
    add(g, f"{FN} at 0.30 mm mesh", "final24/K24_v03_s11.csv")
    add(g, f"{FN} at 0.22 mm mesh", "final24/K24_v022_s11.csv")
    add(g, "L2_3 (before scaling) 0.30 mm", "final24/L2_3_v03_s11.csv")
    order = {"d": 0, "r": 1, "t": 2, "L": 3}
    for p in sorted(glob.glob("opt24/*_s11.csv"), key=lambda q: (order.get(Path(q).stem[0], 9), Path(q).stem)):
        n = Path(p).stem.replace("_s11", "")
        grp = {"d": "AI optimization: global DOE", "r": "AI optimization: global infill",
               "t": "AI optimization: trust-region DOE", "L": "AI optimization: trust-region infill"}[n[0]]
        D.append((grp, n, p))
    for p in sorted(glob.glob(f"final24/{FN}_tol_*_s11.csv")):
        D.append((f"Tolerance of {FN}", Path(p).stem.replace(f"{FN}_tol_", "").replace("_s11", ""), p))
    for p in sorted(glob.glob("lab/*_s11.csv")):
        D.append(("Simulation Lab runs", Path(p).stem.replace("_s11", ""), p))
    for p in sorted(glob.glob("cst/*s11*.csv")) + sorted(glob.glob("cst/*.txt")):
        D.append(("CST results", "CST: " + Path(p).stem, p))
    return D


# ----------------------------------------------------------------------------------------------- helpers
class Canvas(QtWidgets.QWidget):
    def __init__(self, w=6, h=4, toolbar=True, projection=None):
        super().__init__()
        self.fig = Figure(figsize=(w, h), tight_layout=True)
        self.canvas = FigureCanvasQTAgg(self.fig)
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        if toolbar:
            lay.addWidget(NavigationToolbar2QT(self.canvas, self))
        lay.addWidget(self.canvas)

    def draw(self):
        self.canvas.draw_idle()


class Worker(QtCore.QThread):
    done = QtCore.Signal(object)
    failed = QtCore.Signal(str)

    def __init__(self, fn, *a):
        super().__init__()
        self.fn, self.a = fn, a

    def run(self):
        try:
            self.done.emit(self.fn(*self.a))
        except Exception as e:  # noqa: BLE001
            import traceback
            self.failed.emit(f"{e}\n{traceback.format_exc()}")


def card(title, value, sub=""):
    w = QtWidgets.QFrame()
    w.setObjectName("card")
    l = QtWidgets.QVBoxLayout(w)
    t = QtWidgets.QLabel(title.upper())
    t.setObjectName("cardTitle")
    v = QtWidgets.QLabel(value)
    v.setObjectName("cardValue")
    l.addWidget(t)
    l.addWidget(v)
    if sub:
        s = QtWidgets.QLabel(sub)
        s.setObjectName("cardSub")
        s.setWordWrap(True)
        l.addWidget(s)
    return w


def flow(steps):
    w = QtWidgets.QWidget()
    l = QtWidgets.QHBoxLayout(w)
    l.setContentsMargins(0, 4, 0, 4)
    for i, (head, body) in enumerate(steps):
        b = QtWidgets.QLabel(f"<b>{head}</b><br><span style='color:{MUTED}'>{body}</span>")
        b.setObjectName("step")
        b.setWordWrap(True)
        b.setAlignment(QtCore.Qt.AlignCenter)
        l.addWidget(b, 1)
        if i < len(steps) - 1:
            a = QtWidgets.QLabel("➜")
            a.setStyleSheet(f"color:{ACCENT}; font-size:18px;")
            l.addWidget(a)
    return w


def heading(text, sub=""):
    w = QtWidgets.QLabel(f"<span style='font-size:15px; font-weight:600; color:{INK}'>{text}</span>"
                         + (f"<br><span style='color:{MUTED}'>{sub}</span>" if sub else ""))
    w.setWordWrap(True)
    return w


def image_label(path, max_w=900):
    lab = QtWidgets.QLabel()
    lab.setAlignment(QtCore.Qt.AlignCenter)
    if path and os.path.exists(path):
        pm = QtGui.QPixmap(path)
        lab.setPixmap(pm.scaledToWidth(min(max_w, pm.width()), QtCore.Qt.SmoothTransformation))
    else:
        lab.setText(f"(image not found: {path})")
    return lab


def polys(g):
    if g is None or g.is_empty:
        return []
    if isinstance(g, Polygon):
        return [g]
    return [x for x in getattr(g, "geoms", []) if isinstance(x, Polygon)]


def patch_of(geom, **kw):
    return PathPatch(kg._to_mpl_path(geom), **kw)


def make_params(stage, ov):
    """Parameter object for a stage: V2Params for the guide layout (stage 5), KolamParams otherwise."""
    return kv.V2Params(**ov) if stage == 5 else kg.KolamParams(**ov)


def param_sets(p):
    return [f"{f.name}={getattr(p, f.name)}" for f in dc_fields(p) if f.name != "arc_res"]


# ----------------------------------------------------------------------------------------------- shared model
class Model(QtCore.QObject):
    changed = QtCore.Signal()
    dataset_added = QtCore.Signal(str, str, str)

    def __init__(self):
        super().__init__()
        self.stage = 5
        self.p = make_params(5, V2FINAL)
        self.preset = list(PRESETS)[0]

    def set(self, stage=None, **kw):
        if stage is not None:
            self.stage = stage
        for k, v in kw.items():
            setattr(self.p, k, float(v))
        self.changed.emit()

    def geometry(self):
        return cb.stage_geometry(self.p, self.stage)


# ----------------------------------------------------------------------------------------------- 2D layout
def draw_layout(ax, p, stage, view="both", dims=True):
    top, gnd = cb.stage_geometry(p, stage)
    W, L = p.W_sub, p.L_sub
    ax.clear()
    ax.add_patch(Rectangle((-W / 2, -L / 2), W, L, fc="#DDE8D3", ec=FR4, lw=1.2, zorder=0))
    if view in ("both", "bottom"):
        a = 0.55 if view == "both" else 1.0
        ax.add_patch(patch_of(gnd, fc=COPPER_DK, ec="#5c3410", lw=0.6, alpha=a, zorder=1, hatch="///" if view == "both" else None))
    if view in ("both", "top"):
        ax.add_patch(patch_of(top, fc=COPPER, ec="#6b3d10", lw=0.6, zorder=2))
    fx = getattr(p, "feed_x", 0.0)
    ax.add_patch(Rectangle((fx - p.W_f / 2, -L / 2 - 0.4), p.W_f, 0.8, fc="#d62828", ec="none", zorder=3))
    ax.set_aspect("equal")
    ax.set_xlim(-W / 2 - max(12, 0.22 * W), W / 2 + max(14, 0.3 * W))
    ax.set_ylim(-L / 2 - max(9, 0.15 * L), L / 2 + 6)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.grid(alpha=0.15)
    if not dims:
        return top, gnd
    arr = dict(arrowstyle="<->", color=INK, lw=0.9, shrinkA=0, shrinkB=0)
    lab = dict(fontsize=8, color=INK, ha="center", va="center",
               bbox=dict(boxstyle="round,pad=0.2", fc="white", ec="none", alpha=0.85))
    ax.annotate("", (-W / 2, -L / 2 - 5), (W / 2, -L / 2 - 5), arrowprops=arr)
    ax.text(0, -L / 2 - 5, f"W_sub = {W:g} mm", **lab)
    ax.annotate("", (-W / 2 - 5, -L / 2), (-W / 2 - 5, L / 2), arrowprops=arr)
    ax.text(-W / 2 - 5, 0, f"L_sub = {L:g} mm", rotation=90, **lab)
    if p.L_gnd > 0 and view != "top":
        ax.annotate("", (W / 2 + 4, -L / 2), (W / 2 + 4, -L / 2 + p.L_gnd), arrowprops=arr)
        ax.text(W / 2 + 8.5, -L / 2 + p.L_gnd / 2, f"L_gnd\n{p.L_gnd:.2f}", **lab)
    pt = dict(arrowstyle="->", color=ACCENT, lw=0.9)
    ax.annotate(f"feed W_f = {p.W_f:.2f}", (fx + p.W_f / 2, -L / 2 + 2), (W / 2 + 1, -L / 2 - 2.2), fontsize=8,
                color=ACCENT, arrowprops=pt, ha="left")
    ax.text(-W / 2 + 1, -L / 2 - 1.8, "port", color="#d62828", fontsize=7)
    if stage == 5:
        if view != "bottom":
            a = p.L_center / 2
            ax.annotate("", (-a, 0), (a, 0), arrowprops=dict(arr, color=MUTED, lw=0.7))
            ax.text(0, 1.3, f"L_center {p.L_center:.2f}", **dict(lab, fontsize=7))
            C = p.ring_centre_top
            ax.annotate(f"R_curve = {p.R_curve:.2f}", (C[0] + p.R_curve * 0.707, C[1] + p.R_curve * 0.707),
                        (W / 2 + 1, 25), fontsize=8, color=ACCENT, arrowprops=pt)
            X = kv.crossings(p)["top"]
            ax.annotate(f"coupling gap g = {p.g_couple:.2f}\n(8 cuts: crossings + open ends)", X, (W / 2 + 1, 15),
                        fontsize=8, color=ACCENT, arrowprops=pt)
            mid = kv.strands(p)["top_tail_a"].interpolate(0.5, normalized=True)
            ax.annotate(f"double band: W = {p.W_trace:.2f}, pitch s = {p.s_band:.2f}", (mid.x, mid.y),
                        (-W / 2 - 10, L / 2 + 2), fontsize=8, color=ACCENT, arrowprops=pt)
            ax.text(fx, -L / 2 + p.L_f / 2, f"L_f {p.L_f:.2f}", **dict(lab, fontsize=7))
        if view != "top":
            D = p.D_lobe + p.dgs_offset
            if p.L_gnd > 0:
                txt = f"DGS crescent under the partial ground\n(R_dgs {p.R_dgs:g}, W_slot {p.W_slot:g})"
                xy = (p.R_dgs * 0.5, -D - p.R_dgs * 0.866)
            else:
                txt = f"DGS: 4 crescents (R_dgs {p.R_dgs:g}, W_slot {p.W_slot:g})\n+ centre diamond L_dgs {p.L_dgs:g}"
                xy = (p.R_dgs * 0.5, -D - p.R_dgs * 0.866)
            ax.annotate(txt, xy, (-W / 2 - 2, -L / 2 - 8.3), fontsize=8, color="#2B6CB0",
                        arrowprops=dict(pt, color="#2B6CB0"), ha="left")
        return top, gnd
    if stage == 1:
        ax.annotate("", (0, 0), (p.patch_radius * 0.707, p.patch_radius * 0.707), arrowprops=arr)
        ax.text(p.patch_radius * 0.35, p.patch_radius * 0.35 + 1.5, f"r = {p.patch_radius:.2f}", **lab)
        ax.text(0, -p.patch_radius + p.inset + 1.5, f"inset {p.inset:g}", **lab)
        return top, gnd
    D = kg.lobe_centre_distance(p)
    a = p.L_center / 2
    if view != "bottom":
        ax.annotate("", (-a, 0), (a, 0), arrowprops=dict(arr, color=MUTED, lw=0.7))
        ax.text(0, 1.3, f"L_center {p.L_center:.2f}", **dict(lab, fontsize=7))
        ax.annotate("", (D, 0), (D + p.R_curve * 0.7071, p.R_curve * 0.7071), arrowprops=dict(arr, color=MUTED, lw=0.7))
        ax.annotate(f"R_curve = {p.R_curve:.2f}", (D + p.R_curve * 0.35, p.R_curve * 0.35), (W / 2 + 1, 9),
                    fontsize=8, color=ACCENT, arrowprops=pt)
        if stage >= 3:
            vx, vy = kg._vertex(p, 90)
            ax.annotate(f"coupling gap g = {p.g_couple:.2f}\n(4 crossings, over/under)", (vx + 0.4, vy - 0.4),
                        (W / 2 + 1, 17), fontsize=8, color=ACCENT, arrowprops=pt)
        ax.annotate(f"trace W = {p.W_trace:.2f}", (-D - p.R_curve, 0), (-W / 2 + 0.5, 15), fontsize=8,
                    color=ACCENT, arrowprops=pt)
    if stage == 4 and view != "top":
        xc = p.R_dgs * 0.66
        yo, yi = -(D + p.dgs_offset), -(D + p.dgs_offset - p.W_slot)
        yc = (yo - math.sqrt(max(p.R_dgs ** 2 - xc ** 2, 0)) + yi - math.sqrt(max(p.R_dgs ** 2 - xc ** 2, 0))) / 2
        ax.annotate(f"DGS crescent slot\n(R {p.R_dgs:g}, width {p.W_slot:g})", (xc, yc), (-W / 2 - 2, -L / 2 - 8.3),
                    fontsize=8, color="#2B6CB0", arrowprops=dict(pt, color="#2B6CB0"), ha="left")
    return top, gnd


# ----------------------------------------------------------------------------------------------- 3D model
def triangles(pg):
    try:
        tri = shapely.constrained_delaunay_triangles(pg)
        return [list(t.exterior.coords)[:3] for t in tri.geoms]
    except Exception:  # older shapely
        from shapely.ops import triangulate
        return [list(t.exterior.coords)[:3] for t in triangulate(pg) if pg.contains(t.centroid)]


def slab(geom, z0, z1):
    faces = []
    for pg in polys(geom):
        for t in triangles(pg):
            faces.append([(x, y, z1) for x, y in t])
            faces.append([(x, y, z0) for x, y in t])
        for ring in [pg.exterior] + list(pg.interiors):
            c = list(ring.coords)
            for (x1, y1), (x2, y2) in zip(c[:-1], c[1:]):
                faces.append([(x1, y1, z0), (x2, y2, z0), (x2, y2, z1), (x1, y1, z1)])
    return faces


def draw_3d(ax, p, stage, zs=4.0, show=("substrate", "top", "ground", "port")):
    from shapely.geometry import box
    top, gnd = cb.stage_geometry(p, stage)
    h = p.h_sub * zs
    cu = max(0.035 * zs, 0.12)
    ax.clear()
    ax.computed_zorder = False
    if "substrate" in show and "ground" in show:
        ax.add_collection3d(Poly3DCollection(slab(gnd.simplify(0.02), -cu, 0), facecolor=COPPER_DK,
                                             edgecolor="#5c3410", linewidth=0.2, alpha=0.95))
    if "substrate" in show:
        sub = box(-p.W_sub / 2, -p.L_sub / 2, p.W_sub / 2, p.L_sub / 2)
        ax.add_collection3d(Poly3DCollection(slab(sub, 0, h), facecolor=FR4, edgecolor="none", alpha=0.35))
    if "ground" in show and "substrate" not in show:
        ax.add_collection3d(Poly3DCollection(slab(gnd.simplify(0.02), -cu, 0), facecolor=COPPER_DK,
                                             edgecolor="#5c3410", linewidth=0.2, alpha=0.95))
    if "top" in show:
        ax.add_collection3d(Poly3DCollection(slab(top.simplify(0.02), h, h + cu), facecolor=COPPER,
                                             edgecolor="#8a4f14", linewidth=0.15, alpha=1.0))
    if "port" in show:
        y, fx = -p.L_sub / 2, getattr(p, "feed_x", 0.0)
        ax.add_collection3d(Poly3DCollection([[(fx - p.W_f / 2, y, 0), (fx + p.W_f / 2, y, 0), (fx + p.W_f / 2, y, h),
                                               (fx - p.W_f / 2, y, h)]], facecolor="#d62828", alpha=0.9))
    r = max(p.W_sub, p.L_sub) / 2
    ax.set_xlim(-r, r)
    ax.set_ylim(-r, r)
    ax.set_zlim(-r / 3, r / 3)
    ax.set_box_aspect((1, 1, 1 / 3), zoom=1.35)
    ax.set_xlabel("x (mm)")
    ax.set_ylabel("y (mm)")
    ax.set_zlabel(f"z (×{zs:g})")
    ax.grid(False)


# =============================================================================================== tabs
def ism_shade(ax, lab=True):
    ax.axvspan(ISM[0], ISM[1], color=SAFFRON, alpha=0.25, lw=0, label="2.4 GHz ISM band" if lab else None)


class OverviewTab(QtWidgets.QWidget):
    def __init__(self, model):
        super().__init__()
        self.model = model
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(heading("Kolam-Knot Coupled Resonator Antenna with Complementary Defected Ground Structure",
                              "2.4 GHz microstrip antenna for IoT (Wi-Fi 802.11b/g/n, Bluetooth LE, Zigbee) on FR-4 · "
                              "AI-assisted optimization · full-wave FDTD simulation (openEMS) · CST model generation"))
        f = first(F_V2, F_VERIFY, "final24/K24_v022_s11.csv")
        d = load_s11(f) if f else None
        m = ism_metrics(d["f"], d["s"]) if d else None
        ff = self.far_field()
        cards = QtWidgets.QHBoxLayout()
        if m:
            cards.addWidget(card("ISM band 2.400–2.4835 GHz", "Covered ✓" if m["covers"] else "Not covered",
                                 f"worst S11 in band {m['worst_ism_dB']:.1f} dB"))
            cards.addWidget(card("−10 dB band", f"{m['fL']:.3f}–{m['fH']:.3f} GHz",
                                 f"margin {1000 * (ISM[0] - m['fL']):.0f} / {1000 * (m['fH'] - ISM[1]):.0f} MHz"))
            cards.addWidget(card("Bandwidth", f"{m['bw_MHz']:.0f} MHz", f"{m['fbw_%']:.1f} % (ISM needs 83.5 MHz)"))
            cards.addWidget(card("Best match", f"{m['dip_dB']:.1f} dB", f"at {m['f_dip']:.3f} GHz"))
        if ff:
            mid = min(ff, key=lambda x: abs(x["f_GHz"] - 2.44))
            cards.addWidget(card("Realized gain", f"{mid['realized_gain_dBi']:.2f} dBi", f"at {mid['f_GHz']:g} GHz"))
            e = [x["rad_efficiency_%"] for x in ff]
            er = f"{min(e):.0f} %" if round(min(e)) == round(max(e)) else f"{min(e):.0f}–{max(e):.0f} %"
            cards.addWidget(card("Radiation efficiency", er, "across the ISM band"))
        p = make_params(5, V2FINAL)
        cards.addWidget(card("Board", f"{p.W_sub:.1f} × {p.L_sub:.1f} × {p.h_sub:g} mm", "FR-4, εr 4.4, tanδ 0.02"))
        lay.addLayout(cards)
        lay.addWidget(flow([("1. Design", "guide's V2 layout\nalpha loops + DGS"),
                            ("2. Simulate", "openEMS FDTD\nS11, Zin, far field"),
                            ("3. Explore", "sensitivity sweep\n10 dimensions"),
                            ("4. AI model", "PCA + GP surrogate\n(K24 study)"),
                            ("5. Optimize", "pattern search\n7 dimensions"),
                            ("6. Verify", "fine mesh, gain, 3D\npattern, tolerance"),
                            ("7. CST", "auto-generated V2\nmacro (.bas)")]))
        row = QtWidgets.QHBoxLayout()
        self.c1, self.c2 = Canvas(5, 4, False), Canvas(6, 4, False)
        row.addWidget(self.c1, 1)
        row.addWidget(self.c2, 1)
        lay.addLayout(row, 1)
        ax = self.c1.fig.add_subplot(111)
        draw_layout(ax, p, 5, "both", dims=False)
        ax.set_title("Final design V2 (guide layout): top copper + partial ground with DGS crescent (hatched)")
        ax2 = self.c2.fig.add_subplot(111)
        ism_shade(ax2)
        evo = [("Stage 1: circular patch (reference)", "sim/s1_ref_final_s11.csv"),
               ("V2 guide layout with full ground (guide panel b)", F_V2_FULL),
               (f"Previous design {FN}", F_VERIFY),
               ("Final V2 guide layout: partial ground + DGS, optimized", f)]
        for lab, path in evo:
            if path and os.path.exists(path):
                dd = load_s11(path)
                fin = lab.startswith("Final")
                ax2.plot(dd["f"], dd["s"], lw=2.4 if fin else 1.2, label=lab, color=ACCENT if fin else None,
                         alpha=1 if fin else 0.8)
        ax2.axhline(-10, color="k", ls="--", lw=0.7)
        ax2.set_xlim(1.8, 3.2)
        ax2.set_ylim(-45, 0)
        ax2.set_xlabel("Frequency (GHz)")
        ax2.set_ylabel("S11 (dB)")
        ax2.set_title("From the reference patch and the guide's drawing to the final V2 design")
        ax2.legend(fontsize=8, loc="lower left")

    @staticmethod
    def far_field():
        """Far-field table of the final V2 design (from design_v2.json), else K24."""
        ff = (V2D.get("verified") or {}).get("far_field")
        if ff:
            return [{**x, "rad_efficiency_%": x.get("rad_efficiency_%", x.get("rad_efficiency_pct"))} for x in ff]
        return OverviewTab.far_field_k24()

    @staticmethod
    def far_field_k24():
        for r in parse_results("final24/results.jsonl")[::-1]:
            if r.get("run") == f"{FN}_verify" and r.get("far_field"):
                return r["far_field"]
        return None


class DesignTab(QtWidgets.QWidget):
    def __init__(self, model):
        super().__init__()
        self.model = model
        lay = QtWidgets.QHBoxLayout(self)
        left = QtWidgets.QWidget()
        left.setFixedWidth(330)
        ll = QtWidgets.QVBoxLayout(left)
        ll.addWidget(heading("Antenna design", "Pick a design stage or edit any dimension (mm); the layout, 3D "
                                               "model, CST model and simulation input all follow."))
        self.preset = QtWidgets.QComboBox()
        self.preset.addItems(list(PRESETS))
        self.preset.currentTextChanged.connect(self.load_preset)
        ll.addWidget(self.preset)
        self.view = QtWidgets.QComboBox()
        self.view.addItems(["Top copper + ground (overlay)", "Top layer (radiator)", "Bottom layer (ground + DGS)"])
        self.view.currentIndexChanged.connect(self.redraw)
        self.dims = QtWidgets.QCheckBox("Show dimensions")
        self.dims.setChecked(True)
        self.dims.toggled.connect(self.redraw)
        h = QtWidgets.QHBoxLayout()
        h.addWidget(self.view, 1)
        h.addWidget(self.dims)
        ll.addLayout(h)
        form = QtWidgets.QFormLayout()
        self.spins = {}
        for name, label, lo, hi, st in PARAM_INFO:
            s = QtWidgets.QDoubleSpinBox()
            s.setRange(lo, hi)
            s.setSingleStep(st)
            s.setDecimals(3)
            s.setValue(getattr(model.p, name, 0.0))
            s.setEnabled(hasattr(model.p, name))
            s.valueChanged.connect(lambda v, n=name: self.edit(n, v))
            self.spins[name] = s
            form.addRow(label, s)
        box = QtWidgets.QWidget()
        box.setLayout(form)
        sc = QtWidgets.QScrollArea()
        sc.setWidget(box)
        sc.setWidgetResizable(True)
        ll.addWidget(sc, 1)
        b = QtWidgets.QPushButton("Export DXF layout…")
        b.clicked.connect(self.export_dxf)
        ll.addWidget(b)
        self.info = QtWidgets.QLabel()
        self.info.setWordWrap(True)
        self.info.setObjectName("info")
        ll.addWidget(self.info)
        lay.addWidget(left)
        self.c = Canvas(7, 7)
        lay.addWidget(self.c, 1)
        self.ax = self.c.fig.add_subplot(111)
        self._busy = False
        model.changed.connect(self.sync)
        self.redraw()

    def load_preset(self, name):
        stage, ov = PRESETS[name]
        p = make_params(stage, ov)
        self.model.p = p
        self.model.preset = name
        self.model.set(stage)

    def edit(self, name, v):
        if not self._busy:
            self.model.set(**{name: v})

    def sync(self):
        self._busy = True
        for n, s in self.spins.items():
            s.setEnabled(hasattr(self.model.p, n))
            if hasattr(self.model.p, n):
                s.setValue(getattr(self.model.p, n))
        self._busy = False
        self.redraw()

    def redraw(self):
        v = ["both", "top", "bottom"][self.view.currentIndex()]
        p, st = self.model.p, self.model.stage
        try:
            top, gnd = draw_layout(self.ax, p, st, v, self.dims.isChecked())
        except Exception as e:  # noqa: BLE001
            self.info.setText(f"<span style='color:{ACCENT}'>Geometry error: {e}</span>")
            self.c.draw()
            return
        self.ax.set_title(f"{cb.STAGE_NAMES[st]}" + (f"  ·  partial ground {p.L_gnd:.2f} mm" if p.L_gnd > 0 and st in (4, 5)
                                                   else ("  ·  full ground" if st in (4, 5) else "")))
        self.c.draw()
        fx = getattr(p, "feed_x", 0.0)
        rad = top.difference(kg.box(fx - p.W_f / 2, -p.L_sub / 2, fx + p.W_f / 2, top.bounds[1] + 0.6)) if st > 1 else top
        x0, y0, x1, y1 = rad.bounds
        msgs = kv.check(p) if st == 5 else kg.check(p, top)
        n = len(polys(top))
        txt = (f"<b>Radiator extent</b> {x1 - x0:.1f} × {y1 - y0:.1f} mm<br><b>Copper area</b> top {top.area:.1f} mm², "
               f"ground {gnd.area:.0f} mm²<br><b>Copper pieces on top</b> {n}"
               + (" (driven half, parasitic half, 2 centre links)" if st in (3, 4) and n == 4 else "")
               + (" (4 alpha loops + 4 woven strand pieces)" if st == 5 and n == 8 else "")
               + "<br>" + "<br>".join(f"<span style='color:{ACCENT if m.startswith(('FAIL', 'WARN')) else '#2F855A'}'>{m}</span>"
                                      for m in msgs))
        self.info.setText(txt)

    def export_dxf(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "Export DXF", str(HERE / "kolam_layout.dxf"), "DXF (*.dxf)")
        if path:
            top, gnd = self.model.geometry()
            kg.export_dxf(path, self.model.p, top, gnd)
            QtWidgets.QMessageBox.information(self, "DXF", f"Saved {path}\nLayers: SUBSTRATE, TOP_COPPER, GROUND")


class Model3DTab(QtWidgets.QWidget):
    def __init__(self, model):
        super().__init__()
        self.model = model
        lay = QtWidgets.QVBoxLayout(self)
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(heading("3D model", "Drag to rotate · right-drag to zoom. Copper is PEC, substrate FR-4. "
                                          "Height is exaggerated for visibility."))
        bar.addStretch(1)
        self.checks = {}
        for k, lab in (("substrate", "Substrate"), ("top", "Radiator"), ("ground", "Ground + DGS"), ("port", "Port")):
            c = QtWidgets.QCheckBox(lab)
            c.setChecked(True)
            c.toggled.connect(self.redraw)
            self.checks[k] = c
            bar.addWidget(c)
        bar.addWidget(QtWidgets.QLabel("  Height ×"))
        self.zs = QtWidgets.QSpinBox()
        self.zs.setRange(1, 8)
        self.zs.setValue(4)
        self.zs.valueChanged.connect(self.redraw)
        bar.addWidget(self.zs)
        for name, el, az in (("Isometric", 28, -60), ("Top", 90, -90), ("Bottom", -90, -90), ("Side", 0, -90)):
            b = QtWidgets.QPushButton(name)
            b.clicked.connect(lambda _=0, e=el, a=az: self.view(e, a))
            bar.addWidget(b)
        lay.addLayout(bar)
        self.c = Canvas(8, 6)
        self.ax = self.c.fig.add_subplot(111, projection="3d")
        lay.addWidget(self.c, 1)
        self.dirty = True
        model.changed.connect(self.mark)
        self.ax.view_init(28, -60)

    def mark(self):
        self.dirty = True
        if self.isVisible():
            self.redraw()

    def showEvent(self, e):
        if self.dirty:
            self.redraw()
        super().showEvent(e)

    def view(self, el, az):
        self.ax.view_init(el, az)
        self.c.draw()

    def redraw(self):
        el, az = self.ax.elev, self.ax.azim
        show = tuple(k for k, c in self.checks.items() if c.isChecked())
        draw_3d(self.ax, self.model.p, self.model.stage, self.zs.value(), show)
        self.ax.view_init(el, az)
        self.ax.set_title(cb.STAGE_NAMES[self.model.stage])
        self.c.draw()
        self.dirty = False


class SParamTab(QtWidgets.QWidget):
    def __init__(self, model):
        super().__init__()
        self.model = model
        lay = QtWidgets.QHBoxLayout(self)
        left = QtWidgets.QWidget()
        left.setFixedWidth(330)
        ll = QtWidgets.QVBoxLayout(left)
        ll.addWidget(heading("Simulated designs", "Tick designs to compare. All results are full-wave "
                                                   "simulations; CST results appear once imported."))
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.itemChanged.connect(lambda *_: self.redraw())
        ll.addWidget(self.tree, 1)
        self.kind = QtWidgets.QComboBox()
        self.kind.addItems(["S11 (dB)", "Return loss (dB)", "VSWR", "Input impedance Zin (Ω)", "Smith chart"])
        self.kind.currentIndexChanged.connect(self.redraw)
        ll.addWidget(self.kind)
        lay.addWidget(left)
        right = QtWidgets.QVBoxLayout()
        self.c = Canvas(8, 5)
        right.addWidget(self.c, 3)
        self.table = QtWidgets.QTableWidget(0, 7)
        self.table.setHorizontalHeaderLabels(["Design", "−10 dB band (GHz)", "Bandwidth (MHz / %)", "Worst S11 in ISM (dB)",
                                              "Min S11 (dB)", "at (GHz)", "ISM covered"])
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        self.table.horizontalHeader().setSectionResizeMode(0, QtWidgets.QHeaderView.ResizeToContents)
        right.addWidget(self.table, 1)
        lay.addLayout(right, 1)
        self.groups = {}
        self.cache = {}
        self.tree.blockSignals(True)
        for g, lab, p in discover():
            self._add(g, lab, p, check=(g == "Final design"))
        self.tree.blockSignals(False)
        model.dataset_added.connect(self.add_live)
        self.redraw()

    def _add(self, group, label, path, check=False):
        if group not in self.groups:
            gi = QtWidgets.QTreeWidgetItem([group])
            gi.setFlags(gi.flags() | QtCore.Qt.ItemIsAutoTristate | QtCore.Qt.ItemIsUserCheckable)
            gi.setCheckState(0, QtCore.Qt.Unchecked)
            self.tree.addTopLevelItem(gi)
            gi.setExpanded(group in ("Final design", "Design evolution (full ground)", "CST results"))
            self.groups[group] = gi
        it = QtWidgets.QTreeWidgetItem([label])
        it.setData(0, QtCore.Qt.UserRole, path)
        it.setFlags(it.flags() | QtCore.Qt.ItemIsUserCheckable)
        it.setCheckState(0, QtCore.Qt.Checked if check else QtCore.Qt.Unchecked)
        self.groups[group].addChild(it)
        return it

    def add_live(self, group, label, path):
        self.cache.pop(path, None)
        for i in range(self.groups.get(group, QtWidgets.QTreeWidgetItem()).childCount()):
            if self.groups[group].child(i).data(0, QtCore.Qt.UserRole) == path:
                self.groups[group].child(i).setCheckState(0, QtCore.Qt.Checked)
                return self.redraw()
        it = self._add(group, label, path, check=True)
        self.groups[group].setExpanded(True)
        self.redraw()
        return it

    def selected(self):
        out = []
        it = QtWidgets.QTreeWidgetItemIterator(self.tree)
        while it.value():
            i = it.value()
            path = i.data(0, QtCore.Qt.UserRole)
            if path and i.checkState(0) == QtCore.Qt.Checked:
                out.append((i.text(0), path))
            it += 1
        return out

    def get(self, path):
        if path not in self.cache:
            if path.endswith(".txt") or "cst" in path.lower():
                f, s = cb.read_s11_export(path)
                self.cache[path] = {"f": f, "s": s, "z": None}
            else:
                self.cache[path] = load_s11(path)
        return self.cache[path]

    def redraw(self):
        k = self.kind.currentIndex()
        self.c.fig.clear()
        sel = self.selected()
        ax = self.c.fig.add_subplot(111)
        if k == 4:
            smith_grid(ax)
        self.table.setRowCount(0)
        for n, (lab, path) in enumerate(sel):
            try:
                d = self.get(path)
            except Exception as e:  # noqa: BLE001
                print("cannot read", path, e)
                continue
            f, s = d["f"], d["s"]
            lw = 2.4 if lab.startswith("V2 guide layout final") else 1.3
            if k == 0:
                ax.plot(f, s, lw=lw, label=lab)
            elif k == 1:
                ax.plot(f, -s, lw=lw, label=lab)
            elif k == 2:
                ax.plot(f, vswr(s), lw=lw, label=lab)
            elif k == 3 and d["z"] is not None:
                l1, = ax.plot(f, d["z"].real, lw=lw, label=f"{lab}: Re")
                ax.plot(f, d["z"].imag, lw=1, ls="--", color=l1.get_color(), label=f"{lab}: Im")
            elif k == 4 and d["z"] is not None:
                g = (d["z"] - 50) / (d["z"] + 50)
                ax.plot(g.real, g.imag, lw=1.3, label=lab)
                m = metrics(f, s)
                if m["fL"]:
                    sel_b = (f >= m["fL"]) & (f <= m["fH"])
                    ax.plot(g.real[sel_b], g.imag[sel_b], lw=3, alpha=0.35, color=ax.lines[-1].get_color())
            mi = ism_metrics(f, s)
            r = self.table.rowCount()
            self.table.insertRow(r)
            vals = [lab, f"{mi['fL']:.3f}–{mi['fH']:.3f}" if mi["fL"] else "none at 2.4 GHz",
                    f"{mi['bw_MHz']:.0f} / {mi['fbw_%']:.1f} %" if mi["fL"] else "–", f"{mi['worst_ism_dB']:.1f}",
                    f"{mi['dip_dB']:.1f}", f"{mi['f_dip']:.3f}", "yes" if mi["covers"] else "no"]
            for c, v in enumerate(vals):
                self.table.setItem(r, c, QtWidgets.QTableWidgetItem(v))
        if k in (0, 1, 2, 3):
            ism_shade(ax)
        if k in (0, 1):
            ax.axhline(-10 if k == 0 else 10, color="k", ls="--", lw=0.7)
            ax.set_ylabel("S11 (dB)" if k == 0 else "Return loss (dB)")
            if k == 1:
                ax.set_ylim(bottom=0)
        elif k == 2:
            ax.axhline(2, color="k", ls="--", lw=0.7)
            ax.set_ylim(1, 10)
            ax.set_ylabel("VSWR (2:1 limit dashed)")
        elif k == 3:
            ax.axhline(50, color="k", ls=":", lw=0.7)
            ax.set_ylim(-150, 250)
            ax.set_ylabel("Zin (Ω): solid real, dashed imaginary")
        if k != 4:
            ax.set_xlabel("Frequency (GHz)")
        ax.set_title(["Reflection coefficient S11", "Return loss", "Voltage standing wave ratio",
                      "Input impedance", "Smith chart (50 Ω); thick = −10 dB band"][k])
        if sel:
            ax.legend(fontsize=7, loc="best")
        self.c.draw()


def smith_grid(ax):
    t = np.linspace(0, 2 * np.pi, 400)
    ax.plot(np.cos(t), np.sin(t), color="#555", lw=1)
    clip = Circle((0, 0), 1, transform=ax.transData)
    for r in (0.2, 0.5, 1, 2, 5):
        c = Circle((r / (1 + r), 0), 1 / (1 + r), fill=False, color="#bbb", lw=0.6)
        ax.add_patch(c)
        ax.text(r / (1 + r) - 1 / (1 + r) + 0.01, 0.02, f"{r:g}", fontsize=6, color="#888")
    for x in (0.2, 0.5, 1, 2, 5):
        for sgn in (1, -1):
            c = Circle((1, sgn / x), 1 / x, fill=False, color="#bbb", lw=0.6)
            ax.add_patch(c)
            c.set_clip_path(clip)
    ax.axhline(0, color="#bbb", lw=0.6)
    ax.plot([0], [0], "k+", ms=8)
    ax.set_aspect("equal")
    ax.set_xlim(-1.1, 1.1)
    ax.set_ylim(-1.1, 1.1)
    ax.grid(False)
    ax.set_xticks([])
    ax.set_yticks([])


class RadiationTab(QtWidgets.QWidget):
    def __init__(self, model):
        super().__init__()
        self.model = model
        lay = QtWidgets.QVBoxLayout(self)
        bar = QtWidgets.QHBoxLayout()
        bar.addWidget(heading("Radiation (final design V2, guide layout)", "θ = 0° is broadside (+z, normal to the board). "
                                                               "φ = 0°: xz plane; φ = 90°: yz plane (contains the feed)."))
        bar.addStretch(1)
        bar.addWidget(QtWidgets.QLabel("Frequency"))
        self.freq = QtWidgets.QComboBox()
        bar.addWidget(self.freq)
        bar.addWidget(QtWidgets.QLabel("Quantity"))
        self.qty = QtWidgets.QComboBox()
        self.qty.addItems(["Realized gain (dBi)", "Directivity (dBi)"])
        bar.addWidget(self.qty)
        lay.addLayout(bar)
        row = QtWidgets.QHBoxLayout()
        self.c2 = Canvas(5, 5)
        self.c3 = Canvas(6, 5)
        row.addWidget(self.c2, 1)
        row.addWidget(self.c3, 1)
        lay.addLayout(row, 3)
        self.table = QtWidgets.QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(["Frequency (GHz)", "Directivity (dBi)", "Radiation efficiency (%)",
                                              "Gain (dBi)", "Realized gain (dBi)"])
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        self.table.setMaximumHeight(130)
        lay.addWidget(self.table)
        self.note = QtWidgets.QLabel()
        self.note.setWordWrap(True)
        lay.addWidget(self.note)
        self.load()
        self.freq.currentIndexChanged.connect(self.redraw)
        self.qty.currentIndexChanged.connect(self.redraw)
        self.redraw()

    def load(self):
        pc = first("final_v2/V2G_verify_patterns.csv", f"final24/{FN}_verify_patterns.csv")
        self.cuts = np.loadtxt(pc, delimiter=",", skiprows=1) if pc else None
        n3 = first("final_v2/V2G_verify_pattern3d.npz", f"final24/{FN}_verify_pattern3d.npz")
        self.p3 = dict(np.load(n3)) if n3 else None
        self.ff = OverviewTab.far_field() or []
        fs = sorted(set(np.round(self.cuts[:, 0], 3))) if self.cuts is not None else []
        self.freq.addItems([f"{f:g} GHz" for f in fs])
        self.fs = fs
        self.table.setRowCount(len(self.ff))
        for r, x in enumerate(self.ff):
            for c, k in enumerate(["f_GHz", "directivity_dBi", "rad_efficiency_%", "gain_dBi", "realized_gain_dBi"]):
                self.table.setItem(r, c, QtWidgets.QTableWidgetItem(f"{x[k]:g}"))
        self.note.setText("" if self.p3 is not None else
                          "<i>The full 3D pattern file (final_v2/V2G_verify_pattern3d.npz) was not found. Run "
                          "<b>python run_project.py v2</b> once to create it; 2D cuts are shown meanwhile.</i>")

    def offset(self, i):
        if self.qty.currentIndex() == 1 or i >= len(self.ff):
            return 0.0
        return self.ff[i]["realized_gain_dBi"] - self.ff[i]["directivity_dBi"]

    def redraw(self):
        i = self.freq.currentIndex()
        if self.cuts is None or i < 0:
            return
        f0 = self.fs[i]
        off = self.offset(i)
        qn = self.qty.currentText()
        self.c2.fig.clear()
        ax = self.c2.fig.add_subplot(111, projection="polar")
        sel = np.isclose(self.cuts[:, 0], f0)
        floor = -25
        for ph, lab in ((0, "φ = 0° (xz, E-plane)"), (90, "φ = 90° (yz, H-plane)")):
            d = self.cuts[sel & np.isclose(self.cuts[:, 1], ph)]
            ax.plot(np.radians(d[:, 2]), np.clip(d[:, 3] + off, floor, None), lw=1.6, label=lab)
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_rlim(floor, max(8, np.nanmax(self.cuts[sel, 3]) + off + 1))
        ax.set_title(f"{qn} at {f0:g} GHz", pad=14)
        ax.legend(fontsize=7, loc="lower center", bbox_to_anchor=(0.5, -0.18), ncol=2)
        self.c2.draw()
        self.c3.fig.clear()
        ax3 = self.c3.fig.add_subplot(111, projection="3d")
        if self.p3 is not None:
            k = int(np.argmin(np.abs(self.p3["f_GHz"] - f0)))
            th, ph = np.radians(self.p3["theta_deg"]), np.radians(self.p3["phi_deg"])
            Dd = self.p3["directivity_dBi"][k] + off  # (theta, phi)
            rng = 30.0
            r = np.clip(Dd - (Dd.max() - rng), 0, None) / rng
            T, P = np.meshgrid(th, ph, indexing="ij")
            X, Y, Z = r * np.sin(T) * np.cos(P), r * np.sin(T) * np.sin(P), r * np.cos(T)
            cmap = matplotlib.colormaps["jet"]
            norm = matplotlib.colors.Normalize(Dd.max() - rng, Dd.max())
            ax3.plot_surface(X, Y, Z, facecolors=cmap(norm(Dd)), rstride=1, cstride=1, linewidth=0,
                             antialiased=False, shade=False, alpha=0.9)
            # antenna footprint at the centre, scaled to the plot
            p = make_params(5, V2FINAL)
            top, _ = cb.stage_geometry(p, 5)
            s = 0.35 / (p.W_sub / 2)
            ax3.add_collection3d(Poly3DCollection([[(-0.35, -0.35, 0), (0.35, -0.35, 0), (0.35, 0.35, 0), (-0.35, 0.35, 0)]],
                                                  facecolor=FR4, alpha=0.5))
            for pg in polys(top.simplify(0.05)):
                xy = np.array(pg.exterior.coords) * s
                ax3.plot(xy[:, 0], xy[:, 1], 0.001, color=COPPER_DK, lw=0.8)
            sm = matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap)
            self.c3.fig.colorbar(sm, ax=ax3, shrink=0.6, pad=0.08, label=qn)
            ax3.set_title(f"3D pattern at {f0:g} GHz (max {Dd.max():.1f} dBi, {rng:.0f} dB range)")
            for a in "xyz":
                getattr(ax3, f"set_{a}lim")(-1, 1)
            ax3.set_box_aspect((1, 1, 1))
            ax3.set_xlabel("x")
            ax3.set_ylabel("y")
            ax3.set_zlabel("z")
            ax3.view_init(22, -55)
        else:
            ax3.text2D(0.5, 0.5, "3D pattern not computed yet", ha="center", transform=ax3.transAxes)
        self.c3.draw()


class AITab(QtWidgets.QWidget):
    GROUPS = (("d", "Global DOE (Latin hypercube)", "o", "#8a94a6"), ("r", "Global AI infill", "s", "#2B6CB0"),
              ("t", "Trust-region DOE", "^", "#2F855A"), ("L", "Trust-region AI infill", "D", ACCENT))

    def __init__(self, model, main):
        super().__init__()
        self.model, self.main = model, main
        self.sur = None
        import opt24 as O
        import opt24_local as OL
        self.O, self.OL = O, OL
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(heading("AI-assisted optimization for the 2.4 GHz ISM band: what we trained and how it works"))
        lay.addWidget(flow([("Input", "7 dimensions: loops,\ncentre, trace, feed,\ngap, board, ground"),
                            ("Global search", "28-design Latin\nhypercube, boards\n44–75 mm"),
                            ("Finding", "several resonance\nfamilies: a global\nmodel is unreliable"),
                            ("Trust region", "zoom in on designs\nthat reach 2.4 GHz;\n10 local designs"),
                            ("Model", "S11 1.8–3.2 GHz →\nPCA (6) → 6 Gaussian\nprocesses"),
                            ("Optimizer", "NSGA-II: worst S11\nin 2.38–2.505 GHz\nvs board size"),
                            ("Output", "12 infill designs →\nL2_3 → fine-mesh\ncentring → " + FN)]))
        row = QtWidgets.QHBoxLayout()
        left = QtWidgets.QWidget()
        left.setFixedWidth(340)
        ll = QtWidgets.QVBoxLayout(left)
        self.train_btn = QtWidgets.QPushButton("1 ▸ Train the AI model (trust region)")
        self.train_btn.clicked.connect(self.train)
        ll.addWidget(self.train_btn)
        self.status = QtWidgets.QLabel(self.stored_cv())
        self.status.setWordWrap(True)
        self.status.setObjectName("info")
        ll.addWidget(self.status)
        ll.addWidget(QtWidgets.QLabel("<b>2 ▸ Try a design (live AI prediction)</b>"))
        self.bounds = OL.LOCAL
        self.sliders = {}
        form = QtWidgets.QFormLayout()
        self.start = self.x_of("L2_3")
        for n, v0 in zip(O.NAMES, self.start):
            lo, hi = self.bounds[n]
            sl = QtWidgets.QSlider(QtCore.Qt.Horizontal)
            sl.setRange(0, 1000)
            sl.setValue(int(np.clip((v0 - lo) / (hi - lo), 0, 1) * 1000))
            lab = QtWidgets.QLabel()
            sl.valueChanged.connect(self.predict)
            self.sliders[n] = (sl, lab)
            w = QtWidgets.QWidget()
            h = QtWidgets.QHBoxLayout(w)
            h.setContentsMargins(0, 0, 0, 0)
            h.addWidget(sl, 1)
            h.addWidget(lab)
            form.addRow(n, w)
        ll.addLayout(form)
        b = QtWidgets.QPushButton("Reset to L2_3 (the optimizer's pick)")
        b.clicked.connect(self.reset)
        ll.addWidget(b)
        self.nsga_btn = QtWidgets.QPushButton("3 ▸ Run NSGA-II on the AI model")
        self.nsga_btn.clicked.connect(self.nsga)
        ll.addWidget(self.nsga_btn)
        b2 = QtWidgets.QPushButton("Send this design to Design / Simulation Lab")
        b2.clicked.connect(self.send)
        ll.addWidget(b2)
        self.pred = QtWidgets.QLabel()
        self.pred.setWordWrap(True)
        self.pred.setObjectName("info")
        ll.addWidget(self.pred)
        ll.addStretch(1)
        row.addWidget(left)
        self.c1 = Canvas(5, 4)
        self.c2 = Canvas(6, 4)
        row.addWidget(self.c1, 1)
        row.addWidget(self.c2, 1)
        lay.addLayout(row, 1)
        self.front = None
        self.load_data()
        self.predict()

    def x_of(self, i):
        for r in self.O.rows():
            if r["id"] == i:
                return np.array([float(r[k]) for k in self.O.NAMES])
        return (self.OL.LLO + self.OL.LHI) / 2

    def stored_cv(self):
        try:
            a = json.load(open("opt24/summary.json"))
            g, l = a["global_near_target"], a["local_near_target"]
            return (f"<b>Validation</b> (leave-one-out, worst S11 in 2.38–2.505 GHz, designs near the target): global "
                    f"model median error {g['median_dB']:.1f} dB (max {g['max_dB']:.1f}); trust-region model "
                    f"{l['median_dB']:.1f} dB (max {l['max_dB']:.1f}). The model guides the search; every proposed "
                    f"design was re-simulated before it was accepted ({a['n_simulated']} full-wave simulations).")
        except Exception:  # noqa: BLE001
            return "Train the model to see it work."

    def load_data(self):
        O = self.O
        self.X, self.Y, self.ids = O.dataset()
        self.worst = np.array([O.metrics(i)["worst_margin_dB"] for i in self.ids])
        self.board = np.array([O.board(x) for x in self.X])
        self.draw_space()

    def draw_space(self):
        self.c1.fig.clear()
        ax = self.c1.fig.add_subplot(111)
        for pre, lab, mk, col in self.GROUPS:
            m = np.array([i.startswith(pre) for i in self.ids])
            if m.any():
                ax.scatter(self.board[m], self.worst[m], s=34, marker=mk, c=col, label=lab, alpha=0.9)
        if "L2_3" in self.ids:
            k = self.ids.index("L2_3")
            ax.scatter([self.board[k]], [self.worst[k]], s=280, marker="*", c=SAFFRON, ec="k", zorder=5,
                       label="L2_3 (selected)")
        v = first("final24/K24_v022_s11.csv")
        if v:
            dd = load_s11(v)
            sel = (dd["f"] >= self.O.T_LO) & (dd["f"] <= self.O.T_HI)
            ax.scatter([FINAL["W_sub"]], [dd["s"][sel].max()], s=200, marker="P", c=INK, zorder=6,
                       label=f"{FN} (final, fine mesh)")
        if self.front is not None:
            o = np.argsort(self.front[:, 1])
            ax.plot(self.front[o, 1], self.front[o, 0], "-", color=SAFFRON, lw=2, label="NSGA-II front (AI-predicted)")
        ax.axhline(-10, color="k", ls="--", lw=0.7)
        ax.set_xlabel("Board size (mm)  → smaller is better")
        ax.set_ylabel("Worst S11 in 2.38–2.505 GHz (dB) → lower is better")
        ax.set_title(f"All {len(self.ids)} simulated designs")
        ax.legend(fontsize=7, loc="lower left")
        self.c1.draw()

    def x(self):
        out = []
        for n in self.O.NAMES:
            lo, hi = self.bounds[n]
            sl, lab = self.sliders[n]
            v = lo + (hi - lo) * sl.value() / 1000
            lab.setText(f"{v:.3f}")
            out.append(v)
        return np.array(out)

    def reset(self):
        for n, v0 in zip(self.O.NAMES, self.start):
            lo, hi = self.bounds[n]
            self.sliders[n][0].setValue(int(round(np.clip((v0 - lo) / (hi - lo), 0, 1) * 1000)))

    def train(self):
        self.train_btn.setEnabled(False)
        self.train_btn.setText("Training… (PCA + 6 Gaussian processes)")

        def job():
            import time
            t = time.time()
            self.OL.use_local_bounds()
            X, Y, ids = self.OL.local_set()
            m = self.O.Surrogate().fit(X, Y)
            return m, time.time() - t, len(X)
        self.w = Worker(job)
        self.w.done.connect(self.trained)
        self.w.failed.connect(lambda e: QtWidgets.QMessageBox.warning(self, "Training failed", e))
        self.w.start()

    def trained(self, res):
        self.sur, dt, n = res
        ev = self.sur.pca.explained_variance_ratio_.sum() * 100
        self.train_btn.setText(f"✓ Trained on {n} trust-region simulations in {dt:.1f} s")
        self.status.setText(self.stored_cv() + f"<br><b>This training</b>: PCA keeps {ev:.1f} % of the S11 variance "
                            f"in {self.sur.pca.n_components_} components; one Gaussian process per component.")
        self.predict()

    def predict(self):
        O = self.O
        x = self.x()
        self.c2.fig.clear()
        ax = self.c2.fig.add_subplot(111)
        ism_shade(ax)
        dn = np.linalg.norm((self.X - x) / (self.OL.LHI - self.OL.LLO), axis=1)
        k = int(np.argmin(dn))
        ax.plot(O.FG, self.Y[k], color="#8a94a6", lw=1.2, label=f"nearest simulated: {self.ids[k]} (openEMS)")
        txt = f"Nearest simulated design: <b>{self.ids[k]}</b> (distance {dn[k]:.2f}). Board {O.board(x):.1f} mm."
        if self.sur is not None:
            y = self.sur.predict(x)[0]
            ax.plot(O.FG, y, color=ACCENT, lw=2.2, label="AI prediction (surrogate)")
            mi = ism_metrics(O.FG, y)
            txt = (f"<b>Predicted</b>: worst S11 in the ISM band {mi['worst_ism_dB']:.1f} dB "
                   f"({'covers' if mi['covers'] else 'does not cover'} 2.400–2.4835 GHz)"
                   + (f", band {mi['fL']:.3f}–{mi['fH']:.3f} GHz" if mi["fL"] else "") + "<br>" + txt)
        else:
            txt = "Train the model (button 1) to see live predictions.<br>" + txt
        ax.axhline(-10, color="k", ls="--", lw=0.7)
        ax.set_ylim(-35, 0)
        ax.set_xlim(1.8, 3.2)
        ax.set_xlabel("Frequency (GHz)")
        ax.set_ylabel("S11 (dB)")
        ax.set_title("AI prediction vs full-wave simulation (optimization mesh 0.5 mm)")
        ax.legend(fontsize=7, loc="lower left")
        self.c2.draw()
        self.pred.setText(txt)

    def nsga(self):
        if self.sur is None:
            QtWidgets.QMessageBox.information(self, "NSGA-II", "Train the AI model first (button 1).")
            return
        self.nsga_btn.setEnabled(False)
        self.nsga_btn.setText("NSGA-II running (80 × 100 evaluations on the model)…")

        def job():
            self.OL.use_local_bounds()
            return self.O.pareto(self.sur, seed=7)
        self.w2 = Worker(job)
        self.w2.done.connect(self.nsga_done)
        self.w2.failed.connect(lambda e: QtWidgets.QMessageBox.warning(self, "NSGA-II failed", e))
        self.w2.start()

    def nsga_done(self, res):
        X, F = res
        self.front = F
        self.nsga_btn.setEnabled(True)
        self.nsga_btn.setText(f"✓ NSGA-II: {len(F)} predicted Pareto designs (run again)")
        self.draw_space()

    def send(self):
        d = self.O.derive(self.x())
        self.model.set(4, **d)
        self.main.tabs.setCurrentWidget(self.main.lab)


class MechTab(QtWidgets.QWidget):
    def __init__(self, model):
        super().__init__()
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(heading("How the antenna works", "Left: simulated surface current on the radiator (openEMS "
                                                       "current dump). Right: equivalent circuit fitted to the "
                                                       "full-wave input impedance."))
        row = QtWidgets.QHBoxLayout()
        left = QtWidgets.QVBoxLayout()
        sc = QtWidgets.QScrollArea()
        imgs = QtWidgets.QWidget()
        il = QtWidgets.QVBoxLayout(imgs)
        il.addWidget(image_label(f"mech24/{FN}_surface_currents.png", 720))
        sc.setWidget(imgs)
        sc.setStyleSheet("background: white;")
        sc.setWidgetResizable(True)
        left.addWidget(sc, 2)
        self.cb = Canvas(5, 3, False)
        left.addWidget(self.cb, 1)
        row.addLayout(left, 1)
        right = QtWidgets.QVBoxLayout()
        self.ce = Canvas(6, 4)
        right.addWidget(self.ce, 2)
        self.table = QtWidgets.QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(["Element", "f_res (GHz)", "R (Ω)", "L (nH)", "C (pF)"])
        self.table.horizontalHeader().setSectionResizeMode(QtWidgets.QHeaderView.Stretch)
        right.addWidget(self.table, 1)
        row.addLayout(right, 1)
        lay.addLayout(row, 1)
        self.shares()
        self.circuit()

    def shares(self):
        try:
            d = json.load(open("mech24/current_shares.json"))
        except Exception:  # noqa: BLE001
            return
        ax = self.cb.fig.add_subplot(111)
        fs = list(d)
        keys = list(d[fs[0]])
        bottom = np.zeros(len(fs))
        for i, k in enumerate(keys):
            v = np.array([d[f][k] for f in fs])
            ax.bar(fs, v, bottom=bottom, label=k, color=[ACCENT, "#2B6CB0", SAFFRON, "#2F855A"][i % 4])
            for j, vv in enumerate(v):
                if vv > 8:
                    ax.text(j, bottom[j] + vv / 2, f"{vv:.0f}%", ha="center", va="center", color="white", fontsize=8)
            bottom += v
        ax.set_ylabel("share of surface current (%)")
        par = [v for f_ in d.values() for k, v in f_.items() if k.startswith("parasitic")]
        rng = f"{min(par):.0f}" if par and round(min(par)) == round(max(par)) else (f"{min(par):.0f}–{max(par):.0f}" if par else "")
        ax.set_title(f"The coupling gaps carry {rng} % of the current into the parasitic half"
                     if par else "Share of surface current per copper section")
        ax.legend(fontsize=7, loc="upper left", bbox_to_anchor=(1, 1))
        self.cb.draw()

    def circuit(self):
        try:
            e = json.load(open("mech24/equivalent_circuit.json"))
        except Exception:  # noqa: BLE001
            return
        path = first(F_VERIFY)
        d = load_s11(path)
        f = d["f"]
        w = 2 * np.pi * f * 1e9
        Z = e["R0_ohm"] + 1j * w * e["L0_nH"] * 1e-9 + 1 / (1j * w * e["C0_pF"] * 1e-12)
        for t in e["tanks"]:
            Z = Z + 1 / (1 / t["R_ohm"] + 1 / (1j * w * t["L_nH"] * 1e-9) + 1j * w * t["C_pF"] * 1e-12)
        s = 20 * np.log10(np.abs((Z - 50) / (Z + 50)))
        ax = self.ce.fig.add_subplot(111)
        ax.plot(f, d["s"], color=INK, lw=1.8, label="full-wave (openEMS)")
        ax.plot(f, s, color=ACCENT, lw=1.5, ls="--", label=f"equivalent circuit ({e['n_tanks']} RLC tanks)")
        ism_shade(ax)
        lo, hi = e.get("error_band_GHz", [2.2, 2.7])
        for t in e["tanks"]:
            if lo < t["f_res_GHz"] < hi:
                ax.axvline(t["f_res_GHz"], color=ACCENT, lw=0.9, ls=":", alpha=0.9)
        ax.axhline(-10, color="k", ls=":", lw=0.7)
        sel = (f > lo) & (f < hi)
        rms = np.sqrt(np.mean((np.clip(s[sel], -25, 0) - np.clip(d["s"][sel], -25, 0)) ** 2))
        f_ser = 1 / (2 * np.pi * np.sqrt(e["L0_nH"] * 1e-9 * e["C0_pF"] * 1e-12)) / 1e9
        ax.set_xlim(*e.get("fit_range_GHz", [1.5, 3.5]))
        ax.set_ylim(-50, 0)
        ax.set_xlabel("Frequency (GHz)")
        ax.set_ylabel("S11 (dB)")
        nin = sum(lo < t["f_res_GHz"] < hi for t in e["tanks"])
        ax.axvline(f_ser, color=ACCENT, lw=1.2, ls="--")
        ax.set_title(f"Series resonance L0–C0 at {f_ser:.2f} GHz (dashed) forms the band\n"
                     f"fit error {rms:.1f} dB rms in 2.2–2.7 GHz (S11 clipped at −25 dB)")
        ax.legend(fontsize=8, loc="lower left")
        self.ce.draw()
        rows = [("Series R0, L0, C0", f"{f_ser:.3f}", f"{e['R0_ohm']:g}", f"{e['L0_nH']:g}", f"{e['C0_pF']:g}")]
        rows += [(f"Tank {i + 1}" + (" (near 2.4 GHz)" if 2.2 < t["f_res_GHz"] < 2.7 else ""), f"{t['f_res_GHz']:g}",
                  f"{t['R_ohm']:g}", f"{t['L_nH']:g}", f"{t['C_pF']:g}") for i, t in enumerate(e["tanks"])]
        self.table.setRowCount(len(rows))
        for r, row in enumerate(rows):
            for c, v in enumerate(row):
                self.table.setItem(r, c, QtWidgets.QTableWidgetItem(v))


class LabTab(QtWidgets.QWidget):
    def __init__(self, model):
        super().__init__()
        self.model = model
        lay = QtWidgets.QHBoxLayout(self)
        left = QtWidgets.QWidget()
        left.setFixedWidth(340)
        ll = QtWidgets.QVBoxLayout(left)
        ll.addWidget(heading("Simulation Lab", "Runs a new full-wave FDTD simulation (openEMS) of the design "
                                               "currently set in the Design tab."))
        self.summary = QtWidgets.QLabel()
        self.summary.setWordWrap(True)
        self.summary.setObjectName("info")
        ll.addWidget(self.summary)
        form = QtWidgets.QFormLayout()
        self.res = QtWidgets.QComboBox()
        self.res.addItems(["0.5 mm (optimization mesh: fast, band ~2-3 % high)", "0.3 mm (close to final)",
                           "0.25 mm (report accuracy, as used for the final result)"])
        self.res.setCurrentIndex(2)
        form.addRow("Mesh", self.res)
        self.fmin = QtWidgets.QDoubleSpinBox()
        self.fmin.setRange(0.5, 20)
        self.fmin.setValue(1.5)
        self.fmax = QtWidgets.QDoubleSpinBox()
        self.fmax.setRange(1, 30)
        self.fmax.setValue(3.5)
        form.addRow("f min (GHz)", self.fmin)
        form.addRow("f max (GHz)", self.fmax)
        self.ff = QtWidgets.QLineEdit("")
        self.ff.setPlaceholderText("e.g. 2.40 2.44 2.48 (optional, slower)")
        form.addRow("Far field at (GHz)", self.ff)
        self.tag = QtWidgets.QLineEdit("my_design")
        form.addRow("Run name", self.tag)
        ll.addLayout(form)
        self.run_btn = QtWidgets.QPushButton("▶  Run openEMS simulation")
        self.run_btn.setObjectName("primary")
        self.run_btn.clicked.connect(self.run)
        ll.addWidget(self.run_btn)
        self.stop_btn = QtWidgets.QPushButton("■  Stop")
        self.stop_btn.setEnabled(False)
        self.stop_btn.clicked.connect(lambda: self.proc.kill())
        ll.addWidget(self.stop_btn)
        self.bar = QtWidgets.QProgressBar()
        self.bar.setRange(0, 40)
        self.bar.setFormat("energy decay %v / 40 dB")
        ll.addWidget(self.bar)
        self.result = QtWidgets.QLabel()
        self.result.setWordWrap(True)
        ll.addWidget(self.result)
        ll.addStretch(1)
        lay.addWidget(left)
        right = QtWidgets.QVBoxLayout()
        self.c = Canvas(7, 4)
        right.addWidget(self.c, 3)
        self.log = QtWidgets.QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setObjectName("log")
        right.addWidget(self.log, 2)
        lay.addLayout(right, 1)
        self.proc = QtCore.QProcess(self)
        self.proc.setProcessChannelMode(QtCore.QProcess.MergedChannels)
        self.proc.readyReadStandardOutput.connect(self.read)
        self.proc.finished.connect(self.finished)
        model.changed.connect(self.update_summary)
        self.update_summary()

    def update_summary(self):
        p = self.model.p
        self.summary.setText(f"<b>{cb.STAGE_NAMES[self.model.stage]}</b><br>"
                             + ", ".join(f"{k} {getattr(p, k):.3f}" for k in
                                         ("L_gnd", "L_center", "W_trace", "R_curve", "W_f", "g_couple")))

    def run(self):
        p = self.model.p
        res = ["0.5", "0.3", "0.25"][self.res.currentIndex()]
        self.tag_now = re.sub(r"[^A-Za-z0-9_.-]", "_", self.tag.text() or "run")
        sets = param_sets(p)
        args = [str(HERE / "simulate.py"), str(self.model.stage), "--res", res, "--fmin", f"{self.fmin.value()}",
                "--fmax", f"{self.fmax.value()}", "--out", "lab", "--tag", self.tag_now, "--set", *sets]
        if self.ff.text().strip():
            args += ["--ff", *self.ff.text().split()]
        self.log.setPlainText("> python " + " ".join(args[1:]) + "\n")
        self.bar.setValue(0)
        self.run_btn.setEnabled(False)
        self.stop_btn.setEnabled(True)
        self.proc.setWorkingDirectory(str(HERE))
        self.proc.start(sys.executable, args)

    def read(self):
        t = bytes(self.proc.readAllStandardOutput()).decode(errors="ignore")
        self.log.moveCursor(QtGui.QTextCursor.End)
        self.log.insertPlainText(t)
        self.log.moveCursor(QtGui.QTextCursor.End)
        m = re.findall(r"\(-\s*([\d.]+)dB\)", t)
        if m:
            self.bar.setValue(min(40, int(float(m[-1]))))

    def finished(self, code, _status):
        self.run_btn.setEnabled(True)
        self.stop_btn.setEnabled(False)
        path = HERE / "lab" / f"{self.tag_now}_s11.csv"
        if code != 0 or not path.exists():
            self.result.setText(f"<span style='color:{ACCENT}'>Simulation stopped or failed (exit {code}). See the log.</span>")
            return
        self.bar.setValue(40)
        d = load_s11(str(path))
        m = metrics(d["f"], d["s"])
        self.c.fig.clear()
        ax = self.c.fig.add_subplot(111)
        ax.plot(d["f"], d["s"], color=ACCENT, lw=2, label=self.tag_now)
        ism_shade(ax)
        ref = first(F_V2, F_VERIFY)
        if ref:
            r = load_s11(ref)
            ax.plot(r["f"], r["s"], color="#8a94a6", lw=1, label="V2 guide layout (final)")
        ax.axhline(-10, color="k", ls="--", lw=0.7)
        ax.set_xlabel("Frequency (GHz)")
        ax.set_ylabel("S11 (dB)")
        ax.set_title(f"{self.tag_now}: band {m['band']} GHz, FBW {m['fbw']:.1f} %")
        ax.legend(fontsize=8)
        self.c.draw()
        mi = ism_metrics(d["f"], d["s"])
        self.result.setText(f"<b>Done.</b> ISM band 2.400–2.4835 GHz: <b>{'covered' if mi['covers'] else 'NOT covered'}</b> "
                            f"(worst {mi['worst_ism_dB']:.1f} dB). −10 dB band {m['band']} GHz, best {m['smin']:.1f} dB at "
                            f"{m['fmin']:.3f} GHz. Added to the S-Parameters tab.")
        self.model.dataset_added.emit("Simulation Lab runs", self.tag_now, str(path))


class CSTTab(QtWidgets.QWidget):
    def __init__(self, model):
        super().__init__()
        self.model = model
        lay = QtWidgets.QVBoxLayout(self)
        lay.addWidget(heading("CST Studio Suite: model generation, simulation and validation",
                              "The CST model is generated automatically from the same parametric geometry used in "
                              "openEMS, so both solvers see identical copper. CST itself runs on the PC where it is "
                              "installed and licensed."))
        lay.addWidget(flow([("1. Generate", "history list\n(units → solver)"),
                            ("2. Build", "macro (.bas) or\nPython API"),
                            ("3. Solve", "time-domain solver\nwaveguide port"),
                            ("4. Export", "S11, far field\n(ASCII / CSV)"),
                            ("5. Compare", "CST vs openEMS\nband and shape")]))
        row = QtWidgets.QHBoxLayout()
        left = QtWidgets.QVBoxLayout()
        self.tree = QtWidgets.QTreeWidget()
        self.tree.setHeaderLabels(["CST history (generated for the current design)"])
        self.tree.itemClicked.connect(self.show_code)
        left.addWidget(self.tree, 1)
        self.code = QtWidgets.QPlainTextEdit()
        self.code.setReadOnly(True)
        self.code.setObjectName("log")
        left.addWidget(self.code, 1)
        row.addLayout(left, 1)
        mid = QtWidgets.QVBoxLayout()
        self.cst_info = QtWidgets.QLabel()
        self.cst_info.setWordWrap(True)
        self.cst_info.setObjectName("info")
        mid.addWidget(self.cst_info)
        for text, fn in (("Export CST macro (.bas)…", self.export_macro),
                         ("Export CST Python script…", self.export_py),
                         ("▶  Build and solve in CST now", self.run_cst),
                         ("Import CST S11 result (.txt / .csv)…", self.import_res)):
            b = QtWidgets.QPushButton(text)
            if "solve" in text:
                b.setObjectName("primary")
            b.clicked.connect(fn)
            mid.addWidget(b)
        self.log = QtWidgets.QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setObjectName("log")
        self.log.setMaximumHeight(140)
        mid.addWidget(self.log)
        self.c = Canvas(6, 4)
        mid.addWidget(self.c, 1)
        row.addLayout(mid, 1)
        lay.addLayout(row, 1)
        self.proc = QtCore.QProcess(self)
        self.proc.setProcessChannelMode(QtCore.QProcess.MergedChannels)
        self.proc.readyReadStandardOutput.connect(lambda: self.log.appendPlainText(
            bytes(self.proc.readAllStandardOutput()).decode(errors="ignore").rstrip()))
        self.proc.finished.connect(self.cst_done)
        model.changed.connect(self.rebuild)
        os.makedirs("cst", exist_ok=True)
        self.detect()
        self.rebuild()
        self.compare()

    def detect(self):
        self.installs = cb.find_cst() if sys.platform == "win32" else []
        if self.installs:
            d, py = self.installs[0]
            self.cst_info.setText(f"<b>CST found:</b> {d}<br>" + ("CST Python found: the model can be built and "
                                  "solved directly from this app." if py else
                                  "CST's Python was not found; use the macro instead (Home → Macros → Run)."))
        else:
            self.cst_info.setText("<b>CST Studio Suite was not detected on this PC.</b> Export the macro or the "
                                  "Python script and run it on the PC with CST, then import the S11 export here. "
                                  "Without a CST licence, use the manual guide (CST_GUIDE.md).")

    def rebuild(self):
        self.blocks = cb.make_history(self.model.p, self.model.stage)
        self.tree.clear()
        for grp, items in cb.group_blocks(self.blocks).items():
            g = QtWidgets.QTreeWidgetItem([f"{grp}  ({len(items)})"])
            self.tree.addTopLevelItem(g)
            for name, code in items:
                it = QtWidgets.QTreeWidgetItem([name])
                it.setData(0, QtCore.Qt.UserRole, code)
                g.addChild(it)
        self.tree.expandToDepth(0)
        import tempfile
        tmp = Path(tempfile.gettempdir()) / "kolam_preview.bas"
        cb.write_macro(tmp, self.blocks)
        self.code.setPlainText(f"' {len(self.blocks)} history blocks for: {cb.STAGE_NAMES[self.model.stage]}. "
                               "Click a block above to see it alone.\n" + tmp.read_text())

    def show_code(self, it):
        code = it.data(0, QtCore.Qt.UserRole)
        if code:
            self.code.setPlainText(code)

    def export_macro(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "CST macro", str(HERE / "cst" / ("kolam_V2_guide_model.bas" if self.model.stage == 5 else "kolam_model.bas")),
                                                        "CST VBA macro (*.bas)")
        if path:
            cb.write_macro(path, self.blocks)
            self.log.appendPlainText(f"Macro saved: {path}\nIn CST: New project (MW & RF) → Home → Macros → Run.")

    def export_py(self):
        path, _ = QtWidgets.QFileDialog.getSaveFileName(self, "CST Python script", str(HERE / "cst" / ("cst_V2_build_and_solve.py" if self.model.stage == 5 else "cst_build_and_solve.py")),
                                                        "Python (*.py)")
        if path:
            cb.write_python_driver(path, self.blocks, self.installs[0][0] if self.installs else "", *self.cst_names())
            self.log.appendPlainText(f"Script saved: {path}\nRun it with CST's Python: <CST>\\AMD64\\python\\python.exe")

    def run_cst(self):
        py = next((p for _, p in self.installs if p), None)
        if not py:
            QtWidgets.QMessageBox.information(self, "CST", "CST's Python was not found on this PC.\n\nExport the macro "
                                              "or the Python script and run it where CST is installed, then use "
                                              "'Import CST S11 result'.")
            return
        script = HERE / "cst" / "cst_build_and_solve.py"
        cb.write_python_driver(script, self.blocks, self.installs[0][0], *self.cst_names())
        self.log.appendPlainText(f"> {py} {script}\nBuilding the model in CST and running the time-domain solver…")
        self.proc.setWorkingDirectory(str(HERE / "cst"))
        self.proc.start(py, [str(script)])

    def cst_names(self):
        """(CST project file, S11 CSV) names for the current design."""
        if self.model.stage == 5:
            return "kolam_V2_guide.cst", "cst_V2_guide_s11.csv"
        return f"kolam_{FN}.cst", f"cst_{FN}_s11.csv"

    def cst_done(self, code, _s):
        f = HERE / "cst" / self.cst_names()[1]
        if code == 0 and f.exists():
            self.log.appendPlainText("CST finished; S11 imported.")
            self.model.dataset_added.emit("CST results", "CST: " + f.stem, str(f))
            self.compare(str(f))
        else:
            self.log.appendPlainText(f"CST run ended with code {code}. See the messages above.")

    def import_res(self):
        path, _ = QtWidgets.QFileDialog.getOpenFileName(self, "CST S11 export", str(HERE),
                                                        "CST export (*.txt *.csv *.dat);;All files (*)")
        if not path:
            return
        try:
            cb.read_s11_export(path)
        except Exception as e:  # noqa: BLE001
            QtWidgets.QMessageBox.warning(self, "Import", f"Could not read {path}:\n{e}")
            return
        import shutil
        dst = HERE / "cst" / Path(path).name
        if Path(path).resolve() != dst.resolve():
            shutil.copy(path, dst)
        self.model.dataset_added.emit("CST results", "CST: " + dst.stem, str(dst))
        self.compare(str(dst))

    def compare(self, path=None):
        if path is None:
            c = sorted(glob.glob("cst/*s11*.csv")) + sorted(glob.glob("cst/*.txt"))
            path = c[-1] if c else None
        self.c.fig.clear()
        ax = self.c.fig.add_subplot(111)
        ref = first(F_V2, F_VERIFY, "final24/K24_v022_s11.csv") if self.model.stage == 5 else first(F_VERIFY, "final24/K24_v022_s11.csv")
        r = load_s11(ref)
        mo = metrics(r["f"], r["s"])
        ax.plot(r["f"], r["s"], color=INK, lw=1.8, label=f"openEMS: {mo['band']} GHz ({mo['fbw']:.1f} %)")
        if path:
            f, s = cb.read_s11_export(path)
            mc = metrics(f, s)
            ax.plot(f, s, color=ACCENT, lw=1.8, ls="--", label=f"CST: {mc['band']} GHz ({mc['fbw']:.1f} %)")
            title = "CST vs openEMS for the same geometry"
            if mc["fL"]:
                self.log.appendPlainText(f"Band edges, CST − openEMS: f_L {mc['fL'] - mo['fL']:+.2f} GHz, "
                                         f"f_H {mc['fH'] - mo['fH']:+.2f} GHz")
        else:
            title = "Awaiting CST result (import or run) · openEMS reference shown"
        ax.axhline(-10, color="k", ls=":", lw=0.7)
        ax.set_xlabel("Frequency (GHz)")
        ax.set_ylabel("S11 (dB)")
        ax.set_title(title)
        ax.legend(fontsize=8, loc="lower left")
        self.c.draw()


# =============================================================================================== main window
QSS = f"""
QWidget {{ font-family: 'Segoe UI', 'Public Sans', sans-serif; font-size: 10pt; color: {INK}; }}
QMainWindow, QTabWidget::pane {{ background: {PAPER}; }}
QTabBar::tab {{ background: {PAPER2}; padding: 8px 14px; border: none; margin-right: 2px; }}
QTabBar::tab:selected {{ background: {INK}; color: white; }}
QFrame#card {{ background: white; border: 1px solid #e3dccd; border-left: 4px solid {ACCENT}; border-radius: 6px; }}
QLabel#cardTitle {{ color: {MUTED}; font-size: 8pt; letter-spacing: 1px; }}
QLabel#cardValue {{ font-size: 16pt; font-weight: 600; color: {INK}; }}
QLabel#cardSub {{ color: {MUTED}; font-size: 8pt; }}
QLabel#step {{ background: white; border: 1px solid #e3dccd; border-radius: 6px; padding: 6px; }}
QLabel#info {{ background: white; border: 1px solid #e3dccd; border-radius: 6px; padding: 8px; }}
QPushButton {{ background: white; border: 1px solid #cfc6b4; border-radius: 5px; padding: 6px 10px; }}
QPushButton:hover {{ border-color: {ACCENT}; }}
QPushButton#primary {{ background: {ACCENT}; color: white; border: none; font-weight: 600; }}
QPushButton:disabled {{ color: #999; }}
QPlainTextEdit#log {{ background: #1e2333; color: #d8dee9; font-family: Consolas, monospace; font-size: 9pt; }}
QTreeWidget, QTableWidget {{ background: white; }}
"""


class Main(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("Kolam-Knot Antenna Studio · design, simulation, AI optimization and CST")
        self.model = Model()
        self.tabs = QtWidgets.QTabWidget()
        self.setCentralWidget(self.tabs)
        splash = QtWidgets.QApplication.instance().splash if hasattr(QtWidgets.QApplication.instance(), "splash") else None
        steps = [("Overview", lambda: OverviewTab(self.model)), ("Antenna Design", lambda: DesignTab(self.model)),
                 ("3D Model", lambda: Model3DTab(self.model)), ("S-Parameters", lambda: SParamTab(self.model)),
                 ("Radiation", lambda: RadiationTab(self.model)), ("AI Optimization", lambda: AITab(self.model, self)),
                 ("How It Works", lambda: MechTab(self.model)), ("Simulation Lab", lambda: LabTab(self.model)),
                 ("CST Studio", lambda: CSTTab(self.model))]
        for name, make in steps:
            if splash:
                splash.showMessage(f"Loading {name}…", QtCore.Qt.AlignBottom | QtCore.Qt.AlignHCenter, QtGui.QColor("white"))
                QtWidgets.QApplication.processEvents()
            w = make()
            self.tabs.addTab(w, name)
            if name == "Simulation Lab":
                self.lab = w
        self.statusBar().showMessage("Simulation results: openEMS FDTD (full-wave). CST results appear in the CST "
                                     "Studio and S-Parameters tabs once run or imported.")
        self.resize(1500, 920)


def main():
    app = QtWidgets.QApplication(sys.argv)
    app.setStyle("Fusion")
    app.setStyleSheet(QSS)
    pm = QtGui.QPixmap(560, 220)
    pm.fill(QtGui.QColor(INK))
    qp = QtGui.QPainter(pm)
    qp.setPen(QtGui.QColor("white"))
    qp.setFont(QtGui.QFont("Segoe UI", 18, QtGui.QFont.Bold))
    qp.drawText(pm.rect().adjusted(0, -30, 0, 0), QtCore.Qt.AlignCenter, "Kolam-Knot Antenna Studio")
    qp.setFont(QtGui.QFont("Segoe UI", 10))
    qp.setPen(QtGui.QColor(SAFFRON))
    qp.drawText(pm.rect().adjusted(0, 40, 0, 0), QtCore.Qt.AlignCenter, "design · simulation · AI optimization · CST")
    qp.end()
    app.splash = QtWidgets.QSplashScreen(pm)
    app.splash.show()
    app.processEvents()
    w = Main()
    w.show()
    app.splash.finish(w)
    if "--screenshots" in sys.argv:  # for documentation: grab every tab and exit
        out = HERE / ("app_screens" if "--test-out" not in sys.argv else "app_screens_test")
        out.mkdir(exist_ok=True)

        def grab(i=0):
            if i >= w.tabs.count():
                return app.quit()
            w.tabs.setCurrentIndex(i)
            QtCore.QTimer.singleShot(1500, lambda: (w.grab().save(str(out / f"{i}_{w.tabs.tabText(i).replace(' ', '_')}.png")),
                                                     grab(i + 1)))
        QtCore.QTimer.singleShot(800, grab)
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
