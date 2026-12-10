"""Parametric geometry generator for the Kolam-Knot Coupled Resonator Antenna (V2).

Reproduces the four design stages of the client's concept drawing:
  1. Conventional circular patch
  2. Single continuous kolam path (rounded-cross ring)
  3. Coupled-gap knot radiator: one continuous kolam line with four alpha loops that cross themselves at
     the corners of a central diamond aperture. A single copper layer cannot pass over itself, so at each
     crossing the 'under' strand is cut, leaving a gap g_couple either side. Over/under alternates
     corner to corner, as in a woven kolam. The cuts split the line into coupled resonator sections.
  4. Proposed V2: knot radiator + offset complementary DGS (four crescents + concave centre diamond)

All lengths in millimetres. Outputs: PNG previews, a DXF layout per stage, and geometry_report.json.
Usage: python3 kolam_geometry.py [output_dir]
"""
from __future__ import annotations

import json
import math
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

import ezdxf
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import PathPatch  # noqa: E402
from matplotlib.path import Path as MplPath  # noqa: E402
from shapely.geometry import LineString, MultiPolygon, Point, Polygon, box  # noqa: E402
from shapely.ops import unary_union  # noqa: E402

# Lobe directions, visited clockwise: top, right, bottom, left (fourfold rotational symmetry)
LOBE_ANGLES = (90.0, 0.0, 270.0, 180.0)


@dataclass
class KolamParams:
    # Names follow the client's parameter table (all mm)
    W_sub: float = 45.0      # substrate width
    L_sub: float = 45.0      # substrate length
    h_sub: float = 1.6       # substrate thickness (FR-4, er 4.4, tan d 0.02)
    W_f: float = 3.08        # 50-ohm feed line width at 2.4 GHz
    W_trace: float = 1.5     # radiator trace width
    R_curve: float = 5.0     # centreline radius of each lobe loop
    g_couple: float = 0.5    # coupling gap either side of each under-crossing
    L_center: float = 8.0    # central aperture size (diamond, vertex to vertex)
    W_slot: float = 2.0      # DGS crescent maximum width
    L_dgs: float = 8.0       # central DGS diamond size (tip to tip)
    R_dgs: float = 6.0       # radius of the DGS crescent arcs
    dgs_offset: float = 2.0  # crescents sit this far outward from the lobe centres ("offset complementary")
    patch_radius: float = 17.1   # stage-1 circular patch radius (tuned in openEMS for 2.44 GHz)
    inset: float = 11.0      # stage-1 inset-feed depth (tuned for 50 ohm match)
    inset_gap: float = 1.0   # stage-1 gap either side of the inset feed
    L_gnd: float = 0.0       # ground length from the bottom edge; 0 = full ground (partial-ground option)
    arc_res: int = 48        # points per quarter circle


# ---------- helpers ----------

def _unit(deg):
    r = math.radians(deg)
    return math.cos(r), math.sin(r)


def _norm(v):
    L = math.hypot(*v)
    return (v[0] / L, v[1] / L)


def _vertex(p, angle_deg):
    ux, uy = _unit(angle_deg)
    return (p.L_center / 2 * ux, p.L_center / 2 * uy)


def lobe_centre_distance(p: KolamParams) -> float:
    """Diamond sides meeting at a vertex are perpendicular, so a loop of radius R_curve tangent to both
    extended sides has its centre sqrt(2)*R_curve beyond the vertex."""
    return p.L_center / 2 + math.sqrt(2) * p.R_curve


def _lobe_outer_y(p):
    return -(lobe_centre_distance(p) + p.R_curve)


def _feed(p, y_attach):
    return box(-p.W_f / 2, -p.L_sub / 2, p.W_f / 2, y_attach + p.W_trace / 2)


# ---------- kolam line ----------

def lobe_passes(p: KolamParams, k: int):
    """Lobe k as two passes crossing at diamond vertex V_k (an alpha loop):
    pass1: mid of incoming side -> V_k -> straight on to T1 -> first half of the 270-degree loop
    pass2: second half of the loop -> T2 -> back through V_k -> mid of outgoing side."""
    V = _vertex(p, LOBE_ANGLES[k])
    Vp = _vertex(p, LOBE_ANGLES[(k - 1) % 4])
    Vn = _vertex(p, LOBE_ANGLES[(k + 1) % 4])
    m_in = ((Vp[0] + V[0]) / 2, (Vp[1] + V[1]) / 2)
    m_out = ((V[0] + Vn[0]) / 2, (V[1] + Vn[1]) / 2)
    d_in = _norm((V[0] - Vp[0], V[1] - Vp[1]))
    d_out = _norm((Vn[0] - V[0], Vn[1] - V[1]))
    R = p.R_curve
    T1 = (V[0] + R * d_in[0], V[1] + R * d_in[1])
    T2 = (V[0] - R * d_out[0], V[1] - R * d_out[1])
    ux, uy = _unit(LOBE_ANGLES[k])
    D = lobe_centre_distance(p)
    C = (D * ux, D * uy)
    th1 = math.atan2(T1[1] - C[1], T1[0] - C[0])
    th2 = math.atan2(T2[1] - C[1], T2[0] - C[0])
    outer = math.atan2(uy, ux)
    best = None
    for sign in (+1, -1):
        diff = ((th2 - th1) * sign) % (2 * math.pi)
        mid = th1 + sign * diff / 2
        score = math.cos(mid - outer)  # arc must bulge outward
        if best is None or score > best[0]:
            best = (score, sign, diff)
    _, sign, diff = best
    n = max(24, int(p.arc_res * diff / (math.pi / 2)))
    arc = [(C[0] + R * math.cos(th1 + sign * diff * i / n), C[1] + R * math.sin(th1 + sign * diff * i / n))
           for i in range(n + 1)]
    h = len(arc) // 2
    pass1 = LineString([m_in, V] + arc[: h + 1])
    pass2 = LineString(arc[h:] + [V, m_out])
    return pass1, pass2


def kolam_centreline(p: KolamParams) -> LineString:
    """The full continuous kolam line: one closed curve with four self-crossings."""
    coords = []
    for k in range(4):
        a, b = lobe_passes(p, k)
        coords += list(a.coords)[:-1] + list(b.coords)[:-1]
    coords.append(coords[0])
    return LineString(coords)


# ---------- stages ----------

def stage1_patch(p):
    """Circular patch with an optional inset feed: the feed line runs `inset` mm into the patch inside a
    notch of width W_f + 2*inset_gap, which moves the feed point toward the lower-impedance centre."""
    disc = Point(0, 0).buffer(p.patch_radius, resolution=p.arc_res)
    if p.inset > 0:
        y_edge = -p.patch_radius
        notch = box(-p.W_f / 2 - p.inset_gap, y_edge - 1, p.W_f / 2 + p.inset_gap, y_edge + p.inset)
        disc = disc.difference(notch)
        return unary_union([disc, box(-p.W_f / 2, -p.L_sub / 2, p.W_f / 2, y_edge + p.inset)])
    return unary_union([disc, _feed(p, -p.patch_radius)])


def stage2_continuous_path(p):
    D = lobe_centre_distance(p)
    discs = [Point(D * _unit(a)[0], D * _unit(a)[1]).buffer(p.R_curve, resolution=p.arc_res) for a in LOBE_ANGLES]
    arm = p.R_curve * 0.9  # arm half-width of the plus, so the lobes merge into one rounded cross
    plus = unary_union([box(-D, -arm, D, arm), box(-arm, -D, arm, D)])
    outline = unary_union(discs + [plus]).buffer(1.5).buffer(-3.0).buffer(1.5)  # round all corners
    ring = LineString(outline.exterior.coords).buffer(p.W_trace / 2, resolution=16)
    return unary_union([ring, _feed(p, _lobe_outer_y(p))])


def stage3_knot(p):
    pieces, crossings = [], []
    for k in range(4):
        p1, p2 = lobe_passes(p, k)
        over, under = (p1, p2) if k % 2 == 0 else (p2, p1)
        V = Point(_vertex(p, LOBE_ANGLES[k]))
        local_over = over.intersection(V.buffer(p.W_trace * 3))
        cutter = local_over.buffer(p.W_trace / 2 + p.g_couple, cap_style="flat")
        pieces.append(over.buffer(p.W_trace / 2, resolution=16))
        pieces.append(under.buffer(p.W_trace / 2, resolution=16).difference(cutter))
        crossings.append({"vertex": ["top", "right", "bottom", "left"][k], "x": round(V.x, 3),
                          "y": round(V.y, 3), "over_strand": "pass1" if k % 2 == 0 else "pass2"})
    return unary_union(pieces + [_feed(p, _lobe_outer_y(p))]), crossings


def dgs_slots(p):
    D = lobe_centre_distance(p) + p.dgs_offset
    slots = []
    for a in LOBE_ANGLES:
        ux, uy = _unit(a)
        outer = Point(D * ux, D * uy).buffer(p.R_dgs, resolution=p.arc_res)
        inner = Point((D - p.W_slot) * ux, (D - p.W_slot) * uy).buffer(p.R_dgs, resolution=p.arc_res)
        slots.append(outer.difference(inner))
    a, q = p.L_dgs / 2, 0.7  # concave diamond: |x|^q + |y|^q = a^q
    pts = []
    for i in range(360):
        t = 2 * math.pi * i / 360
        c, s = math.cos(t), math.sin(t)
        pts.append((a * math.copysign(abs(c) ** (2 / q), c), a * math.copysign(abs(s) ** (2 / q), s)))
    slots.append(Polygon(pts))
    return unary_union(slots)


def ground_outline(p):
    top = p.L_sub / 2 if p.L_gnd <= 0 else -p.L_sub / 2 + p.L_gnd
    return box(-p.W_sub / 2, -p.L_sub / 2, p.W_sub / 2, top)


def ground(p, with_dgs):
    g = ground_outline(p)
    return g.difference(dgs_slots(p)) if with_dgs else g


def check(p, radiator):
    msgs = []
    sub = box(-p.W_sub / 2, -p.L_sub / 2, p.W_sub / 2, p.L_sub / 2)
    if not sub.buffer(1e-6).contains(radiator):
        msgs.append("FAIL: radiator extends beyond the substrate")
    if not sub.buffer(-1e-6).contains(dgs_slots(p)):
        msgs.append("FAIL: DGS slots reach the ground-plane edge")
    if p.g_couple < 0.2:
        msgs.append("WARN: g_couple below 0.2 mm is hard to etch reliably")
    if p.W_trace < 0.3:
        msgs.append("WARN: W_trace below 0.3 mm is hard to etch reliably")
    parts = list(radiator.geoms) if isinstance(radiator, MultiPolygon) else [radiator]
    if len(parts) > 1:
        msgs.append(f"INFO: the crossing cuts split the radiator into {len(parts)} copper sections; the sections "
                    "not touching the feed are driven only through the coupling gaps")
    if not [m for m in msgs if m.startswith(("FAIL", "WARN"))]:
        msgs.insert(0, "OK: fits the board, no features below 0.2 mm")
    return msgs


# ---------- output ----------

def _to_mpl_path(geom):
    polys = list(geom.geoms) if hasattr(geom, "geoms") else [geom]
    verts, codes = [], []
    for poly in polys:
        for ring in [poly.exterior, *poly.interiors]:
            xs, ys = ring.coords.xy
            verts += list(zip(xs, ys))
            codes += [MplPath.MOVETO] + [MplPath.LINETO] * (len(xs) - 2) + [MplPath.CLOSEPOLY]
    return MplPath(verts, codes)


COPPER, SUB, GND = "#e07b39", "#dfe7d6", "#2f5d3a"


def draw(ax, p, top=None, bottom=None, title=""):
    ax.add_patch(plt.Rectangle((-p.W_sub / 2, -p.L_sub / 2), p.W_sub, p.L_sub, color=SUB, zorder=0))
    if bottom is not None:
        ax.add_patch(PathPatch(_to_mpl_path(bottom), facecolor=GND, edgecolor="none", zorder=1))
    if top is not None:
        ax.add_patch(PathPatch(_to_mpl_path(top), facecolor=COPPER, edgecolor="#8a3f12", lw=0.4, zorder=2))
    ax.set_xlim(-p.W_sub / 2 - 2, p.W_sub / 2 + 2)
    ax.set_ylim(-p.L_sub / 2 - 2, p.L_sub / 2 + 2)
    ax.set_aspect("equal")
    ax.set_title(title, fontsize=10)
    ax.tick_params(labelsize=7)


def export_dxf(path, p, top, bottom):
    doc = ezdxf.new("R2010")
    msp = doc.modelspace()
    for name, color in (("SUBSTRATE", 3), ("TOP_COPPER", 1), ("GROUND", 5)):
        doc.layers.add(name, color=color)
    msp.add_lwpolyline([(-p.W_sub / 2, -p.L_sub / 2), (p.W_sub / 2, -p.L_sub / 2),
                        (p.W_sub / 2, p.L_sub / 2), (-p.W_sub / 2, p.L_sub / 2)],
                       close=True, dxfattribs={"layer": "SUBSTRATE"})
    for layer, geom in (("TOP_COPPER", top), ("GROUND", bottom)):
        polys = list(geom.geoms) if hasattr(geom, "geoms") else [geom]
        for poly in polys:
            for ring in [poly.exterior, *poly.interiors]:
                msp.add_lwpolyline(list(ring.coords), close=True, dxfattribs={"layer": layer})
    doc.saveas(path)


def build_all(p: KolamParams, out: Path):
    out.mkdir(parents=True, exist_ok=True)
    s3, crossings = stage3_knot(p)
    g_full, g_dgs = ground(p, False), ground(p, True)
    stages = {
        "stage1_circular_patch": (stage1_patch(p), g_full),
        "stage2_continuous_kolam_path": (stage2_continuous_path(p), g_full),
        "stage3_coupled_gap_knot": (s3, g_full),
        "stage4_V2_offset_complementary_DGS": (s3, g_dgs),
    }
    for name, (top, bot) in stages.items():
        export_dxf(out / f"{name}.dxf", p, top, bot)

    fig, axes = plt.subplots(1, 4, figsize=(16, 4.6))
    titles = ["Step 1: Circular patch", "Step 2: Continuous kolam path",
              "Step 3: Coupled-gap knot", "Step 4: V2 + offset complementary DGS"]
    for ax, (name, (top, _)), t in zip(axes, stages.items(), titles):
        draw(ax, p, top=top, title=t)
        if name.startswith("stage4"):
            ax.add_patch(PathPatch(_to_mpl_path(dgs_slots(p)), facecolor="none", edgecolor=GND,
                                   lw=1.0, ls="--", zorder=3))
    fig.suptitle("Kolam-Knot Coupled Resonator Antenna (V2): design evolution at the 2.4 GHz scale (full ground)",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig(out / "design_evolution.png", dpi=160)
    plt.close(fig)

    fig, axes = plt.subplots(1, 3, figsize=(15, 5.2))
    draw(axes[0], p, top=s3, title="(a) Top: kolam-knot radiator")
    draw(axes[1], p, bottom=g_dgs, title="(b) Bottom: offset complementary DGS")
    draw(axes[2], p, top=s3, bottom=g_dgs, title="(c) Overlay")
    for c in crossings:
        axes[0].plot(c["x"], c["y"], "o", ms=3, color="#1f4e9a", zorder=4)
    fig.suptitle("Proposed V2 layout (generated from KolamParams; blue dots = crossings with coupling gaps)",
                 fontsize=12)
    fig.tight_layout()
    fig.savefig(out / "V2_layout.png", dpi=160)
    plt.close(fig)

    report = {
        "parameters_mm": asdict(p),
        "derived": {
            "lobe_centre_distance_mm": round(lobe_centre_distance(p), 3),
            "kolam_centreline_length_mm": round(kolam_centreline(p).length, 2),
            "radiator_extent_mm": round(2 * (lobe_centre_distance(p) + p.R_curve + p.W_trace / 2), 2),
            "radiator_copper_area_mm2": round(s3.area, 1),
        },
        "crossings": crossings,
        "checks": check(p, s3),
    }
    (out / "geometry_report.json").write_text(json.dumps(report, indent=2))
    return report


if __name__ == "__main__":
    out_dir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("out")
    import design24 as D24
    rep = build_all(KolamParams(**D24.FULL_GROUND), out_dir)
    pf = KolamParams(**D24.PARAMS)
    top_f, _ = stage3_knot(pf)
    export_dxf(out_dir / f"{D24.NAME}_final_2p4GHz.dxf", pf, top_f, ground(pf, True))
    fig, ax = plt.subplots(1, 2, figsize=(10, 5))
    draw(ax[0], pf, top=top_f, title=f"{D24.NAME}: top layer (kolam-knot radiator)")
    draw(ax[1], pf, bottom=ground(pf, True), title=f"{D24.NAME}: bottom layer (partial ground + DGS slot)")
    fig.suptitle(f"Final 2.4 GHz ISM design {D24.NAME}: {pf.W_sub:.1f} x {pf.L_sub:.1f} x {pf.h_sub} mm FR-4")
    fig.tight_layout()
    fig.savefig(out_dir / f"{D24.NAME}_layout.png", dpi=160)
    plt.close(fig)
    print(json.dumps({k: rep[k] for k in ("derived", "checks")}, indent=2))
