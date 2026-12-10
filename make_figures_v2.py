"""Guide-style figure sheet for the guide-layout V2 design, drawn from the real geometry (kolam_v2.py).

Panels follow the guide's sample: (a) top view with dimension labels, (b) bottom view with DGS, (c) 3D exploded
view, (d) design evolution, (e) key parameters with the actual values, plus the simulated S11 when available.
Usage: python make_figures_v2.py [params.json] [out_dir]
"""
import json
import math
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import FancyArrowPatch, PathPatch, Polygon as MplPolygon  # noqa: E402
from shapely.affinity import rotate  # noqa: E402
from shapely.geometry import Point, box  # noqa: E402
from shapely.ops import unary_union  # noqa: E402

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import kolam_geometry as kg  # noqa: E402
import kolam_v2 as kv  # noqa: E402

COPPER, SUB, GND, EDGE = "#e8773a", "#dfe7d6", "#2f5d3a", "#7a3a12"


def load_params(path=None):
    path = Path(path) if path else HERE / "design_v2.json"
    if path.exists():
        d = json.loads(path.read_text())
        return kv.V2Params(**d.get("params_mm", d))
    return kv.V2Params()


def continuous_path(p):
    """Step 2 of the evolution: the same kolam line with no crossing cuts (one continuous strand drawing)."""
    parts = [g.buffer(p.W_trace / 2, resolution=16) for g in kv.strands(p).values()]
    return unary_union(parts + [kv.feed(p)])


def circular_patch(p):
    r = p.ring_centre_top[1] * 0.6
    disc = Point(0, 0).buffer(r, resolution=64)
    return unary_union([disc, box(-p.W_f / 2, -p.L_sub / 2, p.W_f / 2, -r + 1)])


def dim(ax, a, b, text, off=(0, 0), fs=10, color="black"):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="<|-|>", mutation_scale=9, color=color, lw=0.9, zorder=6))
    ax.text((a[0] + b[0]) / 2 + off[0], (a[1] + b[1]) / 2 + off[1], text, ha="center", va="center", fontsize=fs,
            zorder=7, bbox=dict(fc="white", ec="none", alpha=0.75, pad=0.6))


def panel_top(ax, p):
    rad = kv.radiator(p)
    kg.draw(ax, p, top=rad)
    W, L = p.W_sub, p.L_sub
    dim(ax, (-W / 2, L / 2 + 3), (W / 2, L / 2 + 3), f"$W_{{sub}}$ = {W:.2f}")
    dim(ax, (-W / 2 - 4, -L / 2), (-W / 2 - 4, L / 2), f"$L_{{sub}}$\n{L:.2f}", off=(0, 0), fs=8)
    a = p.L_center / 2
    dim(ax, (-a, 0), (a, 0), f"$L_{{center}}$\n{p.L_center:.2f}", fs=8)
    C = p.ring_centre_top
    ang = math.radians(35)
    ax.annotate(f"$R_{{curve}}$ = {p.R_curve:.2f}", xy=(C[0] + p.R_curve * math.cos(ang), C[1] + p.R_curve * math.sin(ang)),
                xytext=(C[0] + 13, C[1] + 5), fontsize=9, arrowprops=dict(arrowstyle="->", lw=0.8), zorder=7)
    s = kv.strands(p)
    ta = s["top_tail_a"]
    mid = ta.interpolate(0.5, normalized=True)
    ax.annotate(f"$W_{{trace}}$ = {p.W_trace:.2f}\n$s_{{band}}$ = {p.s_band:.2f}", xy=(mid.x, mid.y),
                xytext=(mid.x - 20, mid.y + 8), fontsize=8, arrowprops=dict(arrowstyle="->", lw=0.8), zorder=7)
    X = kv.crossings(p)["top"]
    ax.annotate(f"$g_{{couple}}$ = {p.g_couple:.2f}", xy=X, xytext=(X[0] + 12, X[1] + 3), fontsize=9,
                arrowprops=dict(arrowstyle="->", lw=0.8), zorder=7)
    y_att = -(p.ring_centre_top[1] + p.R_curve)
    dim(ax, (p.feed_x + p.W_f / 2 + 3, -L / 2), (p.feed_x + p.W_f / 2 + 3, y_att), f"$L_f$\n{p.L_f:.2f}", off=(4, 0), fs=8)
    ax.annotate(f"$W_f$ = {p.W_f:.2f}", xy=(p.feed_x - p.W_f / 2, -L / 2 + 2), xytext=(p.feed_x - 22, -L / 2 + 2),
                fontsize=9, va="center", arrowprops=dict(arrowstyle="->", lw=0.8), zorder=7)
    ax.set_xlim(-W / 2 - 8, W / 2 + 6)
    ax.set_ylim(-L / 2 - 3, L / 2 + 7)
    ax.axis("off")
    ax.set_title("(a) Top View - Radiating Patch (Proposed V2)", fontsize=11, fontweight="bold", loc="left")


def panel_bottom(ax, p, full_ground_note=None):
    g = kv.ground(p, True)
    kg.draw(ax, p, bottom=g)
    W, L = p.W_sub, p.L_sub
    dim(ax, (-W / 2, L / 2 + 3), (W / 2, L / 2 + 3), f"$W_{{sub}}$ = {W:.2f}")
    D = p.D_lobe + p.dgs_offset
    slots = kv.dgs_slots(p)
    present = g.envelope.intersects(slots) if p.L_gnd > 0 else True
    if p.L_gnd > 0:
        y_top = -L / 2 + p.L_gnd
        dim(ax, (W / 2 - 6, -L / 2), (W / 2 - 6, y_top), f"$L_{{gnd}}$\n{p.L_gnd:.2f}", fs=8)
        # the bottom crescent is the part of the DGS that lies under the partial ground
        ax.annotate(f"DGS crescent: $R_{{dgs}}$ = {p.R_dgs:.2f}, $W_{{slot}}$ = {p.W_slot:.2f}",
                    xy=(p.R_dgs * 0.5, -D - p.R_dgs * 0.866), xytext=(-W / 2 + 2, y_top + 8), fontsize=8.5,
                    arrowprops=dict(arrowstyle="->", lw=0.8), zorder=7)
        note = (f"Primary design: partial ground ($L_{{gnd}}$ = {p.L_gnd:.1f} mm) keeps the\n"
                "bottom DGS crescent. The other three crescents and the central\n"
                f"diamond ($L_{{dgs}}$ = {p.L_dgs:.1f}) need the full ground of guide panel (b).")
        if full_ground_note:
            note += "\n" + full_ground_note
        ax.text(0, 8, note, ha="center", va="center", fontsize=8.5,
                bbox=dict(fc="white", ec="#999999", pad=4))
    else:
        dim(ax, (-p.L_dgs / 2, 0), (p.L_dgs / 2, 0), f"$L_{{dgs}}$\n{p.L_dgs:.2f}", fs=8)
        ax.annotate(f"$R_{{dgs}}$ = {p.R_dgs:.2f}", xy=(p.R_dgs * 0.5, D + p.R_dgs * 0.866), xytext=(14, 33),
                    fontsize=9, arrowprops=dict(arrowstyle="->", lw=0.8), zorder=7)
        ax.text(D + p.R_dgs - p.W_slot / 2, -12, f"$W_{{slot}}$\n{p.W_slot:.2f}", ha="center", va="top",
                fontsize=8, color="white")
    ax.set_xlim(-W / 2 - 8, W / 2 + 6)
    ax.set_ylim(-L / 2 - 3, L / 2 + 7)
    ax.axis("off")
    ttl = "(b) Bottom View - Ground with DGS" + (" (partial ground)" if p.L_gnd > 0 else "")
    ax.set_title(ttl, fontsize=11, fontweight="bold", loc="left")


def _iso(x, y, z):
    return (x - y) * 0.80, (x + y) * 0.42 + z


def _draw_geom_iso(ax, geom, z, color, edge="none", lw=0.0, zorder=1):
    for pg in (geom.geoms if hasattr(geom, "geoms") else [geom]):
        ext = [_iso(x, y, z) for x, y in pg.exterior.coords]
        ax.add_patch(MplPolygon(ext, closed=True, fc=color, ec=edge, lw=lw, zorder=zorder))
        for ring in pg.interiors:
            ax.add_patch(MplPolygon([_iso(x, y, z) for x, y in ring.coords], closed=True, fc=SUB, ec="none",
                                    zorder=zorder + 0.1))


def _slab(ax, p, z, color, zorder, thick=4):
    W, L = p.W_sub / 2, p.L_sub / 2
    top = [_iso(-W, -L, z), _iso(W, -L, z), _iso(W, L, z), _iso(-W, L, z)]
    f1 = [_iso(-W, -L, z), _iso(W, -L, z), _iso(W, -L, z - thick), _iso(-W, -L, z - thick)]
    f2 = [_iso(W, -L, z), _iso(W, L, z), _iso(W, L, z - thick), _iso(W, -L, z - thick)]
    for poly, shade in ((f1, 0.8), (f2, 0.65), (top, 1.0)):
        c = np.array(matplotlib.colors.to_rgb(color)) * shade
        ax.add_patch(MplPolygon(poly, closed=True, fc=c, ec="#555555", lw=0.5, zorder=zorder))


def panel_3d(ax, p):
    z_top, z_sub, z_gnd = 70, 35, 0
    _slab(ax, p, z_gnd, "#eef2e8", 1, thick=1)          # bottom face of the board
    _draw_geom_iso(ax, kv.ground(p, True), z_gnd, GND, edge="#1d3a24", lw=0.4, zorder=1.5)
    _slab(ax, p, z_sub, "#e4ead9", 3, thick=6)
    _slab(ax, p, z_top, SUB, 5, thick=2)
    _draw_geom_iso(ax, kv.radiator(p), z_top, COPPER, edge=EDGE, lw=0.3, zorder=6)
    W, L = p.W_sub / 2, p.L_sub / 2
    for cx, cy in ((-W, -L), (W, -L), (W, L), (-W, L)):
        a, b = _iso(cx, cy, z_gnd), _iso(cx, cy, z_top)
        ax.plot([a[0], b[0]], [a[1], b[1]], ls=":", color="#777777", lw=0.7, zorder=0.5)
    ax.text(_iso(W, -L, z_top)[0] + 4, _iso(W, -L, z_top)[1] + 8, "Copper radiator\n(top layer)", fontsize=9)
    ax.text(_iso(W, -L, z_sub)[0] + 4, _iso(W, -L, z_sub)[1], "FR-4 substrate\n$\\varepsilon_r$ = 4.4, tan$\\delta$ = 0.02\n"
            f"h = {p.h_sub} mm", fontsize=9)
    ax.text(_iso(W, -L, z_gnd)[0] + 4, _iso(W, -L, z_gnd)[1] - 6, "Copper ground\nwith DGS (bottom)", fontsize=9)
    ax.set_xlim(-70, 105)
    ax.set_ylim(-40, 115)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("(c) 3D Layered View (Exploded)", fontsize=11, fontweight="bold", loc="left")


def panel_evolution(axs, p):
    rad = kv.radiator(p)
    steps = [("Step 1:\nConventional\nCircular Patch", circular_patch(p), None),
             ("Step 2:\nSingle Continuous\nKolam Path", continuous_path(p), None),
             ("Step 3:\nCoupled-Gap\nKnot Radiator", rad, None),
             ("Step 4:\nProposed V2 with DGS\n(partial ground shown)", rad, kv.ground(p, True))]
    for ax, (t, top, gnd) in zip(axs, steps):
        if gnd is not None:
            kg.draw(ax, p, top=None, bottom=gnd)
            ax.add_patch(PathPatch(kg._to_mpl_path(top), fc=COPPER, ec=EDGE, lw=0.3, alpha=0.85, zorder=3))
        else:
            kg.draw(ax, p, top=top)
        ax.axis("off")
        ax.set_title(t, fontsize=9, y=-0.34)


def param_rows(p):
    return [("$W_{sub}$", "Substrate width", p.W_sub), ("$L_{sub}$", "Substrate length", p.L_sub),
            ("$h$", "FR-4 thickness", p.h_sub), ("$W_f$", "Feed width (tuned to 50 Ω port)", p.W_f),
            ("$L_f$", "Feed line length", p.L_f), ("$W_{trace}$", "Radiator trace width", p.W_trace),
            ("$R_{curve}$", "Curvature radius of arms", p.R_curve), ("$s_{band}$", "Double-band strand pitch", p.s_band),
            ("$g_{couple}$", "Inter-arm coupling gap", p.g_couple), ("$L_{center}$", "Central aperture dimension", p.L_center),
            ("$W_{slot}$", "DGS slot width", p.W_slot), ("$L_{dgs}$", "Central DGS slot size", p.L_dgs),
            ("$R_{dgs}$", "Curvature radius of DGS slot", p.R_dgs), ("$d_{dgs}$", "DGS offset", p.dgs_offset),
            ("$L_{gnd}$", "Ground length (0 = full)", p.L_gnd)]


def panel_table(ax, p, perf=None):
    ax.axis("off")
    ax.set_title("(e) Key Parameters (values in mm)", fontsize=11, fontweight="bold", loc="left")
    rows = param_rows(p)
    y = 0.93
    for sym, desc, val in rows:
        ax.text(0.02, y, sym, fontsize=9, transform=ax.transAxes)
        ax.text(0.15, y, ":", fontsize=9, transform=ax.transAxes)
        ax.text(0.19, y, desc, fontsize=9, transform=ax.transAxes)
        ax.text(0.62, y, f"{val:.3f}", fontsize=9, transform=ax.transAxes, ha="right", family="monospace")
        y -= 0.062
    feats = ["Continuous interlocking Kolam-", "inspired geometry (4 alpha loops)", "Controlled coupling gaps",
             "DGS crescent in partial ground", "Fourfold rotational symmetry", "Single-layer FR-4 fabrication"]
    ax.text(0.68, 0.93, "Design features", fontsize=9, fontweight="bold", transform=ax.transAxes)
    yy = 0.86
    for f in feats:
        ax.text(0.68, yy, ("• " if not f.startswith("inspired") else "   ") + f, fontsize=8, transform=ax.transAxes)
        yy -= 0.055
    if perf:
        ax.text(0.68, 0.45, "Simulated (openEMS)", fontsize=9, fontweight="bold", transform=ax.transAxes)
        yy = 0.38
        for line in perf:
            ax.text(0.68, yy, line, fontsize=8, transform=ax.transAxes)
            yy -= 0.055


def perf_lines(d):
    if not d:
        return None
    out = []
    if d.get("band_GHz"):
        out.append(f"-10 dB: {d['band_GHz'][0]:.3f}-{d['band_GHz'][1]:.3f} GHz")
        out.append(f"Bandwidth: {d['bw_MHz']:.0f} MHz")
    out.append(f"Worst S11 in ISM: {d['worst_dB']:.1f} dB")
    out.append(f"Min S11: {d['S11_min_dB']:.1f} dB @ {d['f_min_GHz']:.3f} GHz")
    return out


def sheet(p, out, perf=None, full_ground_note=None):
    fig = plt.figure(figsize=(20, 13.5))
    fig.suptitle("Kolam-Knot Coupled Resonator Antenna (V2)", fontsize=22, fontweight="bold", color="#1b2a4a", y=0.985)
    fig.text(0.5, 0.945, "Guide layout implemented with defined dimensions (2.4 GHz ISM, FR-4)", ha="center", fontsize=14)
    gs = fig.add_gridspec(2, 3, height_ratios=[1.2, 0.8], hspace=0.16, wspace=0.05, left=0.02, right=0.98,
                          top=0.92, bottom=0.03)
    panel_top(fig.add_subplot(gs[0, 0]), p)
    panel_bottom(fig.add_subplot(gs[0, 1]), p, full_ground_note)
    panel_3d(fig.add_subplot(gs[0, 2]), p)
    sub = gs[1, 0:2].subgridspec(1, 4, wspace=0.08)
    axs = [fig.add_subplot(sub[0, i]) for i in range(4)]
    panel_evolution(axs, p)
    axs[0].text(0, 1.08, "(d) Design Evolution", fontsize=11, fontweight="bold", transform=axs[0].transAxes)
    panel_table(fig.add_subplot(gs[1, 2]), p, perf)
    fig.savefig(out, dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    src = sys.argv[1] if len(sys.argv) > 1 else None
    out_dir = Path(sys.argv[2]) if len(sys.argv) > 2 else HERE / "fig_v2"
    out_dir.mkdir(parents=True, exist_ok=True)
    p = load_params(src)
    d = json.loads(Path(src).read_text()) if src and Path(src).exists() else {}
    fgc = d.get("full_ground_comparison")
    note = (f"Full-ground comparison (same dimensions): S11 min {fgc['S11_min_dB']:.1f} dB,\nno -10 dB band "
            "-> full ground cannot cover the ISM band." if fgc else None)
    sheet(p, out_dir / "V2_guide_layout_sheet.png", perf_lines(d.get("verified")), note)
    print("saved", out_dir / "V2_guide_layout_sheet.png")
