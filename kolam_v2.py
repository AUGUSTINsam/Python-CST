"""Guide-layout V2 geometry: Kolam-Knot Coupled Resonator Antenna drawn after the guide's sample figure.

The guide's figure gives parameter names only ("Not to Scale"), so the strand coordinates are defined here
from a small set of parameters. Construction (fourfold rotational symmetry, as listed in the figure's
"Design Features"):

  * Four ring lobes of centreline radius R_curve, centred on the +y, -x, -y and +x axes at distance D_lobe.
  * Between neighbouring lobes runs a "double band": two parallel straight strands (pitch s_band) along
    the sides of a central diamond. The inner strands bound the central aperture, whose vertex-to-vertex
    size is L_center. Each band leaves one ring and runs to the next lobe counter-clockwise:
    top -> left -> bottom -> right -> top (pinwheel, as in the figure).
  * The inner strand of each band joins the next ring (continuous kolam line). The outer strand stops
    g_couple short of the next ring (open coupled resonator, the figure's g_couple).
  * Alignment: the whole knot is rotated by align_deg (about -5 deg) about the board centre so all four ring
    centres lie exactly on the board's x and y centre lines. The feed, the bottom ring and the DGS crescents
    are then centred on each other and on the board.
  * Feed: line of width W_f on the board centre line, from the bottom ring to the board edge (length L_f).
  * Ground (bottom): full ground (L_gnd = 0, as in the guide's panel b) with the offset complementary DGS:
    four crescents opening toward the centre (radius R_dgs, max width W_slot, pushed dgs_offset beyond the
    ring centres) and a concave diamond of tip-to-tip size L_dgs in the centre.

Every vertex of the layout follows from the parameters below; strand_coordinates() lists the centreline
coordinates of each strand (mm), which are the numbers to quote for the drawing.
"""
from __future__ import annotations

import json
import math
import sys
from dataclasses import asdict, dataclass
from pathlib import Path

from shapely.affinity import rotate
from shapely.geometry import LineString, MultiPolygon, Point, Polygon, box
from shapely.ops import unary_union

LOBES = (("top", 90.0), ("left", 180.0), ("bottom", 270.0), ("right", 0.0))  # counter-clockwise order


@dataclass
class V2Params:
    W_sub: float = 73.039
    L_sub: float = 73.039
    h_sub: float = 1.6
    W_f: float = 3.08         # 50-ohm microstrip on FR-4 1.6 mm (Hammerstad)
    W_trace: float = 1.588    # radiator trace width
    R_curve: float = 8.0      # centreline radius of each ring lobe
    L_center: float = 14.75   # central aperture, vertex to vertex between the inner strand edges
    s_band: float = 3.2       # centre-to-centre pitch of the two strands of a band
    g_couple: float = 0.673   # coupling gap: at each crossing cut and at each open strand end
    W_slot: float = 3.5       # DGS crescent maximum width
    L_dgs: float = 12.0       # central DGS concave diamond, tip to tip
    R_dgs: float = 10.0       # DGS crescent arc radius
    dgs_offset: float = 0.0   # crescent centres sit this far beyond the ring centres
    L_gnd: float = 0.0        # 0 = full ground (guide panel b)
    arc_res: int = 64

    @property
    def V(self):
        """Vertex half-diagonal of the band midlines (the diamond the double bands run along)."""
        return self.L_center / 2 + math.sqrt(2) * (self.s_band / 2 + self.W_trace / 2)

    @property
    def ring_centre_raw(self):
        """Construction frame: the top ring is tangent to the outer strand of the upper-left band and to the
        inner strand of the upper-right band, which puts its centre sqrt(2)*s_band/2 left of the y axis."""
        return (-math.sqrt(2) * self.s_band / 2, self.V + math.sqrt(2) * self.R_curve)

    @property
    def align_deg(self):
        """Rotation applied to the whole knot so all four ring centres lie exactly on the x and y axes
        (board centre lines): the feed, the bottom ring and the DGS crescents are then concentric/centred."""
        x, y = self.ring_centre_raw
        return -math.degrees(math.atan2(-x, y))

    @property
    def D_lobe(self):
        return math.hypot(*self.ring_centre_raw)

    @property
    def ring_centre_top(self):
        return (0.0, self.D_lobe)

    @property
    def feed_x(self):
        return 0.0                               # feed on the board centre line

    @property
    def L_f(self):
        return self.L_sub / 2 - (self.D_lobe + self.R_curve)


def _u(deg):
    r = math.radians(deg)
    return math.cos(r), math.sin(r)


class GeometryError(ValueError):
    pass


S2 = math.sqrt(2)


def _line_pt(c, n, t, u):
    return (c * n[0] + t * u[0], c * n[1] + t * u[1])


def _lobe_top(p: V2Params):
    """Top lobe as an alpha loop. Returns centrelines: tail_a (outer strand of the upper-left band, running
    down-left to the left lobe), ring arc, tail_b (inner strand of the upper-right band, running down-right
    to the right aperture vertex), and the crossing point X where the two tails cross below the ring."""
    R, W, a, g = p.R_curve, p.W_trace, p.s_band / 2, p.g_couple
    C = p.ring_centre_raw
    # upper-left band: unit normal pointing away from the centre, direction of travel down-left
    nUL, uUL = (-1 / S2, 1 / S2), (-1 / S2, -1 / S2)
    nUR, uUR = (1 / S2, 1 / S2), (1 / S2, -1 / S2)
    cA = p.V / S2 + a        # tail_a line: points q with q.nUL = cA
    cB = p.V / S2 - a        # tail_b line: points q with q.nUR = cB
    # tangent points: feet of the perpendiculars from the ring centre
    T1 = (C[0] - R * nUL[0], C[1] - R * nUL[1])
    T2 = (C[0] - R * nUR[0], C[1] - R * nUR[1])
    for T, n, c in ((T1, nUL, cA), (T2, nUR, cB)):
        if abs(T[0] * n[0] + T[1] * n[1] - c) > 1e-6:
            raise GeometryError("ring not tangent to strands")
    # tail_a end: stop g short of the left ring copper (left ring = top ring rotated +90 deg)
    Cl = (-C[1], C[0])
    dx, dy = T1[0] - Cl[0], T1[1] - Cl[1]
    rr = R + W + g
    bq = dx * uUL[0] + dy * uUL[1]
    disc = bq * bq - (dx * dx + dy * dy - rr * rr)
    if disc < 0:
        raise GeometryError("outer strand misses the next ring")
    tA = -bq - math.sqrt(disc)
    # tail_b end: flat end g short of the right lobe's inner strand (line q.nLR = cB, perpendicular to tail_b)
    nLR = (1 / S2, -1 / S2)
    # q = T2 + t uUR ; q.nLR = cB - (W/2 + g)
    tB = (cB - W / 2 - g - (T2[0] * nLR[0] + T2[1] * nLR[1])) / (uUR[0] * nLR[0] + uUR[1] * nLR[1])
    if tA < 3 * W or tB < 3 * W:
        raise GeometryError("band too short")
    tail_a = LineString([(T1[0] + tA * uUL[0], T1[1] + tA * uUL[1]), T1])   # travels up-right into the ring
    tail_b = LineString([T2, (T2[0] + tB * uUR[0], T2[1] + tB * uUR[1])])
    # ring: from T1 turning counter-clockwise 270 deg to T2
    th1 = math.atan2(T1[1] - C[1], T1[0] - C[0])
    m = int(p.arc_res * 3)
    ring = LineString([(C[0] + R * math.cos(th1 + 1.5 * math.pi * i / m),
                        C[1] + R * math.sin(th1 + 1.5 * math.pi * i / m)) for i in range(m + 1)])
    if math.dist(ring.coords[-1], T2) > 1e-6:
        raise GeometryError("ring does not close on the second tangent point")
    # make the true copper-to-copper gap equal g_couple at both open ends (strands meet obliquely, so the
    # corner of a flat end is closer than its centre): pull each end back until the gap is >= g_couple.
    ring_cu = ring.buffer(W / 2, resolution=24)
    # the next lobe's copper near the left vertex: its ring and its own outer strand, which crosses this one
    # (second weave crossing of each band junction; the open end stops g_couple short of it)
    full_a = LineString([(T1[0] + tA * uUL[0], T1[1] + tA * uUL[1]), T1])
    left_ring_cu = unary_union([rotate(ring_cu, 90, origin=(0, 0)),
                                rotate(full_a, 90, origin=(0, 0)).buffer(W / 2, cap_style="flat")])
    def gap_a(tt):
        seg = LineString([(T1[0] + tt * uUL[0], T1[1] + tt * uUL[1]), T1])
        return seg.buffer(W / 2, cap_style="flat").distance(left_ring_cu)
    while gap_a(tA) < g - 1e-3 and tA > 3 * W:
        tA -= 0.005
    tail_a = LineString([(T1[0] + tA * uUL[0], T1[1] + tA * uUL[1]), T1])
    # right lobe's tail_b (copper of the strand along the lower-right inner line)
    tail_b_right = rotate(LineString([T2, (T2[0] + tB * uUR[0], T2[1] + tB * uUR[1])]), -90, origin=(0, 0))
    def gap_b(tt):
        seg = LineString([T2, (T2[0] + tt * uUR[0], T2[1] + tt * uUR[1])])
        return seg.buffer(W / 2, cap_style="flat").distance(tail_b_right.buffer(W / 2, cap_style="flat"))
    while gap_b(tB) < g - 1e-3 and tB > 3 * W:
        tB -= 0.005
    tail_b = LineString([T2, (T2[0] + tB * uUR[0], T2[1] + tB * uUR[1])])
    if tA <= 3 * W or tB <= 3 * W:
        raise GeometryError("band too short")
    X = tail_a.intersection(tail_b)
    if X.is_empty:
        raise GeometryError("tails do not cross")
    return {"tail_a": tail_a, "ring": ring, "tail_b": tail_b, "X": X}


def strands(p: V2Params):
    """Centrelines of all strands, keyed like "top_ring", "left_tail_a" ..."""
    base = _lobe_top(p)
    out = {}
    for k, (name, _) in enumerate(LOBES):
        for key in ("tail_a", "ring", "tail_b"):
            out[f"{name}_{key}"] = rotate(base[key], 90 * k + p.align_deg, origin=(0, 0))
    return out


def crossings(p: V2Params):
    X = _lobe_top(p)["X"]
    return {name: [round(c, 3) for c in rotate(X, 90 * k + p.align_deg, origin=(0, 0)).coords[0]]
            for k, (name, _) in enumerate(LOBES)}


def feed(p: V2Params):
    y_attach = -(p.D_lobe + p.R_curve)
    return box(p.feed_x - p.W_f / 2, -p.L_sub / 2, p.feed_x + p.W_f / 2, y_attach + p.W_trace / 4)


def radiator(p: V2Params):
    """Copper of the top layer. Each lobe: tail_a + ring + tail_b buffered to W_trace. At the crossing below
    the ring, tail_a passes over and tail_b is cut, leaving g_couple either side (single-layer weave)."""
    base = _lobe_top(p)
    W, g = p.W_trace / 2, p.g_couple
    over = unary_union([base["tail_a"].buffer(W, cap_style="flat", resolution=24),
                        base["ring"].buffer(W, resolution=24)])
    local = base["tail_a"].intersection(base["X"].buffer(4 * p.W_trace))
    cutter = local.buffer(W + g, cap_style="flat")
    under = base["tail_b"].buffer(W, cap_style="flat", resolution=24).difference(cutter)
    lobe = unary_union([over, under])
    pieces = [rotate(lobe, 90 * k + p.align_deg, origin=(0, 0)) for k in range(4)]
    pieces.append(feed(p))
    return unary_union(pieces)


def dgs_slots(p: V2Params):
    D = p.D_lobe + p.dgs_offset
    slots = []
    for _, ang in LOBES:
        ux, uy = _u(ang)
        outer = Point(D * ux, D * uy).buffer(p.R_dgs, resolution=p.arc_res)
        inner = Point((D - p.W_slot) * ux, (D - p.W_slot) * uy).buffer(p.R_dgs, resolution=p.arc_res)
        slots.append(outer.difference(inner))
    a, q = p.L_dgs / 2, 0.7                            # concave diamond |x|^q + |y|^q = a^q
    pts = []
    for i in range(360):
        t = 2 * math.pi * i / 360
        c, s = math.cos(t), math.sin(t)
        pts.append((a * math.copysign(abs(c) ** (2 / q), c), a * math.copysign(abs(s) ** (2 / q), s)))
    slots.append(Polygon(pts))
    return unary_union(slots)


def ground_outline(p: V2Params):
    top = p.L_sub / 2 if p.L_gnd <= 0 else -p.L_sub / 2 + p.L_gnd
    return box(-p.W_sub / 2, -p.L_sub / 2, p.W_sub / 2, top)


def ground(p: V2Params, with_dgs=True):
    g = ground_outline(p)
    return g.difference(dgs_slots(p)) if with_dgs else g


def check(p: V2Params):
    try:
        rad = radiator(p)
    except GeometryError as e:
        return [f"FAIL: {e}"]
    msgs = []
    sub = box(-p.W_sub / 2, -p.L_sub / 2, p.W_sub / 2, p.L_sub / 2)
    if not sub.buffer(1e-6).contains(rad):
        msgs.append("FAIL: radiator extends beyond the substrate")
    if not sub.buffer(-0.5).contains(dgs_slots(p)):
        msgs.append("FAIL: DGS slots reach the ground-plane edge")
    if p.s_band - p.W_trace < 0.5:
        msgs.append("FAIL: gap between band strands below 0.5 mm (etching tolerance and mesh resolution)")
    if p.g_couple < 0.5:
        msgs.append("FAIL: g_couple below 0.5 mm (etching tolerance and mesh resolution)")
    if p.W_trace < 0.3:
        msgs.append("WARN: feature below 0.2 mm gap / 0.3 mm trace")
    if p.W_slot >= p.R_dgs:
        msgs.append("FAIL: W_slot must be smaller than R_dgs")
    parts = list(rad.geoms) if isinstance(rad, MultiPolygon) else [rad]
    if len(parts) != 8:
        msgs.append(f"FAIL: expected 8 copper sections (4 loops + 4 cut strands), got {len(parts)}")
    if p.L_f <= 1.0:
        msgs.append("FAIL: no room for the feed line")
    if not [m for m in msgs if m.startswith(("FAIL", "WARN"))]:
        msgs.insert(0, "OK")
    return msgs


def valid(p: V2Params):
    return not [m for m in check(p) if m.startswith("FAIL")]


def strand_coordinates(p: V2Params, ring_points=9):
    """Centreline coordinates (mm) of every strand: start/end points of straight strands and sample
    points along each ring arc. These are the numbers quoted in the design tables."""
    rep = {}
    for name, g in strands(p).items():
        c = list(g.coords)
        if name.endswith("ring"):
            step = max(1, (len(c) - 1) // (ring_points - 1))
            c = c[::step] + ([c[-1]] if (len(c) - 1) % step else [])
        rep[name] = [[round(x, 3), round(y, 3)] for x, y in c]
    return rep


def report(p: V2Params):
    rad = radiator(p)
    return {
        "parameters_mm": {k: v for k, v in asdict(p).items() if k != "arc_res"},
        "derived_mm": {"band_vertex_V": round(p.V, 3), "ring_centre_distance": round(p.D_lobe, 3),
                       "feed_x": round(p.feed_x, 3), "feed_length_L_f": round(p.L_f, 3),
                       "radiator_extent": round(2 * (p.D_lobe + p.R_curve + p.W_trace / 2), 3),
                       "knot_rotation_deg": round(p.align_deg, 3),
                       "copper_area_mm2": round(rad.area, 1)},
        "ring_centres_mm": {name: [round(c, 3) for c in rotate(Point(p.ring_centre_top), 90 * k, origin=(0, 0)).coords[0]]
                            for k, (name, _) in enumerate(LOBES)},
        "crossings_mm": crossings(p),
        "strand_centrelines_mm": strand_coordinates(p),
        "checks": check(p),
    }


if __name__ == "__main__":
    p = V2Params()
    print(json.dumps(report(p)["derived_mm"], indent=1), check(p))
