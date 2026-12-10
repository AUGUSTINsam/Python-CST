"""Surface-current plots from an openEMS frequency-domain current-density dump (dump_type 13, HDF5).
Usage: python plot_currents.py <Jt_top.h5> <out.png> [param=value ...]
Also writes <out dir>/current_shares.json: the share of the surface current on each copper section
(driven half, parasitic half, centre links) at every dumped frequency.
"""
import json
from pathlib import Path
from shapely.geometry import Point
from shapely import prepared
import sys

import h5py
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import PathPatch  # noqa: E402

import kolam_geometry as kg  # noqa: E402

path, out = sys.argv[1], sys.argv[2]
p = kg.KolamParams(**{k: float(v) for k, v in (a.split("=") for a in sys.argv[3:])})
top, _ = kg.stage3_knot(p)

f = h5py.File(path, "r")
x, y = f["Mesh/x"][:] * 1e3, f["Mesh/y"][:] * 1e3  # metres -> mm
groups = sorted(f["FieldData/FD"].keys(), key=lambda s: int(s[1:]))
fig, axes = plt.subplots(1, len(groups), figsize=(5.0 * len(groups), 5.2), squeeze=False)
axes = axes[0]
# copper sections: the piece touching the feed is the driven half; the other large one is the parasitic half
pieces = sorted(getattr(top, "geoms", [top]), key=lambda g: -g.area)
feed_pt = Point(0, -p.L_sub / 2 + 0.5)
names = {}
for g in pieces:
    if g.buffer(0.01).contains(feed_pt) or g.distance(feed_pt) < 0.1:
        names[id(g)] = "driven half (feed side)"
rest = [g for g in pieces if id(g) not in names]
if rest:
    names[id(rest[0])] = "parasitic half (gap-coupled)"
for g in rest[1:]:
    names[id(g)] = "centre links"
xc, yc = (x[:-1] + x[1:]) / 2, (y[:-1] + y[1:]) / 2
XX, YY = np.meshgrid(xc, yc, indexing="ij")
area = np.outer(np.diff(x), np.diff(y))
masks = {}
for g in pieces:
    pg = prepared.prep(g)
    mk = np.array([pg.contains(Point(a, b)) for a, b in zip(XX.ravel(), YY.ravel())]).reshape(XX.shape)
    masks.setdefault(names[id(g)], np.zeros_like(mk))
    masks[names[id(g)]] |= mk
shares = {}
for ax, g in zip(np.atleast_1d(axes), groups):
    ds = f[f"FieldData/FD/{g}"]
    data = ds[()]
    if data.dtype.names:  # complex stored as compound (real, imag)
        data = data["real"] + 1j * data["imag"]
    elif f"FieldData/FD/{g}_imag" in f:
        data = data + 1j * f[f"FieldData/FD/{g}_imag"][()]
    J = np.sqrt(np.abs(data[0, :, :, 0]) ** 2 + np.abs(data[1, :, :, 0]) ** 2)  # (x, y)
    Jc = J[: len(xc), : len(yc)] if J.shape[0] > len(xc) else J
    if Jc.shape == XX.shape:
        tot = {k: float((Jc * area * m).sum()) for k, m in masks.items()}
        S = sum(tot.values())
        shares[f"{ds.attrs['frequency'] / 1e9:.2f} GHz"] = {k: round(100 * v / S, 1) for k, v in tot.items()}
    JdB = 20 * np.log10(J / J.max() + 1e-12)
    im = ax.pcolormesh(x, y, JdB.T, cmap="inferno", vmin=-30, vmax=0, shading="auto")
    ax.add_patch(PathPatch(kg._to_mpl_path(top), facecolor="none", edgecolor="white", lw=0.5))
    ax.axhline(-p.L_sub / 2 + p.L_gnd, color="#7fd1ff", lw=0.8, ls="--")
    ax.set_aspect("equal")
    ax.set_xlim(-p.W_sub / 2, p.W_sub / 2)
    ax.set_ylim(-p.L_sub / 2, p.L_sub / 2)
    ax.set_title(f"{ds.attrs['frequency'] / 1e9:.2f} GHz", fontsize=11)
    ax.set_xlabel("x (mm)")
fig.colorbar(im, ax=axes, shrink=0.8, label="|J| (dB, normalized per frequency)")
fig.suptitle("Kolam-Knot antenna: surface current magnitude on the radiator  "
             "(white = copper outline, dashed = top of partial ground)", fontsize=11)
fig.savefig(out, dpi=150, bbox_inches="tight")

(Path(out).parent / "current_shares.json").write_text(json.dumps(shares, indent=2))
print(json.dumps(shares, indent=2))
