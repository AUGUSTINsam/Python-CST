"""Re-plot radiation patterns from a *_patterns.csv file with broadside (+z, theta = 0) at the top.
Usage: python plot_patterns.py sweep/base_patterns.csv out.png "title"
"""
import sys

import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

d = np.loadtxt(sys.argv[1], delimiter=",", skiprows=1)
freqs = sorted(set(d[:, 0]))
fig, axes = plt.subplots(1, len(freqs), subplot_kw={"projection": "polar"}, figsize=(4.3 * len(freqs), 4.6))
axes = np.atleast_1d(axes)
for ax, f in zip(axes, freqs):
    for ph, name, c in ((0.0, "xz plane (phi = 0)", "#1f4e9a"), (90.0, "yz plane (phi = 90, feed axis)", "#c0392b")):
        s = d[(d[:, 0] == f) & (d[:, 1] == ph)]
        ax.plot(np.radians(s[:, 2]), np.clip(s[:, 3], -25, None), color=c, lw=1.6, label=name)
    peak = d[d[:, 0] == f][:, 3].max()
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    ax.set_rlim(-25, max(5, np.ceil(peak) + 1))
    ax.set_title(f"{f:.2f} GHz (peak directivity {peak:.1f} dBi)", fontsize=9)
    ax.tick_params(labelsize=7)
h, l = axes[0].get_legend_handles_labels()
fig.legend(h, l, loc="lower center", ncol=2, fontsize=8, frameon=False)
fig.suptitle(sys.argv[3] if len(sys.argv) > 3 else "Directivity patterns (dBi)", fontsize=11)
fig.tight_layout(rect=(0, 0.06, 1, 0.90))
fig.savefig(sys.argv[2], dpi=150)
