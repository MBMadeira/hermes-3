"""Te and density of island model runs against the two triple probes of probes.py.

    python3 plot_probes.py out.png label=run [label=run ...]

run: a directory with BOUT.dmp.0.nc and grid.nc, of a case with --field reversed. +run: a run with forward field,
of which the mirror image is taken. The first run is also shown as a map with the paths of the helium beam and of the probes.
"""
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from netCDF4 import Dataset

import probes
from model import read

COLOURS = ["#257de0", "#6a4ce2", "#9c9c9c"]  # As in plot_profiles.py
here = probes.here
out, items = sys.argv[1], [a.rsplit("=", 1) for a in sys.argv[2:]]
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#9c9c9c",
                     "text.color": "#191919", "axes.labelcolor": "#555", "xtick.color": "#555", "ytick.color": "#555"})
fig = plt.figure(figsize=(13.2, 7.0), constrained_layout=True)
grid = fig.add_gridspec(2, 3, width_ratios=[1.0, 1.15, 1.15])

run = items[0][1].lstrip("+")
with Dataset(f"{run}/grid.nc") as G:
    rho, shadow = np.array(G["rho"][2:-2]), np.array(G["shadow_inv_length"][2:-2])
n = read(run)[1]
if items[0][1].startswith("+"):
    n = n[:, ::-1]
theta = (np.arange(n.shape[1] + 1) + 0.5) * 2 * np.pi / n.shape[1]
u = rho[:, None] * np.cos(theta)
v = 2 / np.pi * np.arcsin(rho[:, None] * np.sin(theta))
close = lambda q: np.c_[q, q[:, :1]]
ax = fig.add_subplot(grid[:, 0])
levels = np.linspace(0, np.ceil(n.max() / 5) * 5, 21)
m = ax.contourf(v, u, close(n), levels, cmap="Blues")
ax.contour(v, u, close(shadow / shadow.max()), [0.5], colors="#444", linewidths=1.2, linestyles="--")
beam = np.loadtxt(f"{here}/beam_view.txt")
ax.plot(beam[:, 2], beam[:, 1], color="#f47230", lw=2.5)
for k in (1, 3):
    r, a, b = probes.VIEW[:, 0], probes.VIEW[:, k], probes.VIEW[:, k + 1]
    ok = np.isfinite(a) & (r > np.nanmin(np.where(a < -0.8, r, np.nan)) + (0.01 if k == 3 else 0.02)) & (abs(a) < 0.95)
    ax.plot(b[ok], a[ok], color="#191919", lw=2)
for text, to, at in (("upper probe", (-0.31, 0.72), (-0.98, 0.92)), ("lower probe", (-0.17, 0.82), (-0.98, 1.0)),
                     ("helium beam", (-0.01, 0.54), (0.48, 0.92))):
    ax.annotate(text, to, at, fontsize=9, va="center", arrowprops=dict(arrowstyle="-", color="#777", shrinkA=1, shrinkB=0))
ax.set(xlabel="v (angle from the O-point towards the X-points)", ylabel="u  (core side: bottom, wall side: top)", xlim=(-1, 1), ylim=(-1.02, 1.08))
ax.set_title(f"Density of the model\n({items[0][0]}); dashed: shadow", loc="left", fontweight="bold", fontsize=10.5)
fig.colorbar(m, ax=ax, orientation="horizontal", label="10$^{18}$ m$^{-3}$", shrink=0.9)

for i, probe in enumerate(("upper", "lower")):
    for j, (name, top) in enumerate((("$T_e$ [eV]", 55), ("Density [10$^{18}$ m$^{-3}$]", 48))):
        ax = fig.add_subplot(grid[i, 1 + j])
        R = probes.R[probe] * 100
        for (label, data), style in zip(probes.PROBES.items(), ("o-", "s--")):
            ax.plot(R, data[probe][j], style, color="#f47230", ms=4.5, lw=1.1, mfc="#f47230" if style == "o-" else "w", label=f"probe, {label}")
        for (label, r), colour in zip(items, COLOURS):
            got = probes.on_probe(r.lstrip("+"), f"{r.lstrip('+')}/grid.nc", probe, mirror=r.startswith("+"))
            ax.plot(got[0] * 100, got[j + 1], color=colour, lw=2.2, label=label)
        ax.set(xlim=(R[0] - 0.3, R[-1] + 0.1), ylim=(0, top), ylabel=name, xlabel="R [cm]")
        ax.set_title(f"{probe.capitalize()} probe", loc="left", fontweight="bold", fontsize=10.5)
        if i == 0:
            ax.legend(frameon=False, fontsize=8.5, loc="upper right")
fig.savefig(out, dpi=150)
