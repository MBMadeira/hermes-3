"""Te and density of island model runs against the helium beam, with its error bars and program numbers.

    python3 plot_profiles.py out.png [--low label=run ...] [--high label=run ...]

run: a directory with BOUT.dmp.0.nc, and grid.nc in it or run:path/to/grid.nc. One process.
"""
import argparse

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import measured
from model import on_beam

COLOURS = ["#257de0", "#6a4ce2", "#9c9c9c", "#00b894"]
p = argparse.ArgumentParser()
p.add_argument("out")
for d in measured.MEASURED:
    p.add_argument(f"--{d}", nargs="*", default=[], metavar="label=run")
o = p.parse_args()
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.edgecolor": "#9c9c9c",
                     "text.color": "#191919", "axes.labelcolor": "#555", "xtick.color": "#555", "ytick.color": "#555"})
rows = [d for d in measured.MEASURED if getattr(o, d)]
fig, axes = plt.subplots(len(rows), 2, figsize=(11.4, 3.9 * len(rows)), constrained_layout=True, sharex=True, squeeze=False)
r = np.linspace(0.5, 8.3, 170)
for row, d in zip(axes, rows):
    for ax, q, name in zip(row, ("Te", "n"), ("$T_e$ [eV]", "Density [10$^{18}$ m$^{-3}$]")):
        measured.errorbar(ax, d, q, color="#f47230", zorder=1)
        top = np.nanmax(measured.MEASURED[d][q][2])
        for item, colour in zip(getattr(o, d), COLOURS):
            text, run = item.split("=", 1)
            run, _, grid = run.partition(":")
            k = 0 if q == "Te" else 1
            profile = on_beam(run, grid or f"{run}/grid.nc", r)[k]
            points = on_beam(run, grid or f"{run}/grid.nc")[k]
            ax.plot(r, profile, color=colour, lw=2.2, label="%s (%d of %d points inside)" % (text, *measured.inside(d, q, points)))
            top = max(top, profile.max())
        ax.set(xlim=(0, 8.5), ylim=(0, 1.42 * top), ylabel=name)
        ax.set_title({"low": "Low density", "medium": "Medium density", "high": "High density"}[d], loc="left", fontweight="bold", fontsize=10.5)
        ax.axvline(5.45, ymax=0.74, color="#ccc", lw=0.8, zorder=0)
        ax.axvspan(7.63, 8.31, ymax=0.74, color="#eef4fc", zorder=-1, lw=0)  # beam_view.py
        ax.axvspan(8.31, 8.5, ymax=0.74, color="#444", lw=0)
        ax.text(5.4, 0.03 * top, "O-point", ha="right", fontsize=8.5, color="#777")
        ax.text(7.97, 0.03 * top, "shadow", ha="center", fontsize=8, color="#777")
        ax.legend(frameon=False, fontsize=8.8, loc="upper right", ncols=1)
for ax in axes[-1]:
    ax.set_xlabel("$r-r_{sep}$ [cm]")
fig.savefig(o.out, dpi=150)
