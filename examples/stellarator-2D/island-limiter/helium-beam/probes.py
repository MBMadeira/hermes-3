"""Triple probes of the multi-purpose manipulator of W7-X, standard configuration, reversed field.

Killer et al., Nucl. Fusion 65 (2025) 056026, Fig. 11, read from the figure: line integral 8e19 m^-2 (6e19 m^-3 over
1.33 m), the same day, field direction and density as the high density programs of the helium beam. R [m], Te [eV], n [1e18 m^-3].
In one of the two the ion current of other pins of the head was not biased. That changes Te in the middle of the island, and
the authors trust it more. There are no error bars; the two profiles show the spread.
"""
import os

import numpy as np

from model import at

here = os.path.dirname(os.path.abspath(__file__))
R = {"upper": np.array([6.058, 6.060, 6.062, 6.065, 6.068, 6.071, 6.074, 6.077, 6.080, 6.083, 6.086, 6.089, 6.092, 6.095,
                        6.098, 6.101, 6.105, 6.110]),
     "lower": np.array([6.029, 6.031, 6.034, 6.037, 6.040, 6.043, 6.046, 6.049, 6.052, 6.055, 6.058, 6.061, 6.064, 6.067,
                        6.070, 6.073, 6.076, 6.080])}
PROBES = {
    "3.4 MW": dict(
        upper=(np.array([25, 23.3, 24, 24.5, 27.3, 26.3, 26.4, 26.7, 24.7, 22, 18.5, 17.8, 17.5, 11.5, 11, 9.3, 7.5, 6.5]),
               10 * np.array([2.65, 2.3, 2.35, 2.0, 1.95, 1.72, 1.65, 1.7, 1.5, 1.25, .85, .7, .5, .32, .23, .14, .05, .02])),
        lower=(np.array([29, 33.5, 34, 32, 27, 28.9, 25.5, 23.5, 23, 18.5, 17.5, 25.8, 20.5, 13.8, 12.6, 10.2, 9.4, 8.9]),
               10 * np.array([2.8, 2.9, 2.2, 1.95, 1.6, 1.55, 1.6, 1.8, 2.0, 1.65, 1.45, 1.3, .85, .57, .37, .22, .13, .08]))),
    "4.5 MW, other pins biased": dict(
        upper=(np.array([20, 21, 22, 17.5, 12.5, 10, 10.8, 11.2, 11.2, 19.5, 22.5, 20.8, 18, 14, 13.5, 10.5, 8.5, 6.8]),
               10 * np.array([3.0, 2.6, 1.85, 1.6, 1.9, 2.35, 2.1, 1.95, 1.42, 1.5, .85, .63, .47, .34, .24, .14, .06, .02])),
        lower=(np.array([29.3, 26, 23, 14.5, 13, 16.5, 15, 20, 24, 24, 23, 29.5, 25, 15, 13.3, 11.5, 9.7, 9.2]),
               10 * np.array([3.2, 2.7, 2.3, 2.4, 2.3, 1.75, 1.75, 1.7, 2.4, 2.15, 1.85, 1.5, 1.12, .7, .5, .33, .2, .1])))}
VIEW = np.loadtxt(f"{here}/probe_view.txt")


def on_probe(run, grid, probe, mirror=False):
    """R [m], Te [eV] and n [1e18 m^-3] of a run at the upper or lower probe, inside the island.
    mirror: for a run without --field reversed. The model is symmetric, so the other field is v -> -v"""
    k = {"upper": 1, "lower": 3}[probe]
    r, u, v = VIEW[:, 0], VIEW[:, k], VIEW[:, k + 1]
    first = np.nanargmin(np.where(r < {"upper": 6.055, "lower": 6.025}[probe], u, np.nan))  # Separatrix of the core
    ok = np.isfinite(u) & (np.arange(len(r)) >= first)
    return r[ok], *at(run, grid, u[ok], -v[ok] if mirror else v[ok])
