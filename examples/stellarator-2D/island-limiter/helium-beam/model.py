"""Model profiles along the helium beam"""
import os

import numpy as np
from netCDF4 import Dataset
from scipy.interpolate import RegularGridInterpolator

from measured import R_BEAM

here = os.path.dirname(os.path.abspath(__file__))


def last(D, name):
    """Last output of a variable, without guard cells. [y] for the runs of make_case.py"""
    t = np.ma.filled(D["t_array"][:], np.nan)
    v = np.ma.filled(D[name][np.where(np.abs(t) < 1e20)[0][-1]], np.nan).squeeze()
    return v[2:-2, 2:-2]


def on_beam(run, grid, r=R_BEAM):
    """Te [eV] and n [1e18 m^-3] on the helium beam. In the hole at the O-point: linear"""
    b = np.loadtxt(f"{here}/beam_view.txt")
    with Dataset(f"{run}/BOUT.dmp.0.nc") as D, Dataset(grid) as G:
        n, T = last(D, "Nd+") * 10, last(D, "Pe") / last(D, "Nd+") * 100
        rho = np.array(G["rho"][2:-2])
    y = (np.arange(-1, n.shape[1] + 1) + 0.5) * 2 * np.pi / n.shape[1]

    def sample(q, r):
        u, v = np.interp(r, b[:, 0], b[:, 1]), np.interp(r, b[:, 0], b[:, 2])
        radius = np.clip(np.hypot(u, np.sin(np.pi * v / 2)), rho[0], rho[-1])
        f = RegularGridInterpolator((rho, y), np.c_[q[:, -1:], q, q[:, :1]])
        return f(np.c_[radius, np.mod(np.arctan2(v, u), 2 * np.pi)])

    fine = b[np.hypot(b[:, 1], np.sin(np.pi * b[:, 2] / 2)) < rho[0], 0]
    hole = np.array([fine[0] - 0.05, fine[-1] + 0.05])
    return [np.where((r > hole[0]) & (r < hole[1]), np.interp(r, hole, sample(q, hole)), sample(q, r)) for q in (T, n)]
