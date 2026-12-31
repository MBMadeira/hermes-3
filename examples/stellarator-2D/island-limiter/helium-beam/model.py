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


def sampler(run, grid):
    """Radius of the inner edge of the grid, and a function: field, u, v -> values"""
    with Dataset(grid) as G:
        rho = np.array(G["rho"][2:-2])

    def sample(q, u, v):
        y = (np.arange(-1, q.shape[1] + 1) + 0.5) * 2 * np.pi / q.shape[1]
        radius = np.clip(np.hypot(u, np.sin(np.pi * v / 2)), rho[0], rho[-1])
        f = RegularGridInterpolator((rho, y), np.c_[q[:, -1:], q, q[:, :1]])
        return f(np.c_[radius, np.mod(np.arctan2(v, u), 2 * np.pi)])

    return rho[0], sample


def read(run):
    """Te [eV] and n [1e18 m^-3]"""
    with Dataset(f"{run}/BOUT.dmp.0.nc") as D:
        return last(D, "Pe") / last(D, "Nd+") * 100, last(D, "Nd+") * 10


def at(run, grid, u, v):
    """Te [eV] and n [1e18 m^-3] at points (u, v) of the island"""
    _, sample = sampler(run, grid)
    return [sample(q, u, v) for q in read(run)]


def on_beam(run, grid, r=R_BEAM):
    """Te [eV] and n [1e18 m^-3] on the helium beam. In the hole at the O-point: linear"""
    b = np.loadtxt(f"{here}/beam_view.txt")
    edge, sample = sampler(run, grid)

    def along(q, r):
        return sample(q, np.interp(r, b[:, 0], b[:, 1]), np.interp(r, b[:, 0], b[:, 2]))

    fine = b[np.hypot(b[:, 1], np.sin(np.pi * b[:, 2] / 2)) < edge, 0]
    hole = np.array([fine[0] - 0.05, fine[-1] + 0.05])
    return [np.where((r > hole[0]) & (r < hole[1]), np.interp(r, hole, along(q, hole)), along(q, r)) for q in read(run)]
