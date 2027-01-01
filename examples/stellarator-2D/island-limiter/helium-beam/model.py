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


def power(run):
    """Power through the outer boundary into all five islands, and to the targets [MW]. Diffusion and conduction of ions
    and electrons from the saved flows, plus the net ExB flow. With plasma on both sides of the separatrix (make_case.py
    --xpoint, after join_halves.py): through the core side, and to the targets plus out of the wall side"""
    with Dataset(f"{run}/BOUT.dmp.0.nc") as D:
        t = np.ma.filled(D["t_array"][:], np.nan)
        k = np.where(np.abs(t) < 1e20)[0][-1]

        def get(name):
            v = D[name]
            return np.ma.filled(v[k] if v.dimensions[0] == "t" else v[:], np.nan).squeeze()

        def constant(name):
            return float(np.ravel(D[name][...])[-1])

        cells = (get("J") * get("dx") * get("dy"))[2:-2, 2:-2] * 2 * np.pi * constant("rho_s0") ** 3
        unit = constant("Nnorm") * constant("Tnorm") * 1.602176634e-19 * constant("Omega_ci")
        flow = -sum(get(f"ef{s}_tot_xlow")[-2, 2:-2].sum() * D[f"ef{s}_tot_xlow"].conversion for s in ("d+", "e"))
        if "Ee_exb" in D.variables:
            flow += ((get("Ed+_exb") + get("Ee_exb"))[2:-2, 2:-2] * cells).sum() * unit
        targets = (get("shadow_energy_loss")[2:-2, 2:-2] * cells).sum() * unit
        if os.path.exists(f"{run}/grid.nc") and "ix_separatrix" in Dataset(f"{run}/grid.nc").variables:
            across = -sum(get(f"ef{s}_tot_xlow")[-2, 2:-2] * D[f"ef{s}_tot_xlow"].conversion for s in ("d+", "e"))
            core = np.cos((np.arange(len(across)) + 0.5) * 2 * np.pi / len(across)) < 0
            flow, targets = flow + 0 * targets - across[~core].sum(), targets - across[~core].sum()
    return 5e-6 * flow, 5e-6 * targets


def separatrix(run):
    """n [1e18 m^-3] and Te [eV] at the separatrix, average over the core side. For runs with plasma on both sides"""
    with Dataset(f"{run}/grid.nc") as G:
        rho = np.array(G["rho"][2:-2])
    T, n = read(run)
    core = np.cos((np.arange(n.shape[1]) + 0.5) * 2 * np.pi / n.shape[1]) < 0
    return [np.interp(1, rho, q[:, core].mean(1)) for q in (n, T)]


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
