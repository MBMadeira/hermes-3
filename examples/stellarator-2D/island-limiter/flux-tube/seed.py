"""Field-aligned perturbation of density and pressure in the restart file (one process).

    python3 seed.py run grid.nc amplitude

One that is not aligned with the sheared field starts fast parallel waves, and the timestep collapses.
"""
import sys

import numpy as np
from netCDF4 import Dataset

run, grid, amplitude = sys.argv[1], sys.argv[2], float(sys.argv[3])
with Dataset(grid) as G:
    z_shift = np.array(G["zShift"][:])
with Dataset(f"{run}/BOUT.restart.0.nc", "r+") as D:
    D.set_auto_mask(False)
    nx, _, nz = D["Ne"].shape
    shift = np.pad(z_shift, ((0, 0), (2, 2)), mode="edge")[:, :, None]
    x = np.linspace(0, 1, nx)[:, None, None]
    z = np.arange(nz) * 2 * np.pi / nz
    random = np.random.default_rng(1)
    p = sum(random.normal() / k**0.5 * np.cos(k * (z - shift) + np.pi * m * x + random.uniform(0, 2 * np.pi))
            for k in range(1, nz // 4 + 1) for m in range(1, 5))
    p *= amplitude / p.std() * np.exp(-(((x - 0.5) / 0.25) ** 2))
    for v in ("Ne", "Pe", "Pd+"):
        D[v][:] = D[v][:] * (1 + p)
