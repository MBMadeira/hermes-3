"""Field-aligned perturbation of density and pressure in the restart files, for any number of processes.

    python3 seed.py run grid.nc amplitude

One that is not aligned with the sheared field starts fast parallel waves, and the timestep collapses.
"""
import glob, sys

import numpy as np
from netCDF4 import Dataset

run, grid, amplitude = sys.argv[1], sys.argv[2], float(sys.argv[3])
with Dataset(grid) as G:
    z_shift = np.pad(np.array(G["zShift"][:]), ((0, 0), (2, 2)), mode="edge")
nx = z_shift.shape[0]
files = sorted(glob.glob(f"{run}/BOUT.restart.*.nc"))
assert files, "no restart files"
p = None
for file in files:
    with Dataset(file, "r+") as D:
        D.set_auto_mask(False)
        nz = D["Ne"].shape[2]
        if p is None:
            x = np.linspace(0, 1, nx)[:, None, None]
            z = np.arange(nz) * 2 * np.pi / nz
            random = np.random.default_rng(1)
            p = sum(random.normal() / k**0.5 * np.cos(k * (z - z_shift[:, :, None]) + np.pi * m * x
                                                      + random.uniform(0, 2 * np.pi))
                    for k in range(1, nz // 4 + 1) for m in range(1, 5))
            p *= amplitude / p.std() * np.exp(-(((x - 0.5) / 0.25) ** 2))
        # The part of this process, with its guard cells
        i, j = (int(D[a][...]) * int(D[b][...]) for a, b in (("PE_XIND", "MXSUB"), ("PE_YIND", "MYSUB")))
        for v in ("Ne", "Pe", "Pd+"):
            q = D[v][:]
            D[v][:] = q * (1 + p[i:i + q.shape[0], j:j + q.shape[1]])
print(f"{len(files)} files")
