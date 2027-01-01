"""The output of a run with the X-points (make_case.py --xpoint, two processors) as if it came from one processor, with y from the middle of
the wall side as in the other cases. The scripts for those then work.

    python3 join_halves.py RUN [RUN ...]

Writes RUN-joined/BOUT.dmp.0.nc (last two outputs) and RUN-joined/grid.nc, and copies BOUT.inp. No guard cells in y.
"""
import os
import shutil
import sys

import numpy as np
from netCDF4 import Dataset


def halves(grid):
    return "xpoint" in grid.variables and bool(grid["xpoint"][...])


def angle(grid):
    """Angle around the O-point of the cells, from the middle of the wall side"""
    ny = grid.dimensions["y"].size
    return (np.arange(ny) + 0.5) * 2 * np.pi / ny + (np.pi / 2 if halves(grid) else 0)


def read(run, kind):
    """Evolving variables of the restart files, without guard cells"""
    with Dataset(f"{run}/grid.nc") as g:
        files = [f"{run}/BOUT.{kind}.{k}.nc" for k in range(2 if halves(g) else 1)]
    data = [Dataset(f) for f in files]
    names = [v for v in data[0].variables if data[0][v].dimensions == ("x", "y", "z")]
    return {v: np.concatenate([np.ma.filled(d[v][2:-2, 2:-2, 0], np.nan) for d in data], 1) for v in names}


def join(run):
    out = f"{run}-joined"
    os.makedirs(out, exist_ok=True)
    shutil.copy(f"{run}/BOUT.inp", out)
    with Dataset(f"{run}/grid.nc") as g, Dataset(f"{out}/grid.nc", "w") as j:
        assert halves(g)
        shift = g.dimensions["y"].size // 4
        for k, d in g.dimensions.items():
            j.createDimension(k, len(d))
        for k, v in g.variables.items():
            q = np.array(v[...])
            j.createVariable(k, v.dtype, v.dimensions)[...] = np.roll(q, shift, 1) if v.dimensions == ("x", "y") else q
    with Dataset(f"{run}/BOUT.dmp.0.nc") as a, Dataset(f"{run}/BOUT.dmp.1.nc") as b, Dataset(f"{out}/BOUT.dmp.0.nc", "w") as j:
        t = np.ma.filled(a["t_array"][:], np.nan)
        k = np.where(np.abs(t) < 1e20)[0][-2:]
        for name, d in a.dimensions.items():
            j.createDimension(name, {"t": len(k), "y": 2 * (len(d) - 4) + 4}.get(name, len(d)))
        for name, v in a.variables.items():
            if v.dtype is str or v.dtype.kind not in "fi":
                continue
            w = j.createVariable(name, v.dtype, v.dimensions)
            w.setncatts({m: v.getncattr(m) for m in v.ncattrs() if m != "_FillValue"})
            pick = lambda f: np.array(f[name][k] if v.dimensions[:1] == ("t",) else f[name][...])
            if "y" in v.dimensions:
                y = v.dimensions.index("y")
                cut = (slice(None),) * y + (slice(2, -2),)
                q = np.roll(np.concatenate([pick(a)[cut], pick(b)[cut]], y), shift, y)
                w[...] = np.pad(q, [(2, 2) if i == y else (0, 0) for i in range(q.ndim)], mode="wrap")
            else:
                w[...] = pick(a)
    return out


if __name__ == "__main__":
    for run in sys.argv[1:]:
        print(join(run))
