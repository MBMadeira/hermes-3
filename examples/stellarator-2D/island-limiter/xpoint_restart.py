"""Start a run with the X-points (make_case.py --xpoint) from one whose grid ends at the separatrix, or the other way round.

    python3 xpoint_restart.py OLD NEW [sigma_perp]

OLD, NEW: case directories, both with grid.nc. NEW gets its restart files: one for a grid that ends at the separatrix, else two.
Inside the separatrix the old plasma is interpolated in radius and angle. Outside of it, if OLD has no plasma there, n and T continue
to the value of NEW at the outer boundary on the core side, and fall off on the wall side. With sigma_perp [S/m] (the
value in BOUT.inp; for the exb cases) phi is calculated as in add_potential.py. "keep" instead: phi of OLD.
"""
import re
import sys

import numpy as np
from netCDF4 import Dataset

from add_potential import Cs0, Nnorm, Tnorm, balance
from join_halves import angle, halves, read


def edge(case, section):
    """Value set at the outer boundary on the core side"""
    t = open(f"{case}/BOUT.inp").read()
    t = t[t.index(f"\n[{section}]\n") + 1 :]
    a = re.search(r"(?m)^bndry_xout = (?:partial_)?dirichlet\(([-0-9.e+]+)(?: \+ ([-0-9.e+]+) \* mesh:side)?", t)
    return float(a[1]) + float(a[2] or 0)


if __name__ == "__main__":
    old, new = sys.argv[1:3]
    with Dataset(f"{old}/grid.nc") as a, Dataset(f"{new}/grid.nc") as b:
        r0, r1 = (np.array(g["rho"][2:-2]) for g in (a, b))
        t0, t1 = angle(a), angle(b)
        q0 = read(old, "restart")
        keep = sys.argv[3:] == ["keep"]
        fields = [v for v in q0 if v != "phi" or keep]
        ny = len(t1)
        both = np.r_[t0 - 2 * np.pi, t0, t0 + 2 * np.pi]
        core = np.cos(t1) < 0
        q1 = {}
        for v in fields:
            at_t = np.array([np.interp(t1, both, np.r_[row, row, row]) for row in q0[v]])
            q = np.array([np.interp(r1, r0, at_t[:, j]) for j in range(ny)]).T
            if r1[-1] > 1 > r0[-1]:
                out = r1 > r0[-1]
                if v in ("Nd+", "Pd+", "Pe"):
                    f = ((r1[out] - r0[-1]) / (r1[-1] - r0[-1]))[:, None]
                    q[np.ix_(out, core)] = at_t[-1, core] + f * (edge(new, v) - at_t[-1, core])
                    q[np.ix_(out, ~core)] = at_t[-1, ~core] * np.exp(-(r1[out] - r0[-1]) / 0.1)[:, None]
                elif v.startswith("NV"):
                    q[out] = 0.0
            q1[v] = q
        if len(sys.argv) > 3 and not keep:
            n = q1["Nd+"]
            q1["phi"] = balance(b, n * Nnorm, q1["Pe"] / n * Tnorm, q1["Pd+"] / n * Tnorm, q1["NVd+"] / n / 2 * Cs0,
                                float(sys.argv[3])) / Tnorm
        parts = 2 if halves(b) else 1
    with Dataset(f"{old}/BOUT.restart.0.nc") as a:
        for part in range(parts):
            with Dataset(f"{new}/BOUT.restart.{part}.nc", "w") as b:
                b.setncatts({k: a.getncattr(k) for k in a.ncattrs()})
                size = dict(x=len(r1) + 4, y=ny // parts + 4)
                for k, d in a.dimensions.items():
                    b.createDimension(k, size.get(k, len(d)))
                scalars = dict(MYPE=part, PE_YIND=part, NYPE=parts, MYSUB=ny // parts, MXSUB=len(r1), nx=len(r1) + 4, ny=ny, tt=0.0)
                for k, v in a.variables.items():
                    if v.dimensions == ():
                        b.createVariable(k, v.dtype)[...] = scalars.get(k, v[...])
                for k, q in q1.items():
                    w = b.createVariable(k, "f8", ("x", "y", "z"))
                    w.setncatts({m: a["Nd+"].getncattr(m) for m in a["Nd+"].ncattrs() if m != "_FillValue"})
                    full = np.pad(q[:, part * ny // parts : (part + 1) * ny // parts], 2, mode="edge")
                    w[:] = full[:, :, None]
    print("Restart files:", parts)
