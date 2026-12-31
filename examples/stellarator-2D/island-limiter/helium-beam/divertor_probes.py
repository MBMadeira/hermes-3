"""Density at the Langmuir probes in the divertor targets: island model against measurements in the standard configuration.

    python3 divertor_probes.py run ...

run: a directory with BOUT.dmp.0.nc, BOUT.inp and grid.nc. Positions: divertor_view.txt, from divertor_view.py. Forward or
reversed field is taken from the grid.

Measured: Fig. 9 of Killer et al., Nucl. Fusion 66 (2026) 056031, read by eye, against the line-integrated density LINE
[1e19 m^-2] (about 1.33 m times the line average: 0.9 for the low density of the helium beam, below the measured
range, and 8 for the high one). The points scatter by about 30%. MEASURED: density in the upper and lower divertor
[1e18 m^-3], reversed field. RATIO: upper / lower, by field direction.
"""
import os
import sys

import numpy as np
from netCDF4 import Dataset

from model import at

LINE = np.array([2.7, 4, 5, 6, 7, 8])
MEASURED = {"strike": ([3, 7, 11, 11, 13, 20], [4.2, 8.5, 12, 16, 17, 21.5]),
            "shadow": ([1.6, 2.5, 3.5, 5.2, 6.5, 6], [0.65, 1.2, 1.7, 2.6, 3.4, 3.8])}
RATIO = {"strike": {"forward": [1.55, 1.3, 1.4, 1.4, 1.3, 1.3], "reversed": [0.74, 0.8, 0.78, 0.7, 0.75, 1.0]},
         "shadow": {"forward": [0.11, 0.17, 0.18, 0.2, 0.33, 0.4], "reversed": [2.5, 2.0, 2.0, 1.9, 1.9, 1.4]}}
here = os.path.dirname(os.path.abspath(__file__))
PLACES = {a: (float(b), float(c)) for a, b, c in (line.split() for line in open(f"{here}/divertor_view.txt"))}

if __name__ == "__main__":
    for run in sys.argv[1:]:
        with Dataset(f"{run}/grid.nc") as g:
            field = "forward" if np.mean(g["g23"][:]) < 0 else "reversed"
        if "binormal_exb_drift" not in open(f"{run}/BOUT.inp").read().split("components")[1].split(")")[0]:
            field = "no drift"
        for name, (u, v) in PLACES.items():
            _, n = at(run, f"{run}/grid.nc", np.array([u, u]), np.array([v, -v]))
            text = ", ".join(f"{q[0]:g} to {q[-1]:g} in {f} field" for f, q in RATIO[name].items())
            print(f"{run} ({field}), {name}: upper {n[0]:.2f}, lower {n[1]:.2f}, ratio {n[0] / n[1]:.2f} (measured: {text})")
