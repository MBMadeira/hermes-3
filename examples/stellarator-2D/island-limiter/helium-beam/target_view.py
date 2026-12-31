"""The shadow of the real targets of W7-X, in the coordinates of the island model.

    W7X_COILS=... W7X_WALLS=... python3 target_view.py [--iota -0.004] [--out .]

Field lines are followed both ways from points on the flux surfaces of the island to the targets, baffles or vessel
(walls.py), in planes 24 degrees apart over one toroidal turn along the island. Lines that connect two components in
less than SHORT m are in the shadow; longer ones wind around the O-point. Points on lines of less than SOLID m are behind a
plate. Writes, for ../make_grid.py --shadow-map, shadow_beam.txt (plane of the helium beam, 12 degrees) and
shadow_mean.txt (average along the island). Columns: rho; phase (fraction of the circuit from the core side); part of the
length of the island where that point is in the shadow, of that not behind a plate; mean of 1/L there [1/m]; part of the length that
is behind a plate.

--iota: see beam_view.py. With -0.004 the shadow starts at R = 6.056 and 6.087 m on the lower and upper reciprocating
probe (6.06 and 6.083 m in Killer et al., Nucl. Fusion 65 (2025) 056026), and 24 mm from the O-point on the helium
beam. In Fig. 1 of Flom et al., arXiv:2312.01240, that is 12 mm, as with --iota 0: the position of the islands in front of the
targets is uncertain by some mm.
"""
import argparse

import numpy as np

from beam_view import ALONG, IOTA, ORIGIN, PHI, island
from island_map import island_map
from w7x import to_wall
from walls import Wall

SHORT, SOLID = 60.0, 4.0  # [m]
START = np.r_[np.linspace(0.004, 0.05, 24), np.linspace(0.0515, 0.06, 12)]
RHO, PHASE = np.arange(0.1, 0.991, 0.02), np.arange(100) / 100

if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--iota", type=float, default=IOTA)
    p.add_argument("--out", default=".")
    o = p.parse_args()
    wall = Wall()
    O, iota, turn = island(o.iota)
    planes = []
    for degrees in range(0, 360, 24):
        _, surfaces = island_map(O, iota, turn, PHI, ALONG, start=START, other=PHI + degrees if degrees else None,
                                 gap=0.03, origin=ORIGIN)
        rho = np.sqrt([s[0] for s in surfaces])
        X = np.array([[np.interp(PHASE, s[1], s[2][:, q]) for q in (0, 1)] for s in surfaces]).transpose(0, 2, 1)
        ends = [to_wall(X[..., 0].ravel(), X[..., 1].ravel(), PHI + degrees, wall, d, 2 * SHORT) for d in (1, -1)]
        L = np.where((ends[0][1] >= 0) & (ends[1][1] >= 0), ends[0][0][:, 0] + ends[1][0][:, 0], np.inf).reshape(X.shape[:2])
        planes.append(L[[np.argmin(np.abs(rho - r)) for r in RHO]])
        print(f"plane {PHI + degrees:.0f}: {len(rho)} surfaces, rho = {rho.min():.2f} to {rho.max():.2f}", flush=True)
    planes = np.array(planes)
    for name, L in (("beam", planes[:1]), ("mean", planes)):
        solid, shadow = L < SOLID, (L >= SOLID) & (L < SHORT)
        part = shadow.sum(0) / np.maximum((~solid).sum(0), 1)
        if name == "beam":  # Behind the plate as in front of it
            part = np.maximum(part, solid[0])
        inverse = np.where(shadow, 1 / L, 0).sum(0) / np.maximum(shadow.sum(0), 1)
        for i in range(len(RHO)):  # Where there is no shadow in front of the plate: the nearest value
            k = np.where(inverse[i] > 0)[0]
            if len(k):
                d = np.abs(PHASE[:, None] - PHASE[k])
                inverse[i] = inverse[i][k[np.argmin(np.minimum(d, 1 - d), 1)]]
        table = np.c_[np.repeat(RHO, len(PHASE)), np.tile(PHASE, len(RHO)), part.ravel(), inverse.ravel(), solid.mean(0).ravel()]
        np.savetxt(f"{o.out}/shadow_{name}.txt", table, fmt="%.4g",
                   header=f"iota {o.iota:g}. rho, phase, part in the shadow, mean 1/L there [1/m], part behind a plate")
        for r in (0.3, 0.5, 0.7, 0.9):
            i = np.argmin(np.abs(RHO - r))
            k = np.where(part[i] > 0.5)[0]
            print(f"{name}: rho {RHO[i]:.2f}, shadow " + (f"from {PHASE[k[0]]:.2f} to {PHASE[k[-1]]:.2f}, L = "
                  f"{part[i].sum() / (part[i] * inverse[i]).sum():.0f} m" if len(k) else "none"))
