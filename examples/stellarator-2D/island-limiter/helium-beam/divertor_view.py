"""Where the Langmuir probes in the divertor targets of W7-X measure, in the coordinates of the island model.

    W7X_COILS=... W7X_WALLS=... python3 divertor_view.py

Fig. 9 of Killer et al., Nucl. Fusion 66 (2026) 056031, has the density at two positions across the horizontal targets of
the upper and lower divertor: on the strike line and at the edge of the target shadow region. The probes themselves are
not located there. This finds the two positions on the front of the upper horizontal target (walls.py): the edge of the
shadow is where the field line that leaves the target gets shorter than 60 m, the strike line is taken at
rho = STRIKE. Writes divertor_view.txt: name, u, v, averages over the planes. In the lower divertor v has
the opposite sign.
"""
import numpy as np

from beam_view import ALONG, ORIGIN, PHI, island
from island_map import island_map
from target_view import START
from w7x import to_wall
from walls import Wall, read

STRIKE = 0.85  # Further out the angle is uncertain

if __name__ == "__main__":
    O, iota, turn = island()
    wall, found = Wall(), []
    angles, R, Z = read("divhorn9.t")
    for phi in (8.0, 10.0, 12.0, 14.0):
        k = np.argmin(np.abs(angles - phi))
        r = np.linspace(R[k][2] + 0.005, R[k][-2] - 0.005, 400)
        points = np.c_[r, np.interp(r, R[k][2:-1], Z[k][2:-1]) - 0.002]  # 2 mm in front
        lengths = np.array([to_wall(*points.T, phi, wall, d, 200)[0][:, 0] for d in (1, -1)]).max(0)
        to_model, _ = island_map(O, iota, turn, PHI, ALONG, start=START, other=None if phi == PHI else phi + 360 * (phi < PHI),
                                 gap=0.03, origin=ORIGIN)
        u, v = to_model(points).T
        rho = np.hypot(u, np.sin(np.pi * v / 2))
        inside = np.isfinite(rho)
        edge = np.where(inside & (lengths > 60))[0][-1]  # The last long line, from the side of the strike line
        strike = np.where(inside & (np.arange(len(r)) < edge))[0]
        strike = strike[np.argmin(np.abs(rho[strike] - STRIKE))]
        found.append([[u[q], v[q]] for q in (edge, strike)])
        print(f"plane {phi:.0f}: " + ", ".join(f"{n} at R = {r[q]:.3f} m, u = {u[q]:.2f}, v = {v[q]:.2f}, rho = {rho[q]:.2f}"
                                               for n, q in (("shadow edge", edge), ("strike line", strike))))
    mean = np.mean(found, 0)
    with open("divertor_view.txt", "w") as f:
        for name, (u, v) in zip(("shadow", "strike"), mean):
            f.write(f"{name} {u:.3f} {v:.3f}\n")
