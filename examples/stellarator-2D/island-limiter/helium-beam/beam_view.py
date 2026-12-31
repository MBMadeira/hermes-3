"""What the helium beam of W7-X sees, in the coordinates of the island model.

    W7X_COILS=... W7X_WALLS=... python3 beam_view.py

Traces the island of the standard configuration in the plane of the helium beam (toroidal angle 12 degrees) and writes
beam_view.txt, used by model.py: r - r_sep [cm] along the beam and the position (u, v) in the island model. Prints
where on the beam the shadow and the target start.

BEAM: the line of sight through the O-point in Fig. 1 of Flom et al., arXiv:2312.01240 (read by eye, about 2 mm). The
target of walls.py is within 1.5 mm of the one in that figure. The islands of the ideal coils are 7 mm further out than
in the figure, and 9 mm further out than those that the reciprocating probes saw (probe_view.py). IOTA corrects that
(w7x.add_toroidal): then the O-point is where the figure has it.
See island_map.py for the coordinates.
"""
import numpy as np

from island_map import island_map
from w7x import add_toroidal, o_point, to_wall

PHI = 12.0
IOTA = -0.004
BEAM = np.array([[5.3236, 0.9935], [5.3386, 0.909]])
ALONG = (BEAM[0] - BEAM[1]) / np.hypot(*(BEAM[0] - BEAM[1]))  # Away from the core
# Phase of the direction from the O-point against ALONG. The zero is defined by the plane in which the island is up-down
# symmetric, at 288 degrees: there it is the direction of the core
ORIGIN = -0.0263
O_AT = 5.45  # r - r_sep of the O-point in Fig. 3 of Flom et al. [cm]
SEPARATRIX = 0.0607  # From the O-point to the last surface in the island, towards the core [m]


def island(iota=IOTA):
    """O-point, turns around it per toroidal turn, length of a toroidal turn, in the plane of the beam"""
    if iota:
        add_toroidal(iota)
    return o_point(5.333, 0.979, PHI)


if __name__ == "__main__":
    from walls import Wall

    O, iota, turn = island()
    print(f"O-point R = {O[0]:.4f}, Z = {O[1]:.4f} m, circuit {turn / iota:.0f} m")
    to_model, _ = island_map(O, iota, turn, PHI, ALONG, origin=ORIGIN)
    centre = BEAM[1] + ALONG * ((O - BEAM[1]) @ ALONG)

    def points(r):
        return centre + np.outer((r - O_AT) * SEPARATRIX / O_AT, ALONG)

    r = np.arange(0.5, 8.35, 0.05)
    uv = to_model(points(r))
    ok = np.isfinite(uv[:, 0])
    np.savetxt("beam_view.txt", np.c_[r, uv][ok], fmt="%.4f", header="r - r_sep [cm], u, v on the helium beam through the O-point")
    r = np.arange(O_AT, 9.5, 0.02)
    lengths = [to_wall(*points(r).T, PHI, Wall(), d, 100)[0][:, 0] for d in (1, -1)]
    print(f"shadow from r - r_sep = {r[np.argmax(sum(lengths) < 60)]:.2f} cm")
    print(f"target from r - r_sep = {r[np.argmax(np.minimum(*lengths) < 0.1)]:.2f} cm")
