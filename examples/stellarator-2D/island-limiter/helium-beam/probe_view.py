"""Where the reciprocating probes of W7-X measure, in the coordinates of the island model.

    W7X_COILS=... python3 probe_view.py

The multi-purpose manipulator is at the toroidal angle 272.8 degrees (Killer et al., Nucl. Fusion 65
(2025) 056026), 15.2 degrees before a bean-shaped plane, and enters the island horizontally from the
outboard side. The flux tubes of the plane of the helium beam (beam_view.py) are followed to there, so that u and v
are the same coordinates. The two triple probes are at the ends of the probe head; their heights are read
from the maps in Fig. 9 of that paper, +-5 mm. In the programs with reversed field, as those of the helium beam, the
islands were further in: the last closed surface and the closed region around the O-point of Fig. 9 are 9-10 mm
inwards of the traced ones, at all heights. The probe is moved by the same distance. Writes probe_view.txt: R [m], u, v of the upper and of the lower probe.
"""
import numpy as np

from beam_view import BEAM, PHI
from island_map import island_map
from w7x import o_point

PROBES = 12.0 + 261  # 272.8 rounded to whole degrees from the beam
HEIGHT = {"upper": -0.122, "lower": -0.222}
SHIFT = 0.0095  # [m]
R = np.arange(6.00, 6.1101, 0.001)

if __name__ == "__main__":
    O, iota, turn = o_point(5.333, 0.979, PHI)
    along = (BEAM[0] - BEAM[1]) / np.hypot(*(BEAM[0] - BEAM[1]))
    to_model, surfaces = island_map(O, iota, turn, PHI, along, other=PROBES)
    columns = [R]
    for z in HEIGHT.values():
        uv = to_model(np.c_[R + SHIFT, np.full(len(R), z)])
        columns += [uv[:, 0], uv[:, 1]]
    np.savetxt("probe_view.txt", np.array(columns).T, fmt="%.4f",
               header="R [m], u, v at the upper probe, u, v at the lower probe. nan: outside of the island")
