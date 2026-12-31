"""Targets, baffles and vessel of W7-X for field line tracing.

The files are contours (R, Z) in cm at a number of toroidal angles, in the format of the additional surfaces
of EMC3-EIRENE. They are public, in the library of J. D. Lore (ORNL, MIT licence):
https://github.com/ORNL-Fusion/util-library/tree/master/matlab/bfield_library_jdl/W7X
Put vessel.part and the files named below, from geo/, in one directory.
Their directory is taken from the environment variable W7X_WALLS, by default w7x_walls in the current directory.
"""
import os

import numpy as np

HERE = os.environ.get("W7X_WALLS", "w7x_walls")
TARGETS = ["divhorn9.t", "divvern8.t", "divhoran7.b"]
BAFFLES = ["bafhor1.t", "bafhormid.t", "bafmod1.t", "baf_m02.t", "baf_m03.t", "bafver1.t", "bafvern8.t", "bafhor1.b",
           "bafhor2.b", "bafhormid.b", "bafver1.b", "bafver2.b", "bafver3.b", "bafvern8.b"]
STEP = 0.5  # Toroidal resolution [degrees]


def read(name):
    """Toroidal angles [degrees] and contours R, Z [m] as [angle, point]"""
    rows = open(os.path.join(HERE, name)).read().splitlines()[1:]
    head = rows[0].split()
    planes, points = int(head[0]), int(head[1])
    x = np.array([float(q) for row in rows[1:] for q in row.split()[:2]])[: planes * (1 + 2 * points)]
    x = x.reshape(planes, -1)
    x = x[np.argsort(x[:, 0])]
    return x[:, 0], (x[:, 1::2] + float(head[3])) / 100, (x[:, 2::2] + float(head[4])) / 100


class Wall:
    """names[component // 2] is the file; odd components are the stellarator symmetric copy (phi, Z) -> (-phi, -Z)"""

    def __init__(self, names=TARGETS + BAFFLES + ["vessel.part"]):
        self.names, between = names, [[] for _ in range(144)]
        for c, name in enumerate(names):
            phi, R, Z = read(name)
            for mirror in (0, 1):
                if mirror and name == "vessel.part":
                    continue  # The file has a full period
                p, r, z = (-phi[::-1], R[::-1], -Z[::-1]) if mirror else (phi, R, Z)
                a, b = int(round(p[0] / STEP)), int(round(p[-1] / STEP))
                assert abs(a * STEP - p[0]) + abs(b * STEP - p[-1]) < 1e-6
                at = np.arange(a, b + 1) * STEP
                X = np.array([[np.interp(at, p, q[:, j]) for q in (r, z)] for j in range(r.shape[1])])  # [point, RZ, plane]
                for k in range(b - a):
                    for j in range(len(X) - 1):
                        ends = [X[j, :, k], X[j + 1, :, k], X[j, :, k + 1], X[j + 1, :, k + 1]]
                        between[(a + k) % 144].append((np.concatenate(ends), 2 * c + mirror, j))
        flat = [s for b in between for s in b]
        self.first = np.r_[0, np.cumsum([len(b) for b in between])].astype(np.int32)
        self.segments = np.ascontiguousarray([s[0] for s in flat])
        self.component, self.piece = np.array([s[1] for s in flat], np.int32), np.array([s[2] for s in flat])

    def name(self, component):
        return self.names[component // 2] + "*" * (component % 2)

    def is_target(self, component):
        return np.isin(component // 2, [i for i, n in enumerate(self.names) if n in TARGETS]) & (component >= 0)

    def cut(self, phi):
        """Contours in the plane phi, as a list of (component, points)"""
        k = int(round(phi / STEP)) % 144
        i = np.arange(self.first[k], self.first[k + 1])
        out = {}
        for g in i:
            out.setdefault(self.component[g], []).append(self.segments[g, :4].reshape(2, 2))
        return [(c, np.vstack([s[:1] for s in v] + [v[-1][1:]])) for c, v in out.items()]
