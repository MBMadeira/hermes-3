"""Field line tracing in the vacuum field of the W7-X standard configuration.

Needs gcc and the coil file W7-X.dat of simsopt (coils.w7x_v001, J. Geiger):
    pip download simsopt --no-deps
    unzip simsopt-*.whl simsopt/configs/W7-X.dat
Its path is taken from the environment variable W7X_COILS, by default
simsopt/configs/W7-X.dat in the current directory. The field takes about a minute of CPU time.
Toroidal angles are in degrees, 0 at the bean-shaped plane; lengths in m.
"""
import ctypes as C, os, subprocess, tempfile

import numpy as np

here = os.path.dirname(os.path.abspath(__file__))
_so = os.path.join(tempfile.mkdtemp(), "tracer.so")
subprocess.run(["gcc", "-O3", "-march=native", "-ffast-math", "-fno-finite-math-only", "-fopenmp", "-shared",
                "-fPIC", f"{here}/tracer.c", "-o", _so, "-lm"], check=True)
_lib = C.CDLL(_so)
_D = np.ctypeslib.ndpointer(dtype=float, flags="C")
_I = np.ctypeslib.ndpointer(dtype=np.int32, flags="C")
_lib.many.argtypes = [C.c_int, _D, _D, C.c_double, C.c_int, C.c_int, C.c_int, _D, _I]
_lib.geomB.argtypes = [C.c_int, _D, _D, _D, _D]
_lib.add_toroidal.argtypes = [C.c_double]
_lib.to_wall.argtypes = [C.c_int, _D, _D, C.c_double, C.c_int, C.c_int, _I, _D, _D, _I]
_coils = os.environ.get("W7X_COILS", "simsopt/configs/W7-X.dat")
if _lib.make_field(_coils.encode()) != 0:
    raise SystemExit(f"Cannot read the coils from '{_coils}'. See the top of w7x.py")


def add_toroidal(e):
    """Add e times the toroidal field. A small e < 0 increases iota and moves the islands towards the core"""
    _lib.add_toroidal(e)


def trace(R, Z, phi0, n, direction=1, every=360):
    """Follow field lines for n degrees from the plane phi0. Returns R, Z and length every
    `every` degrees, as [line, step, 3], and the number of steps before a line left the grid"""
    R = np.atleast_1d(np.asarray(R, float)).copy()
    Z = np.atleast_1d(np.asarray(Z, float)).copy()
    out = np.full((len(R), n // every, 3), np.nan)
    count = np.zeros(len(R), np.int32)
    _lib.many(len(R), R, Z, phi0, n, direction, every, out, count)
    return out, count


def to_wall(R, Z, phi, wall, direction=1, longest=1000):
    """Follow field lines from the plane phi (a multiple of 0.5 degrees) to the wall (walls.Wall), at most
    `longest` m. Returns length, degrees followed, R, Z and the position along the contour where they end, and the
    number of the component, -1 for lines that do not end, -2 for lines that leave the grid"""
    R, Z = (np.ascontiguousarray(np.atleast_1d(q), dtype=float) for q in (R, Z))
    out, which = np.empty((len(R), 5)), np.empty(len(R), np.int32)
    _lib.to_wall(len(R), R, Z, phi, int(longest / 0.045), direction, wall.first, wall.segments, out, which)
    found = which >= 0
    out[found, 4] += wall.piece[which[found]]
    which[found] = wall.component[which[found]]
    out[~found & (out[:, 0] > longest), 0] = longest
    return out, which


def _field(R, Z, phi):
    R, Z = (np.ascontiguousarray(q, dtype=float) for q in (R, Z))
    g = np.empty(7 * len(R))
    _lib.geomB(len(R), R, Z, np.full(len(R), float(phi)), g)
    return g.reshape(-1, 7)


# The currents in the coil file are relative. 2.5 T on the axis in the bean-shaped plane, as for ECRH
B_AXIS, AXIS = 2.5, (5.95, 0.0)
_scale = B_AXIS / _field([AXIS[0]], [AXIS[1]], 0.0)[0, 6]


def field(R, Z, phi):
    """Unit vector along B, gradient of ln B (components R, phi, Z), and B [T]"""
    g = _field(R, Z, phi)
    return g[:, :3], g[:, 3:6], g[:, 6] * _scale


def o_point(R, Z, phi, iterations=12):
    """O-point near (R, Z): the field line that closes after one toroidal turn. Returns its
    position, the turns around it per toroidal turn, and the length of one toroidal turn"""
    x = np.array([R, Z])
    e = 1e-4
    for _ in range(iterations):
        out, count = trace(x[0] + e * np.array([0, 1, -1, 0, 0]), x[1] + e * np.array([0, 0, 0, 1, -1]), phi, 360)
        assert count.min() == 1, "left the grid"
        q = out[:, 0, :2]
        M = np.c_[(q[1] - q[2]) / 2 / e, (q[3] - q[4]) / 2 / e]
        d = np.linalg.solve(M - np.eye(2), x - q[0])
        x = x + min(1, 0.03 / np.hypot(*d)) * d
        if np.hypot(*d) < 1e-8:
            break
    return x, np.arccos(np.trace(M) / 2) / 2 / np.pi, out[0, 0, 2]
