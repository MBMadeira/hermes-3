"""What the helium beam of W7-X sees, in the coordinates of the island model.

    W7X_COILS=... python3 beam_view.py

Traces the island of the standard configuration in the plane of the helium beam (toroidal
angle 12 degrees), puts the target, the edge of its shadow and the beam of Fig. 1 of Flom
et al., arXiv:2312.01240, on the flux surfaces, and
  - prints the SHADOW table of ../make_grid.py: for each surface, where field lines enter
    and leave the shadow, as fractions of the circuit from the core side
  - writes beam_view.txt, used by fit_profiles.py: r - r_sep [cm] along the beam and the
    position (u, v) in the island model.
The figure was digitised by eye (about 2 mm). It is moved by a few mm so that its O-point
is on the traced one.

A surface of the real island is matched to one of the model island,
rho^2 = u^2 + sin^2(pi v / 2), by the length of the circuit relative to the one at the
O-point, 2 K(rho^2) / pi, and by the phase of the field line on it.
"""
import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.optimize import brentq
from scipy.special import ellipj, ellipk

from w7x import o_point, trace

PHI = 12.0
O_FIGURE = np.array([5.3296, 0.971])
TARGET = np.array([[5.0, 0.9422], [5.7, 1.0706]])  # Front face
SHADOW_EDGE = np.array(
    [[5.215, .9815], [5.265, .9820], [5.30, .9835], [5.317, .9835], [5.335, .983], [5.369, .9835],
     [5.387, .9802], [5.404, .9765], [5.422, .9712], [5.439, .9667], [5.457, .9615], [5.474, .955],
     [5.491, .947], [5.509, .943], [5.526, .9345], [5.544, .929], [5.561, .9217], [5.579, .914], [5.596, .904]])
BEAM = np.array([[5.3236, 0.9935], [5.3386, 0.909]])  # The one through the O-point
O_AT = 5.45  # r - r_sep of the O-point in Fig. 3 of Flom et al. [cm]
TURNS = 260

O, iota, turn = o_point(5.333, 0.979, PHI)
shift = O - O_FIGURE
target, edge, beam = TARGET + shift, SHADOW_EDGE + shift, BEAM + shift
print(f"O-point R = {O[0]:.4f}, Z = {O[1]:.4f} m, circuit {turn / iota:.0f} m")

along = (beam[0] - beam[1]) / np.hypot(*(beam[0] - beam[1]))  # Away from the core
start = np.r_[np.linspace(0.005, 0.05, 16), np.linspace(0.052, 0.057, 6)]  # From the O-point to the core
lines, count = trace(O[0] - start * along[0], O[1] - start * along[1], PHI, 360 * TURNS)
points, model, table = [O[None]], [np.zeros((1, 2))], []
for s, line, n in zip(start, lines, count):
    if n < TURNS:
        continue
    P = np.r_[[O - s * along], line[:, :2]]
    angle = np.unwrap(np.arctan2(*(P - O).T[::-1]))
    if abs(angle[-1] - angle[0]) < 10:
        continue  # Not in the island
    # Turns around the O-point per toroidal turn, from a weighted average that converges fast
    t = np.arange(1, len(angle)) / len(angle)
    w = np.exp(-1 / (t * (1 - t)))
    i = abs((w * np.diff(angle)).sum() / w.sum()) / 2 / np.pi
    circuit = line[-1, 2] / TURNS / i
    m = brentq(lambda m: 2 / np.pi * ellipk(m) - circuit * iota / turn, 0, 0.9999)
    phase = np.mod(i * np.arange(len(P)), 1)  # Fraction of the circuit
    if P[np.argmin(abs(phase - 0.1)), 0] < P[0, 0]:
        phase = np.mod(-phase, 1)  # Increasing towards larger R from the core side
    k = np.argsort(phase)
    f = np.linspace(0, 1, 801)
    X = np.array([np.interp(f, phase[k], P[k, q], period=1) for q in (0, 1)]).T
    sn, cn, _, _ = ellipj(4 * ellipk(m) * f, m)
    points.append(X[:-1:4])
    model.append(np.c_[-np.sqrt(m) * cn, 2 / np.pi * np.arcsin(np.clip(np.sqrt(m) * sn, -1, 1))][:-1:4])
    line_z = np.where(X[:, 0] < edge[0, 0], np.interp(X[:, 0], *target.T), np.interp(X[:, 0], *edge.T))
    inside = (X[:, 1] > line_z) & (abs(f - 0.5) < 0.25)
    if inside.any():
        table.append((np.sqrt(m), f[inside][0], f[inside][-1]))
print("SHADOW:", ", ".join("(%.3f, %.3f, %.3f)" % q for q in table))

to_model = LinearNDInterpolator(np.vstack(points), np.vstack(model))
separatrix = 0.0595  # Last surface in the island, from the O-point towards the core [m]
centre = beam[1] + along * ((O - beam[1]) @ along)
r = np.arange(0.5, 8.35, 0.05)
P = centre + np.outer((r - O_AT) * separatrix / O_AT, along)
uv = to_model(P)
ok = np.isfinite(uv[:, 0])
np.savetxt("beam_view.txt", np.c_[r, uv][ok], fmt="%.4f", header="r - r_sep [cm], u, v on the helium beam through the O-point")
r = np.arange(O_AT, 11, 0.01)
P = centre + np.outer((r - O_AT) * separatrix / O_AT, along)
for name, c in (("shadow", edge), ("target", target)):
    print(f"{name} from r - r_sep = {r[np.argmax(P[:, 1] > np.interp(P[:, 0], *c.T))]:.2f} cm")
