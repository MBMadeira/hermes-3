"""Coordinates (u, v) of the island model in any plane of W7-X, by field line tracing.

A surface of the real island is matched to one of the model island,
rho^2 = u^2 + sin^2(pi v / 2), by the length of the circuit relative to the one at the
O-point, 2 K(rho^2) / pi, and by the phase of the field line on it. The phase is 0 on the side of
the core (u < 0) and increases counter-clockwise in the (R, Z) plane, in all planes. So with
E_r towards the O-point the ExB flow goes to decreasing phase in the forward field.
"""
import numpy as np
from scipy.interpolate import LinearNDInterpolator
from scipy.optimize import brentq
from scipy.special import ellipj, ellipk

from w7x import trace

TURNS = 260
START = np.r_[np.linspace(0.005, 0.05, 16), np.linspace(0.052, 0.057, 6)]


def island_map(O, iota, turn, phi, along, start=START, other=None, gap=1.0, origin=0.0):
    """O, iota, turn: from w7x.o_point in the plane phi [degrees]. along: unit vector (R, Z) from the
    core to the O-point. start: distances from the O-point at which surfaces are traced, towards the core [m].
    Returns the function (R, Z) -> (u, v), and for each surface m = rho^2, phases, points (R, Z).
    other: another plane, a whole number of degrees further along the field. The coordinates there are
    those in the plane phi, carried along the field lines.
    gap: skip surfaces on which the line leaves a larger part of the circuit empty, as on smaller islands.
    origin: phase of the points at `start`"""
    first, degrees = np.c_[O[0] - start * along[0], O[1] - start * along[1]], 0
    if other is not None:
        degrees = int(round(other - phi))
        assert abs(degrees - (other - phi)) < 1e-9 and degrees > 0
        there, count = trace(np.r_[O[0], first[:, 0]], np.r_[O[1], first[:, 1]], phi, degrees, every=degrees)
        O, first = there[0, 0, :2], there[1:, 0, :2]
        phi = other
    lines, count = trace(first[:, 0], first[:, 1], phi, 360 * TURNS)
    points, model, surfaces = [O[None]], [np.zeros((1, 2))], []
    for P0, line, n in zip(first, lines, count):
        if n < TURNS or not np.isfinite(P0[0]):
            continue
        P = np.r_[[P0], line[:, :2]]
        angle = np.unwrap(np.arctan2(*(P - O).T[::-1]))
        if abs(angle[-1] - angle[0]) < 10:
            continue  # Not in the island
        # Turns around the O-point per toroidal turn, from a weighted average that converges fast
        t = np.arange(1, len(angle)) / len(angle)
        w = np.exp(-1 / (t * (1 - t)))
        i = (w * np.diff(angle)).sum() / w.sum() / 2 / np.pi  # > 0: counter-clockwise
        circuit = line[-1, 2] / TURNS / abs(i)
        m = brentq(lambda m: 2 / np.pi * ellipk(m) - circuit * iota / turn, 0, 0.9999)
        phase = np.mod(origin + i * (np.arange(len(P)) + degrees / 360), 1)  # Fraction of the circuit
        k = np.argsort(phase)
        if np.diff(phase[k]).max() > gap:
            continue
        f = np.linspace(0, 1, 801)
        X = np.array([np.interp(f, phase[k], P[k, q], period=1) for q in (0, 1)]).T
        sn, cn, _, _ = ellipj(4 * ellipk(m) * f, m)
        points.append(X[:-1:4])
        model.append(np.c_[-np.sqrt(m) * cn, 2 / np.pi * np.arcsin(np.clip(np.sqrt(m) * sn, -1, 1))][:-1:4])
        surfaces.append((m, f, X))
    return LinearNDInterpolator(np.vstack(points), np.vstack(model)), surfaces
