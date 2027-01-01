"""Field lines outside of the separatrix on the wall side of the island, for ../make_grid.py --xpoint.

    W7X_COILS=... W7X_WALLS=... python3 outside_view.py [--iota -0.004] [--out .]

Points at rho = 1 to 1.4, rho^2 = u^2 + sin^2(pi v / 2), u > 0, in planes 24 degrees apart over one toroidal turn. The
coordinates of the island are continued: v along the island, and u times the half width of the island in that plane
across it. Lines are followed both ways to the targets, baffles or vessel. Near the X-points they are 100-200 m long
(the region between two islands), elsewhere a few m. Writes shadow_outside.txt: rho; v; part of the turn where the line is shorter than
SHORT, as in target_view.py; mean of 1/L there [1/m], with L at least SOLID.
"""
import argparse

import numpy as np

from beam_view import ALONG, IOTA, ORIGIN, PHI, island
from island_map import island_map
from target_view import SHORT, SOLID
from w7x import to_wall
from walls import Wall

RHO = np.array([1.0, 1.005, 1.01, 1.02, 1.03, 1.045, 1.06, 1.08, 1.1, 1.13, 1.16, 1.2, 1.25, 1.3, 1.4])
V = np.linspace(-1, 1, 61)
START = np.linspace(0.045, 0.0615, 14)
SHIFT = -0.04  # Of the phase: the average along the island has to be up-down symmetric, as the targets are


def outside(surface, rho, v, shift=SHIFT):
    """R, Z of points outside of the separatrix. surface: outermost one of island_map (m, phases, points)"""
    m, phase, X = surface[0], surface[1] + shift, surface[2]
    from scipy.special import ellipj, ellipk
    sn, cn, _, _ = ellipj(4 * ellipk(m) * phase, m)
    us, vs = -np.sqrt(m) * cn, 2 / np.pi * np.arcsin(np.clip(np.sqrt(m) * sn, -1, 1))
    w = np.linspace(-0.75, 0.75, 61)  # Away from the X-points, where u is small
    side = []
    for wall in (False, True):
        k = np.where((us > 0) == wall)[0]
        k = k[np.argsort(vs[k])]
        side.append(np.array([np.interp(w, vs[k], X[k, q]) for q in (0, 1)]).T)
    middle = [np.polynomial.Polynomial.fit(w, 0.5 * (side[0] + side[1])[:, q], 4) for q in (0, 1)]
    wall = [np.polynomial.Polynomial.fit(w, side[1][:, q], 4) for q in (0, 1)]
    # Half width of a model island with the same area and length
    fine = np.linspace(-np.arcsin(np.sqrt(m)) * 2 / np.pi, np.arcsin(np.sqrt(m)) * 2 / np.pi, 401)
    length = np.hypot(*[np.gradient(p(w), w) for p in middle]).mean()  # Per v
    area = 0.5 * abs((X[:-1, 0] * X[1:, 1] - X[1:, 0] * X[:-1, 1]).sum())
    width = area / length / (2 * np.trapezoid(np.sqrt(np.maximum(m - np.sin(np.pi * fine / 2) ** 2, 0)), fine))
    t = np.array([p.deriv()(v) for p in middle]).T
    normal = np.c_[t[:, 1], -t[:, 0]] / np.hypot(*t.T)[:, None]
    across = side[1] - side[0]
    if (np.array([np.interp(v, w, across[:, q]) for q in (0, 1)]).T * normal).sum() < 0:
        normal = -normal  # Towards the wall
    u = np.sqrt(np.maximum(rho**2 - np.sin(np.pi * v / 2) ** 2, 0))
    # From the outermost surface traced, or from the middle line near the X-points where that surface does not reach
    near = np.sqrt(np.maximum(m - np.sin(np.pi * v / 2) ** 2, 0))
    k = np.clip((0.8 - np.abs(v)) / 0.1, 0, 1)[:, None]
    at_wall, at_middle = (np.array([p(v) for p in q]).T for q in (wall, middle))
    return k * (at_wall + normal * ((u - near) * width)[:, None]) + (1 - k) * (at_middle + normal * (u * width)[:, None]), width


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--iota", type=float, default=IOTA)
    p.add_argument("--out", default=".")
    o = p.parse_args()
    wall = Wall()
    O, iota, turn = island(o.iota)
    L = []
    r, v = (q.ravel() for q in np.meshgrid(RHO, V, indexing="ij"))
    for degrees in range(0, 360, 24):
        _, surfaces = island_map(O, iota, turn, PHI, ALONG, start=START, other=PHI + degrees if degrees else None,
                                 gap=0.03, origin=ORIGIN)
        P, width = outside(surfaces[-1], r, v)
        ends = [to_wall(P[:, 0], P[:, 1], PHI + degrees, wall, d, 1000) for d in (1, -1)]
        L.append(sum(np.where(e[1] >= 0, e[0][:, 0], 1000) for e in ends).reshape(len(RHO), -1))
        print(f"plane {PHI + degrees:.0f}: rho = {np.sqrt(surfaces[-1][0]):.3f}, half width {1000 * width:.0f} mm", flush=True)
    L = np.maximum(np.array(L), SOLID)
    np.save(f"{o.out}/outside_lengths.npy", L)
    print("middle of the shadow: v =", ((L < SHORT).mean(0) @ V / (L < SHORT).mean(0).sum(1))[:10].round(2))
    L = np.concatenate([L, L[:, :, ::-1]])  # The rest of the asymmetry comes from the planes chosen
    short = L < SHORT
    inverse = np.where(short, 1 / L, 0).sum(0) / np.maximum(short.sum(0), 1)
    np.savetxt(f"{o.out}/shadow_outside.txt", np.c_[r, v, short.mean(0).ravel(), inverse.ravel()], fmt="%.4g",
               header=f"iota {o.iota:g}. rho, v, part in the shadow, mean 1/L there [1/m]")
    for i in (1, 4, 8, 12):
        print(f"rho {RHO[i]:.3f}: median L [m] at v = -1, -0.9 ... 1:", np.median(L, 0)[i, ::3].round(0).astype(int))
