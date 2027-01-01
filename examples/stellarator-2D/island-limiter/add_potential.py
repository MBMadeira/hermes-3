"""Prepare a restart file of the recycling case for the exb case.

    python3 add_potential.py recycling/BOUT.restart.0.nc grid.nc exb/BOUT.restart.0.nc [sigma_perp]

Adds the potential for which the current is divergence-free in the plasma of the
restart file, with the same Ohm's law and sheath condition as the current_balance
and sheath_boundary_simple (or target_shadow) components. sigma_perp [S/m] must
be the value in BOUT.inp (default 3e-2). Starting from a
potential that is out of balance forces very short timesteps.
"""
import shutil
import sys

import netCDF4 as nc
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve

Tnorm, Nnorm, lnL = 100.0, 1e19, 14.0
qe, me, mp = 1.602176634e-19, 9.1093837e-31, 1.67262192595e-27
Cs0 = np.sqrt(qe * Tnorm / mp)


def balance(G, n, Te, Ti, Mv, sigma_perp):
    """phi [V] without guard cells. G: grid file. n [m^-3], Te, Ti [eV] and ion velocity Mv [m/s] without guard cells"""
    g = lambda k: np.asarray(G[k][2:-2, :])
    J, g11, g_22, dx, dy = (g(k) for k in ("J", "g11", "g_22", "dx", "dy"))
    nx, ny = n.shape
    halves = "ix_separatrix" in G.variables  # Rows outside of the separatrix: two separate halves, each periodic
    nopen = max(min(int(G["ix_separatrix" if halves else "ixseps1"][...]) - 2, nx), 0)  # First open row
    shadow = g("shadow_inv_length") if "shadow_inv_length" in G.variables else 0 * J
    connected = 1 - (g("shadow_part") if "shadow_part" in G.variables else 0 * J)  # ending_lines of current_balance
    idx = np.arange(nx * ny).reshape(nx, ny)
    sig = lambda T: 1.96 * qe**2 * 3.44e11 * T**1.5 / (lnL * me)
    area = J / np.sqrt(g_22)
    dl = np.sqrt(g_22) * dy
    inside, outside = slice(0, nopen), slice(nopen, None)
    cells = np.arange(ny - 1)
    if halves:
        links = [(cells, cells + 1, inside), (np.array([ny - 1]), np.array([0]), inside)]
        for c in (np.arange(ny // 2), np.arange(ny // 2, ny)):
            links.append((c, np.roll(c, -1), outside))
    else:
        links = [(cells, cells + 1, slice(None)), (np.array([ny - 1]), np.array([0]), inside)]
    has_target = nopen < nx and not halves
    phi = np.full((nx, ny), 2.8 * (Te[nopen:, [0, -1]] if has_target else Te).mean())
    for iteration in range(100):
        R = np.zeros((nx, ny))  # Net current out of each cell / (dx dz)
        rows, cols, vals = [], [], []

        def add(r, c, v):
            rows.append(np.ravel(r)), cols.append(np.ravel(c)), vals.append(np.ravel(v))

        # Parallel current at the faces between cells a and b = a + 1
        for a, b, xs in links:
            Ta, Tb = Te[xs][:, a], Te[xs][:, b]
            T = 0.5 * (Ta + Tb)
            c = sig(T) / (0.5 * (dl[xs][:, a] + dl[xs][:, b])) * 0.5 * (
                area[xs][:, a] + area[xs][:, b]) * np.minimum(connected[xs][:, a], connected[xs][:, b])
            I = c * (1.71 * (Tb - Ta) + T * np.log(n[xs][:, b] / n[xs][:, a])
                     - phi[xs][:, b] + phi[xs][:, a])
            R[xs][:, a] += I
            R[xs][:, b] -= I
            ia, ib = idx[xs][:, a], idx[xs][:, b]
            add(ia, ia, c), add(ia, ib, -c), add(ib, ib, c), add(ib, ia, -c)
        # Current into the sheaths
        for e, i, s in [(0, 1, -1), (-1, -2, 1)] if has_target else []:
            o = slice(nopen, None)
            face = lambda q: 0.5 * (q[o, e] + q[o, e] ** 2 / q[o, i])
            ns, ts, tis = face(n), face(Te), face(Ti)
            ps = 1.5 * phi[o, e] - 0.5 * phi[o, i]
            cs = np.sqrt(qe * (ts + tis) / (2 * mp))
            ve = np.sqrt(qe * ts / (2 * np.pi * mp / 1836)) * np.exp(-ps / ts)
            R[o, e] += qe * ns * (np.maximum(s * Mv[o, e], cs) - ve) * area[o, e]
            d = qe * ns * ve / ts * area[o, e]
            add(idx[o, e], idx[o, e], 1.5 * d), add(idx[o, e], idx[o, i], -0.5 * d)
        # Current to the targets in their shadow
        ve = np.sqrt(qe * Te / (2 * np.pi * mp / 1836)) * np.exp(-np.maximum(phi, 0) / Te)
        c = qe * n * shadow * J * dy
        R += c * (np.sqrt(qe * (Te + Ti) / (2 * mp)) - ve)
        add(idx, idx, c * ve / Te)
        # Radial current; none through the boundaries
        c = sigma_perp * (J * g11)[:-1] * dy[:-1] / dx[:-1]
        c = 0.5 * (c + sigma_perp * (J * g11)[1:] * dy[1:] / dx[1:])
        I = c * (phi[:-1] - phi[1:])
        # The parallel terms are per dx: divide by the cell width
        R[:-1] += I / dx[:-1]
        R[1:] -= I / dx[1:]
        a, b = idx[:-1], idx[1:]
        add(a, a, c / dx[:-1]), add(a, b, -c / dx[:-1])
        add(b, b, c / dx[1:]), add(b, a, -c / dx[1:])
        M = coo_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))))
        step = -spsolve(M.tocsr(), R.ravel()).reshape(nx, ny)
        phi += np.clip(step, -20, 20)
        if abs(step).max() < 1e-6:
            break
    print(f"{iteration + 1} iterations, last change {abs(step).max():.1e} V")
    print("phi [V]: O-point %.0f, outer edge %.0f to %.0f" % (phi[0].mean(), phi[-1].min(), phi[-1].max()))
    if has_target:
        ends = phi[nopen:, [0, -1]]
        print("phi at the targets [V]: %.0f to %.0f" % (ends.min(), ends.max()))
    return phi


if __name__ == "__main__":
    shutil.copy(sys.argv[1], sys.argv[3])
    G = nc.Dataset(sys.argv[2])
    D = nc.Dataset(sys.argv[3], "r+")
    f = lambda k: np.asarray(D[k][2:-2, 2:-2, 0])
    n = f("Nd+")
    phi = balance(G, n * Nnorm, f("Pe") / n * Tnorm, f("Pd+") / n * Tnorm, f("NVd+") / n / 2 * Cs0,
                  float(sys.argv[4]) if len(sys.argv) > 4 else 3e-2)
    full = np.zeros(D["Nd+"].shape)
    full[2:-2, 2:-2, 0] = phi / Tnorm
    full[:, :2], full[:, -2:] = full[:, 2:3], full[:, -3:-2]
    full[:2], full[-2:] = full[2:3], full[-3:-2]
    v = D["phi"] if "phi" in D.variables else D.createVariable("phi", "f8", D["Nd+"].dimensions)
    v.setncatts({k: D["Nd+"].getncattr(k) for k in D["Nd+"].ncattrs()})
    v[:] = full
    D["tt"][...] = 0.0
    D.close()
