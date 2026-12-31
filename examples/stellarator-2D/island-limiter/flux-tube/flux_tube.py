"""Grid for turbulence in a flux tube of the W7-X island (standard configuration, vacuum field).

    W7X_COILS=... python3 flux_tube.py nx ny out.nc [--width 0.03] [--r 0.006 0.056] [--scale 1] [--curvature 1]

Radially from near the O-point to the separatrix, on the core side in the plane of the helium
beam (toroidal angle 12 degrees); along the field half a toroidal turn to each side (36 m);
--width: binormal width there [m]. ny must divide 180. --scale 0.2: an island of the same shape
with all distances across the field 5 times smaller (after --r and --width), and the same
length and curvature of the field lines. --curvature: factor on the curvature, for tests. Metric, magnetic shear and curvature
are those along the traced field lines, from the displacement of neighbouring lines.

x: flux, with B = grad z x grad x [T m^2]; y: toroidal angle; z: binormal angle, 0 to 2 pi over
the width. For the shifted metric (x and z orthogonal, zShift from the shear). The ends of the
tube are joined, with the shear in ShiftAngle: the usual approximation for a tube that does
not close on itself. The curvature is b x grad(ln B).
"""
import argparse, os, sys

import numpy as np
from netCDF4 import Dataset

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "helium-beam"))
from w7x import field, o_point, trace

p = argparse.ArgumentParser()
p.add_argument("nx", type=int)
p.add_argument("ny", type=int)
p.add_argument("out")
p.add_argument("--width", type=float, default=0.03)
p.add_argument("--r", type=float, nargs=2, default=(0.006, 0.056))
p.add_argument("--scale", type=float, default=1.0)
p.add_argument("--curvature", type=float, default=1.0)
o = p.parse_args()
if 180 % o.ny:
    p.error("ny must divide 180")
PHI, NX, every = 12.0, o.nx + 4, 360 // o.ny
O, _, _ = o_point(5.333, 0.979, PHI)
a = np.radians(10)
radial, binormal = np.array([np.sin(a), -np.cos(a)]), np.array([np.cos(a), np.sin(a)])
dr = (o.r[1] - o.r[0]) / o.nx
r = np.maximum(o.r[0] + dr * (np.arange(NX) - 1.5), 1e-3)
e = 2e-4  # Distance of the neighbouring lines [m]
start = np.concatenate([O + np.outer(r, radial) + s * e * v
                        for s, v in ((0, radial), (1, radial), (-1, radial), (1, binormal), (-1, binormal))])
ends = []
for direction in (-1, 1):
    out, count = trace(*start.T, PHI, 180, direction, 1)
    assert count.min() == 180, "left the grid"
    ends.append(out[:, :, :2])
X = np.concatenate([ends[0][:, ::-1], start[:, None], ends[1]], 1).reshape(5, NX, 361, 2)  # Every degree


def geometry(j):
    """b, grad ln B, B, and the gradients of the radial and binormal labels at degree j"""
    R, Z = X[0, :, j].T
    b, grad_lnB, B = field(R, Z, PHI - 180 + j)
    Dr, Ds = (X[1, :, j] - X[2, :, j]) / 2 / e, (X[3, :, j] - X[4, :, j]) / 2 / e
    det = Dr[:, 0] * Ds[:, 1] - Dr[:, 1] * Ds[:, 0]
    gr = np.c_[Ds[:, 1] / det, 0 * R, -Ds[:, 0] / det]
    gs = np.c_[-Dr[:, 1] / det, 0 * R, Dr[:, 0] / det]
    for g in (gr, gs):  # The labels are constant along the field
        g[:, 1] = -(b[:, 0] * g[:, 0] + b[:, 2] * g[:, 2]) / b[:, 1]
        g /= o.scale
    return R, Z, b, grad_lnB, B, gr, gs


_, _, b, _, B, gr, gs = geometry(180)
kz = 2 * np.pi / o.width
area = (np.cross(gs, gr) * b).sum(1)
sign, dxdr = np.sign(area[NX // 2]), B / np.abs(area) / kz
forward = b[0, 1] > 0  # y increases along B


def shift(j):
    """Integrated shear: z orthogonal to x is z + shift"""
    *_, gr, gs = geometry(j)
    gx, gz = gr * dxdr[:, None], sign * kz * gs
    shear = -(gx * gz).sum(1) / (gx * gx).sum(1)
    s = np.r_[0, np.cumsum((shear[1:] * dxdr[1:] + shear[:-1] * dxdr[:-1]) / 2 * dr)]
    return s - s[NX // 2], shear


names = "J g11 g22 g33 g12 g13 g23 g_11 g_22 g_33 g_12 g_13 g_23 Bxy hthe Bpxy Rxy Zxy zShift bxcvx bxcvy bxcvz"
V = {k: np.zeros((NX, o.ny)) for k in names.split()}
error = 0
for i in range(o.ny):
    j = every // 2 + i * every
    j = j if forward else 360 - j
    R, Z, b, grad_lnB, B, gr, gs = geometry(j)
    gx, gz = gr * dxdr[:, None], sign * kz * gs
    V["zShift"][:, i], shear = shift(j)
    gz_orthogonal = gz + shear[:, None] * gx
    error = max(error, np.abs((np.cross(gz, gx) * b).sum(1) / B - 1).max())
    curvature = np.cross(b, grad_lnB)
    gy = np.abs(b[:, 1]) / R  # b . grad y
    g11, g33 = (gx**2).sum(1), (gz_orthogonal**2).sum(1)
    for k, v in dict(J=1 / B / gy, g11=g11, g22=gy**2, g33=g33, g_11=1 / g11, g_22=1 / gy**2, g_33=1 / g33, Bxy=B,
                     hthe=1 / gy, Bpxy=B, Rxy=R, Zxy=Z, bxcvx=(curvature * gx).sum(1),
                     bxcvz=(curvature * gz_orthogonal).sum(1)).items():
        V[k][:, i] = v
# Over a complete flux surface the radial (geodesic) curvature averages to zero. Over the tube it
# does not, and would drive a net radial current that charges up the plasma without limit. Hermes-3
# divides by B: weight with J / B
weight = V["J"] / V["Bxy"]
V["bxcvx"] -= ((V["bxcvx"] * weight).sum(1) / weight.sum(1))[:, None]
for k in ("bxcvx", "bxcvz"):
    V[k] *= o.curvature
first, last = (shift(j)[0] for j in ((0, 360) if forward else (360, 0)))
with Dataset(o.out, "w") as D:
    D.createDimension("x", NX)
    D.createDimension("y", o.ny)
    for k, v in dict(nx=NX, ny=o.ny, ixseps1=NX, ixseps2=NX, jyseps1_1=-1, jyseps2_1=o.ny // 2 - 1,
                     jyseps1_2=o.ny // 2 - 1, jyseps2_2=o.ny - 1, ny_inner=o.ny // 2, y_boundary_guards=0).items():
        D.createVariable(k, "i4")[...] = v
    V["dx"] = np.repeat(dxdr[:, None] * dr, o.ny, 1)
    V["dy"] = np.full((NX, o.ny), 2 * np.pi / o.ny)
    for k, v in V.items():
        D.createVariable(k, "f8", ("x", "y"))[:] = v
    for k, v in dict(ShiftAngle=last - first, r=r * o.scale).items():
        D.createVariable(k, "f8", ("x",))[:] = v
normal = V["bxcvz"][NX // 2] / np.sqrt(V["g33"][NX // 2])
print(f"B {V['Bxy'].min():.2f} to {V['Bxy'].max():.2f} T; flux conserved to {error:.1e}; normal curvature at mid radius {normal.min():.2f} to {normal.max():.2f} 1/m")
