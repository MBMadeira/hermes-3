"""Fluctuations and transport in a flux tube run (one process).

    python3 fluctuations.py run grid.nc

Prints against time the rms of density and potential, the amplitude and growth rate of the
binormal wavenumbers, and for the last output the radial ExB flux with the diffusivity
that would give it.
"""
import sys

import numpy as np
from netCDF4 import Dataset

run, grid = sys.argv[1:3]
np.set_printoptions(precision=3, suppress=True, linewidth=160)
with Dataset(f"{run}/BOUT.dmp.0.nc") as D:
    D.set_auto_mask(False)
    t = np.array(D["t_array"][:])
    keep = np.abs(t) < 1e20
    value = lambda v: float(np.ravel(D[v][...])[-1])
    t = t[keep] / value("Omega_ci") * 1e6
    n, phi = (np.array(D[v][:])[keep][:, 2:-2, 2:-2] for v in ("Ne", "phi"))
    phi = phi * value("Tnorm")
with Dataset(grid) as G:
    q = {k: np.array(G[k][2:-2]) for k in ("g11", "g33", "Bxy", "r", "dx")}
part = slice(8, -8)
rms = lambda f: np.sqrt(((f - f.mean(-1, keepdims=True)) ** 2).mean(-1))[:, part].mean((1, 2))
s = max(1, len(t) // 10)
print("t [us]     ", t[::s], "\nn~ / n [%] ", (rms(n) / n[0].mean() * 100)[::s], "\nphi~ [V]   ", rms(phi)[::s])
mode = np.sqrt((np.abs(np.fft.rfft(phi, axis=-1)[:, part]) ** 2).mean((1, 2))) / phi.shape[-1] * 2
half = len(t) // 2
print("binormal mode, amplitude of phi [V], growth rate in the second half [1e3/s]")
for k in range(1, mode.shape[1]):
    print(f"  {k:3d}  {mode[-1, k]:.4f}  {np.polyfit(t[half:], np.log(mode[half:, k] + 1e-30), 1)[0] * 1e3:8.1f}")
# Radial ExB velocity -grad phi_z / B with the local metric; flux through the surface over its gradient
kz = np.fft.rfftfreq(phi.shape[-1], 1 / phi.shape[-1])
v = np.fft.irfft(1j * kz * np.fft.rfft(phi[-1], axis=-1), phi.shape[-1], axis=-1)
v *= (np.sqrt(q["g33"]) / q["Bxy"])[:, :, None]  # [m/s], up to the sign
N = n[-1] * 1e19
flux = np.abs(((N - N.mean(-1, keepdims=True)) * v).mean((1, 2)))
D_eff = flux / np.abs(np.gradient(N.mean((1, 2)), q["r"]))
print("distance from the O-point [cm]", (q["r"][::6] * 100).round(1), "\n|flux| / |dn/dr| [m^2/s]      ", D_eff[::6])
