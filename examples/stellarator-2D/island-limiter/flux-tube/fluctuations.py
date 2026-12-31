"""Fluctuations and transport in a flux tube run, on any number of processes.

    python3 fluctuations.py run grid.nc [--from t] [--plot out.png [--at t]]

Prints against time the rms of density and potential, their averages over the tube, the
diffusivity |flux| / |dn/dr| of the radial ExB flux, and the time of the last output; then for the
time after --from [us] (default: the last third) the binormal spectrum of phi and its growth rate,
and the diffusivity against radius. --plot: a figure with the growth, a cut across the field
(at the time --at [us], by default the last) and the flux.
"""
import argparse, glob, re

import numpy as np
from netCDF4 import Dataset

p = argparse.ArgumentParser()
p.add_argument("run")
p.add_argument("grid")
p.add_argument("--from", dest="start", type=float)
p.add_argument("--plot")
p.add_argument("--at", type=float)
o = p.parse_args()
np.set_printoptions(precision=3, suppress=True, linewidth=170)

files = sorted(glob.glob(f"{o.run}/BOUT.dmp.*.nc"), key=lambda f: int(re.findall(r"\d+", f)[-1]))
parts = {}
for f in files:
    with Dataset(f) as D:
        D.set_auto_mask(False)
        value = lambda v: float(np.ravel(D[v][...])[-1])
        t = np.array(D["t_array"][:])
        t = t[np.abs(t) < 1e20] / value("Omega_ci") * 1e6
        T0, N0 = value("Tnorm"), value("Nnorm")
        parts[int(value("PE_XIND")), int(value("PE_YIND"))] = (
            t, {v: np.array(D[v][:len(t)], dtype=float)[:, 2:-2, 2:-2] for v in ("Ne", "phi", "Pe")})
steps = min(len(q[0]) for q in parts.values())  # A run that is still writing
t = parts[0, 0][0][:steps]
nxpe, nype = (max(k[i] for k in parts) + 1 for i in (0, 1))
join = lambda v: np.concatenate([np.concatenate([parts[i, j][1][v][:steps] for j in range(nype)], 2)
                                 for i in range(nxpe)], 1)
n, phi = join("Ne") * N0, join("phi") * T0  # [time, x, y, z]
with Dataset(o.grid) as G:
    g = {k: np.array(G[k][2:-2]) for k in ("g11", "g33", "Bxy", "r", "J")}
nx, nz = n.shape[1], n.shape[-1]
part = slice(nx // 8, -(nx // 8))
fluctuation = lambda f: f - f.mean(-1, keepdims=True)
rms = lambda f: np.sqrt((fluctuation(f) ** 2).mean(-1))[:, part].mean((1, 2))
# Radial ExB velocity from the binormal derivative of phi with the local metric [m/s], up to the sign
kz = np.arange(nz // 2 + 1)
v = np.fft.irfft(1j * kz * np.fft.rfft(phi, axis=-1), nz, axis=-1) * (np.sqrt(g["g33"]) / g["Bxy"])[None, :, :, None]
flux = (fluctuation(n) * v).mean((2, 3))  # [time, x]
gradient = np.gradient(n.mean((2, 3)), g["r"], axis=1)
D_eff = np.abs(flux) / np.abs(gradient)
relative = rms(n) / n.mean((1, 2, 3)) * 100
s = np.unique(np.linspace(0, steps - 1, 12).astype(int))
print("t [us]              ", t[s])
print("n~ / n [%]          ", relative[s])
print("phi~ [V]            ", rms(phi)[s])
print("max of average phi  ", np.abs(phi.mean((2, 3))).max(1)[s])
print("|flux|/|dn/dr| m2/s ", D_eff[:, part].mean(1)[s])
late = t >= (o.start if o.start is not None else t[-1] * 2 / 3)
mode = np.sqrt((np.abs(np.fft.rfft(phi, axis=-1)[:, part]) ** 2).mean((1, 2))) / nz * 2
growth = [np.nan if late.sum() < 4 else np.polyfit(t[late], np.log(mode[late, k] + 1e-30), 1)[0] * 1e3 for k in kz[1:]]
print(f"After {t[late][0]:.1f} us: binormal mode, phi [V], growth rate [1e3/s]")
for k in kz[1:]:
    print(f"  {k:3d}  {mode[late, k].mean():8.4f}  {growth[k - 1]:8.1f}")
D_mean = np.abs(flux[late].mean(0)) / np.abs(gradient[late].mean(0))
show = slice(None, None, max(1, nx // 10))
print("distance from the O-point [cm]", g["r"][show] * 100, "\ndiffusivity [m^2/s]           ", D_mean[show])
if o.plot:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.9), constrained_layout=True)
    ax[0].semilogy(t, relative, color="#257de0", lw=2)
    ax[0].set(xlabel="Time [µs]", ylabel="Density fluctuations, rms [%]")
    ax[0].yaxis.set_major_formatter(lambda v, _: f"{v:g}")
    ax[0].yaxis.set_minor_formatter(lambda v, _: f"{v:g}" if f"{v:.0e}"[0] in "25" else "")
    width = 2 * np.pi / np.sqrt(g["g33"][:, n.shape[2] // 2]).mean()  # On the core side
    k = -1 if o.at is None else np.abs(t - o.at).argmin()
    cut = fluctuation(n)[k, :, n.shape[2] // 2] / n[k, :, n.shape[2] // 2].mean(-1, keepdims=True) * 100
    top = np.abs(cut).max()
    m = ax[1].pcolormesh(np.arange(nz + 1) / nz * width * 100, g["r"] * 100, np.c_[cut, cut[:, :1]], cmap="RdBu_r",
                         vmin=-top, vmax=top, shading="gouraud")
    fig.colorbar(m, ax=ax[1], label="Density fluctuation [%]")
    ax[1].set(xlabel="Along the surface [cm]", ylabel="Distance from the O-point [cm]", title=f"{t[k]:.0f} µs")
    ax[2].plot(g["r"] * 100, np.abs(flux[late].mean(0)) / 1e20, color="#257de0", lw=2)
    ax[2].set(xlabel="Distance from the O-point [cm]", ylabel="ExB particle flux [10$^{20}$ m$^{-2}$ s$^{-1}$]", ylim=(0, None),
              title=f"Average after {t[late][0]:.0f} µs")
    fig.savefig(o.plot, dpi=150)
