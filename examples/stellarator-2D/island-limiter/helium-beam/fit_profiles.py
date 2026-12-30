"""Fit the island model to the helium beam profiles of Flom et al., arXiv:2312.01240.

    python3 fit_profiles.py low|high --hermes path/to/hermes-3 [--drift] [--uniform]
                            [--start n T D0 D1 [R]] [--iterations 6] [--out directory]

Varies the density [1e19 m^-3] and temperature [eV] at the separatrix, and D [m^2/s] at the
O-point and at the separatrix (linear in the flux in between), with chi = 1.5 D and
viscosity = D. At high density also the recycling R in the shadow. The model is taken along
the real beam (beam_view.txt, from beam_view.py). Least squares in the logarithm of Te and
n, with a prior for the edge values (extrapolated from the beam) and a very weak one for
the rest. The slopes come from one run per parameter, then Broyden's updates.
--drift: with the full ExB drift, each run restarted from the best one so far.
--uniform: the same D everywhere.

A run takes 1-2 minutes without and 3-8 minutes with drift, on one core. Every run is
checked: transport coefficients and edge values used by Hermes-3 are the ones asked for,
and nothing changes by more than 1% in the last output.
"""
import argparse, os, re, shutil, subprocess, sys, time

import numpy as np
from netCDF4 import Dataset
from scipy.interpolate import RegularGridInterpolator

here = os.path.dirname(os.path.abspath(__file__))
# Fig. 3, read by eye: r - r_sep [cm]; Te [eV] and n [1e18 m^-3] at line-averaged densities of
# 0.7e19 (low) and 6e19 m^-3 (high)
R_BEAM = np.array([2.05, 2.35, 2.65, 2.95, 3.22, 3.52, 3.82, 4.1, 4.4, 4.7, 5.0, 5.28, 5.57, 5.87, 6.17, 6.46,
                   6.76, 7.05, 7.35, 7.65])
MEASURED = {
    "low": ([74, 68, 62, 57, 52.5, 48.5, 44, 40, 36, 32, 28, 25.3, 25, 26.7, 30, 35, 41, 45, 49, 52.5],
            [1.7, 1.65, 1.55, 1.5, 1.4, 1.3, 1.25, 1.2, 1.15, 1.1, 1.1, 1.1, 1.1, 1.1, 1.1, 1.05, 1.0, 0.9, 0.8, 0.7]),
    "high": ([29, 28, 27, 26, 24, 23, 21.5, 20.5, 19.5, 18.5, 17.3, 17, 16.5, 16.7, 16.8, 17, 17, 17.3, 17.6, 18],
             [49, 43, 38, 33, 29, 25.5, 23.5, 22, 21, 20.3, 19, 18, 17.2, 17, 16.8, 17.3, 18.2, 18.6, 18.8, 18.9])}
EDGE = {"low": (0.24, 110), "high": (5.5, 36)}
CHI_OVER_D = 1.5
SHOW = [2.05, 3, 4, 4.8, 5.45, 6.1, 7, 7.65]


def last(D, name):
    """Last output of a variable, without guard cells. [y] for the runs of make_case.py"""
    t = np.ma.filled(D["t_array"][:], np.nan)
    v = np.ma.filled(D[name][np.where(np.abs(t) < 1e20)[0][-1]], np.nan).squeeze()
    return v[2:-2, 2:-2]


def on_beam(run, grid, r=R_BEAM):
    """Te [eV] and n [1e18 m^-3] on the helium beam. In the hole at the O-point: linear"""
    b = np.loadtxt(f"{here}/beam_view.txt")
    with Dataset(f"{run}/BOUT.dmp.0.nc") as D, Dataset(grid) as G:
        n, T = last(D, "Nd+") * 10, last(D, "Pe") / last(D, "Nd+") * 100
        rho = np.array(G["rho"][2:-2])
    y = (np.arange(-1, n.shape[1] + 1) + 0.5) * 2 * np.pi / n.shape[1]

    def sample(q, r):
        u, v = np.interp(r, b[:, 0], b[:, 1]), np.interp(r, b[:, 0], b[:, 2])
        radius = np.clip(np.hypot(u, np.sin(np.pi * v / 2)), rho[0], rho[-1])
        f = RegularGridInterpolator((rho, y), np.c_[q[:, -1:], q, q[:, :1]])
        return f(np.c_[radius, np.mod(np.arctan2(v, u), 2 * np.pi)])

    fine = b[np.hypot(b[:, 1], np.sin(np.pi * b[:, 2] / 2)) < rho[0], 0]
    hole = np.array([fine[0] - 0.05, fine[-1] + 0.05])
    return [np.where((r > hole[0]) & (r < hole[1]), np.interp(r, hole, sample(q, hole)), sample(q, r)) for q in (T, n)]


def check(run, grid, n, T, D0, D1):
    with Dataset(f"{run}/BOUT.dmp.0.nc") as D, Dataset(grid) as G:
        rho = np.array(G["rho"][2:-2])
        for name, factor in (("anomalous_D_d+", 1), ("anomalous_D_e", 1), ("anomalous_nu_d+", 1),
                             ("anomalous_Chi_d+", CHI_OVER_D), ("anomalous_Chi_e", CHI_OVER_D)):
            used = np.array(D[name][:]).squeeze()
            used = (used[-1] if used.ndim == 3 else used)[2:-2, 4] * D[name].conversion
            assert np.allclose(used, factor * (D0 + (D1 - D0) * rho**2), rtol=1e-3), f"{run}: {name}"
        t = np.ma.filled(D["t_array"][:], np.nan)
        k = np.where(np.abs(t) < 1e20)[0][-1]
        N, P = (np.array(D[v][:]).squeeze() for v in ("Nd+", "Pe"))
        core = N.shape[2] // 2
        for q, wanted in ((N, n), (P, n * T / 100)):
            assert abs((q[k, -2, core] + q[k, -3, core]) / 2 / wanted - 1) < 0.01, f"{run}: edge"
        change = np.abs(N[k, 2:-2, 2:-2] / N[k - 1, 2:-2, 2:-2] - 1).max()
        return change < 0.01


p = argparse.ArgumentParser()
p.add_argument("density", choices=MEASURED)
p.add_argument("--hermes", required=True)
p.add_argument("--drift", action="store_true")
p.add_argument("--uniform", action="store_true")
p.add_argument("--start", type=float, nargs="+")
p.add_argument("--iterations", type=int, default=6)
p.add_argument("--out", default="fit")
o = p.parse_args()
o.hermes = os.path.abspath(o.hermes)
os.makedirs(o.out, exist_ok=True)
os.chdir(o.out)
high = o.density == "high"
Te, ne = (np.array(q) for q in MEASURED[o.density])
sigma = 0.03
start = o.start or [*EDGE[o.density], 0.02, 0.4] + ([0.5] if high else [])
reference = np.log([*EDGE[o.density], 0.1, 0.3] + ([0.05] if high else []))
width = np.array([0.2, 0.15, 1.5, 1.5] + ([1.0] if high else []))
low_limit = np.log([1e-3, 1, 0.003, 0.01] + ([0.03] if high else []))
high_limit = np.log([6.0 if high else 9.0, 400, 3, 3] + ([0.7] if high else []))  # n < line average; R > 0.3
x = np.log(start)
if high:
    x[4] = np.log(1 - start[4])  # The parameter is log(1 - R)
if o.uniform:
    keep = [i for i in range(len(x)) if i != 2]
    x, reference, width, low_limit, high_limit = (q[keep] for q in (x, reference, width, low_limit, high_limit))
# The measured density near the separatrix has large error bars at high density
weight_n = np.where(R_BEAM < 3.2, 0.4, 1.0) if high else np.ones(len(R_BEAM))
count = 0


def hermes(directory, *restart):
    with open(f"{directory}.log", "w") as log:
        subprocess.run([o.hermes, "-d", directory, *restart, "input:error_on_unused_options=false"], stdout=log,
                       stderr=subprocess.STDOUT, timeout=3000, check=True)


def residual(x, previous):
    """One run. previous: name of the run to start from"""
    global count
    values = np.exp(x)
    if o.uniform:
        values = np.insert(values, 2, values[2])
    n, T, D0, D1 = values[:4]
    R = 1 - values[4] if high else 0.95
    name, begin = f"run{count}", time.time()
    count += 1
    subprocess.run([sys.executable, f"{here}/../make_case.py", "standard", "--density", o.density, "--target", "traced",
                    "--shadow-length", "40", "--neutrals", "leave", "--core", str(n), str(T), "--D", str(D1),
                    "--D-centre", str(D0), "--chi", str(CHI_OVER_D * D1), "--chi-centre", str(CHI_OVER_D * D0),
                    "--shadow-recycling", str(R), "--sigma-perp", str(sigma), "--name", name], check=True,
                   stdout=subprocess.DEVNULL)
    kind = "exb" if o.drift else "recycling"
    d = f"{name}-{kind}"
    if o.drift and previous is None:  # From a case without drift
        recycling = f"{name}-recycling"
        hermes(recycling)
        subprocess.run([sys.executable, f"{here}/../add_potential.py", f"{recycling}/BOUT.restart.0.nc", f"{d}/grid.nc",
                        f"{d}/BOUT.restart.0.nc", str(sigma)], check=True, stdout=subprocess.DEVNULL)
    elif previous:
        shutil.copy(f"{previous}-{kind}/BOUT.restart.0.nc", d)
    if previous:  # Large steps: 50 ms in all
        t = open(f"{d}/BOUT.inp").read()
        t = re.sub(r"(?m)^nout = .*\ntimestep = .*", "nout = 6\ntimestep = 2e6", t, count=1)
        open(f"{d}/BOUT.inp", "w").write(t)
    hermes(d, *(["restart"] if o.drift or previous else []))
    steady = check(d, f"{d}/grid.nc", n, T, D0, D1)
    T_model, n_model = on_beam(d, f"{d}/grid.nc")
    q = np.r_[np.log(T_model / Te), np.log(n_model / ne)]
    rms = [np.sqrt(np.mean(s**2)) for s in np.split(q, 2)]
    print(f"{name}: n {n:.3f} T {T:.0f} D {D0:.3f} to {D1:.3f} R {R:.2f} | rms Te {rms[0]:.3f} n {rms[1]:.3f} | Te",
          np.interp(SHOW, R_BEAM, T_model).round(0), "n", np.interp(SHOW, R_BEAM, n_model).round(2),
          f"{time.time() - begin:.0f} s", "" if steady else "NOT STEADY", flush=True)
    q[len(Te):] *= weight_n
    return np.r_[q, (x - reference) / width * 0.075 * np.sqrt(20 / len(x))], name


f, best = residual(x, None)
J = np.zeros((len(f), len(x)))
for i in range(len(x)):
    step = 0.12 if i < 2 else 0.4
    J[:, i] = (residual(x + step * (np.arange(len(x)) == i), best)[0] - f) / step
damping = 0.1
for _ in range(o.iterations):
    dx = -np.linalg.solve(J.T @ J + damping * np.eye(len(x)), J.T @ f)
    dx = np.clip(x + np.clip(dx, -0.9, 0.9), low_limit, high_limit) - x
    if np.abs(dx).max() < 1e-3:
        break
    g, name = residual(x + dx, best)
    J += np.outer(g - f - J @ dx, dx) / (dx @ dx)
    if g @ g < f @ f:
        gain = 1 - (g @ g) / (f @ f)
        x, f, best, damping = x + dx, g, name, damping / 3
        if gain < 0.01:
            break
    else:
        damping *= 6
print("Best:", best)
