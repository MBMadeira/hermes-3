"""Set up the runs of one W7-X configuration, with the density and temperature
outside the island taken from measurements instead of a heating source.

    python3 make_case.py low|standard|high [--density low|high] [--drift f]
                         [--nx 32] [--ny 64] [--D 0.5] [--chi 1.5]
                         [--core n T] [--wall n T] [--target plate|radial|shadow|traced]
                         [--limiter 0.35] [--tilt 0] [--shadow-length 60]
                         [--neutrals keep|leave] [--recycling 0.95] [--carbon 0]
                         [--sigma-perp s] [--D-centre D0] [--chi-centre chi0]
                         [--nu nu] [--shadow-recycling R] [--name directory-prefix]

Makes the directories <config>-recycling and <config>-exb, each with a grid and
an input file made from recycling/BOUT.inp and exb/BOUT.inp:
  - fixed density and temperature (Te = Ti) at the outer boundary, one pair on the
    core-facing half and one on the wall-facing half [1e19 m^-3, eV]
  - no volume source; D = 0.5 and chi = 1.5 m^2/s
--density (standard only): the ends of the density scan of Flom et al.,
arXiv:2312.01240, line-averaged 0.7e19 m^-3 at 1 MW and 6e19 m^-3 at 4 MW, with
their D = 0.2 and chi = 1.5 m^2/s. The directories are then called
standard-lowdens-* and standard-highdens-*.
Then prints the commands to run.
--target: plate and radial are walls, shadow is a loss behind a line (see
make_grid.py). --limiter: distance of the target or of that line from the O-point,
over the island half width. traced (standard only): the shadow of the real targets on
the flux surfaces of the island; use --shadow-length 40. --tilt: its tilt. --shadow-length: length of the field
lines behind the line [m].
--neutrals leave: neutrals that reach the outer boundary leave the island. keep: they
are reflected there.
--nu: anomalous viscosity. Default: the same as D, also its profile. A viscosity much
larger than D holds pressure differences along the field line near the O-point.
--D-centre, --chi-centre: values at the O-point. D and chi then rise linearly with the
flux to --D and --chi at the separatrix.
--recycling: fraction of the target flux that comes back as neutrals ionised inside
the island. --carbon: fixed carbon fraction for radiation, on all surfaces.
"""
import argparse, os, re, subprocess, sys

import numpy as np
from netCDF4 import Dataset

here = os.path.dirname(os.path.abspath(__file__))

# (density [1e19 m^-3], temperature [eV]) on the core side and on the wall side.
# Read by eye from figures, 20-30% at best. See README.md for the sources.
VALUES = {
    "standard": ((1.2, 50), (0.4, 17)),
    "low": ((1.2, 60), (0.5, 18)),  # core side: an estimate, no measurement found
    # Measured at the outer edge of the island: about (0.1, 9). With that the drift
    # case needs very small timesteps; these are the values near the O-point radius.
    "high": ((1.5, 55), (0.25, 13)),
}

# Fig. 3 of Flom et al., measured from 2 cm outside the separatrix and extrapolated to
# it. The high density is not extrapolated: it would exceed the line average. Nothing
# was measured on the short wall side, between the plate and the X-points: zero gradient.
SCAN = {"low": ((0.24, 110), None), "high": ((5.0, 36), None)}

p = argparse.ArgumentParser()
p.add_argument("config", choices=VALUES)
p.add_argument("--drift", type=float, default=1.0)
p.add_argument("--nx", type=int, default=32)
p.add_argument("--ny", type=int, default=64)
p.add_argument("--density", choices=SCAN)
p.add_argument("--target", choices=("plate", "radial", "shadow", "traced"), default="plate")
p.add_argument("--tilt", type=float, default=0.0)
p.add_argument("--shadow-length", type=float, default=60.0)
p.add_argument("--neutrals", choices=("keep", "leave"), default="keep")
p.add_argument("--sigma-perp", type=float)
p.add_argument("--limiter", type=float)
p.add_argument("--recycling", type=float, default=0.95)
p.add_argument("--carbon", type=float, default=0.0)
p.add_argument("--D", type=float)
p.add_argument("--chi", type=float, default=1.5)
p.add_argument("--nu", type=float)
p.add_argument("--shadow-recycling", type=float)
p.add_argument("--name")
p.add_argument("--D-centre", type=float)
p.add_argument("--chi-centre", type=float)
p.add_argument("--core", type=float, nargs=2)
p.add_argument("--wall", type=float, nargs=2)
o = p.parse_args()
if o.density and o.config != "standard":
    p.error("--density is for standard")
closed = o.target in ("shadow", "traced")  # No wall
if o.target == "traced" and o.config != "standard":
    p.error("--target traced is for standard")
profile = o.D_centre is not None or o.chi_centre is not None
values = SCAN[o.density] if o.density else VALUES[o.config]
D = o.D or (0.2 if o.density else 0.5)
(nc, Tc), wall = o.core or values[0], o.wall or values[1]  # wall None: zero gradient
# Anomalous perpendicular conductivity [S/m]: larger at high density, as for an ion
# viscosity. With 3e-2 the high density case does not converge at the target
sigma = o.sigma_perp or (0.15 if o.density == "high" else 0.03)
name = o.name or o.config + (f"-{o.density}dens" if o.density else "")


def edge(core, wall):
    if wall is None:
        return f"partial_dirichlet({core:.6g}, mesh:side)"
    return f"dirichlet({wall:.6g} + {core - wall:.6g} * mesh:side)"


for case in ("recycling", "exb"):
    d = f"{name}-{case}"
    os.makedirs(d, exist_ok=True)
    subprocess.run([sys.executable, f"{here}/make_grid.py", str(o.nx), str(o.ny), f"{d}/grid.nc",
                    "--config", o.config, "--no-sources", "--target", o.target,
                    *(["--limiter", str(o.limiter)] if o.limiter is not None else []),
                    *(["--D", str(D if o.D_centre is None else o.D_centre), str(D), "--chi",
                       str(o.chi if o.chi_centre is None else o.chi_centre), str(o.chi)] if profile else []),
                    "--tilt", str(o.tilt), "--shadow-length", str(o.shadow_length),
                    "--drift", str(o.drift if case == "exb" else 1.0)], check=True)
    # 1 on the core-facing half and 0 on the wall-facing half. The angle around the
    # O-point goes from one end of the target to the other and is packed towards it,
    # except with the shadow, where it is uniform.
    with Dataset(f"{d}/grid.nc") as g:
        a, b = float(g["theta_target"][-1]), float(g["theta_end"][-1])
    yy = "y" if closed else "(y - 0.75*sin(y))"
    side = f"0.5 * (1 - tanh(cos({a:.4f} + {(b - a) / 2 / np.pi:.4f}*{yy}) / 0.2))"
    t = open(f"{here}/{case}/BOUT.inp").read()
    t = "# Made by make_case.py\n" + t[t.index("nout"):]
    t = re.sub(r"(?m)^file = .*", f"file = {d}/grid.nc\nside = {side}   # 1: core side", t)
    pc = nc * Tc / 100  # Tnorm = 100 eV, Nnorm = 1e19
    nw, pw = (wall[0], wall[0] * wall[1] / 100) if wall else (None, None)
    for sec, c, w in (("Nd+", nc, nw), ("Pd+", pc, pw), ("Pe", pc, pw)):
        t, n = re.subn(rf"(?m)^\[{re.escape(sec)}\]\nfunction = .*\nbndry_all = neumann",
                       f"[{sec}]\nfunction = {w or 0.5 * c:.6g}\nbndry_all = neumann\n"
                       f"bndry_xout = {edge(c, w)}", t)
        assert n == 1, sec
    t = re.sub(r"(?m)^anomalous_D = .*", f"anomalous_D = {D}", t)
    t = re.sub(r"(?m)^anomalous_chi = .*", f"anomalous_chi = {o.chi}", t)
    t = re.sub(r"(?m)^anomalous_nu = .*", f"anomalous_nu = {D if o.nu is None else o.nu}", t)
    if profile:  # The input would override the grid
        t = re.sub(r"(?m)^anomalous_(D|chi|nu) = .*\n", "", t)
    t = re.sub(r"(?m)^target_recycle_multiplier = .*", f"target_recycle_multiplier = {o.recycling}", t)
    if o.carbon > 0:
        t = t.replace("recycling)\nnormalise", "recycling, fixed_fraction_carbon)\nnormalise")
        t += f"\n[fixed_fraction_carbon]\nfraction = {o.carbon}\nno_core_radiation = false\ndiagnose = true\n"
        assert "recycling, fixed_fraction_carbon)" in t
    t = t.replace("sigma_perp = 3e-2", f"sigma_perp = {sigma}")
    if case == "exb":  # The core-facing half is the last closed flux surface
        t = t.replace("sigma_perp = 3e-2", "outer_equipotential = mesh:side\nsigma_perp = 3e-2", 1)
    if closed:
        assert t.count("sheath_boundary_simple,") == 1
        t = t.replace("sheath_boundary_simple,", "target_shadow,")
        t += ("\n[target_shadow]\nrecycle_multiplier = "
              f"{o.recycling if o.shadow_recycling is None else o.shadow_recycling}\ndiagnose = true\n")
        if case == "exb":
            t = re.sub(r"(?m)^([ar]tol) = \S+.*", r"\1 = 1e-5", t)
    if o.neutrals == "leave":
        assert t.count("target_recycle = true\n") == 1
        t = t.replace("target_recycle = true\n", "target_recycle = true\nsol_recycle = true\n"
                      "sol_recycle_multiplier = 1\nneutral_pump = true\n"
                      "pump_recycle_multiplier = 0\n")
    if "lag_limiter_gradient" not in t:
        t = t.replace("type = neutral_mixed", "type = neutral_mixed\nlag_limiter_gradient = true")
    t = re.sub(r"(?m)^nout = .*\ntimestep = .*",
               "nout = 100\ntimestep = " + ("2e5" if case == "recycling" else "2.5e4"), t, count=1)
    open(f"{d}/BOUT.inp", "w").write(t)

a = name
print(f"""
hermes-3 -d {a}-recycling
python3 {os.path.relpath(here)}/add_potential.py {a}-recycling/BOUT.restart.0.nc {a}-exb/grid.nc {a}-exb/BOUT.restart.0.nc {sigma}
hermes-3 -d {a}-exb restart""")
