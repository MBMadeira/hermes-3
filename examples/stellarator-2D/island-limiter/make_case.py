"""Set up the runs of one W7-X configuration, with the density and temperature
outside the island taken from measurements instead of a heating source.

    python3 make_case.py low|standard|high [--density low|medium|high] [--drift f] [--field forward|reversed]
                         [--nx 32] [--ny 64] [--D 0.5] [--chi 1.5]
                         [--core n T] [--wall n T] [--target plate|radial|shadow|traced]
                         [--limiter 0.35] [--tilt 0] [--shadow-length 60] [--shadow-map table.txt] [--hole 0.12]
                         [--neutrals keep|leave] [--recycling 0.95] [--carbon 0]
                         [--sigma-perp s] [--phi-viscosity nu] [--D-centre D0] [--chi-centre chi0] [--steepness 1]
                         [--nu nu] [--shadow-recycling R] [--gas n] [--carbon-centre f0] [--carbon-ntau n_e_tau]
                         [--conduction-limit heat|all] [--two-point] [--exb-fraction f] [--exb-from rho]
                         [--secondary-yield y] [--name directory-prefix]

Makes the directories <config>-recycling and <config>-exb, each with a grid and
an input file made from recycling/BOUT.inp and exb/BOUT.inp:
  - fixed density and temperature (Te = Ti) at the outer boundary, one pair on the
    core-facing half and one on the wall-facing half [1e19 m^-3, eV]
  - no volume source; D = 0.5 and chi = 1.5 m^2/s
--density (standard only): the ends and the middle of the density scan of Flom et al.,
arXiv:2312.01240, line-averaged 0.7e19 m^-3 at 1 MW, 3e19 m^-3 at 3 MW and 6e19 m^-3 at 4 MW, with
their D = 0.2 and chi = 1.5 m^2/s. The directories are then called
standard-lowdens-*, standard-mediumdens-* and standard-highdens-*.
Then prints the commands to run.
--xpoint R: the grid goes through the separatrix to R times the radius of the island (1.3, with --finest 0.015 --nx 38), with the
confined plasma on one side and the region between the islands and the targets on the other. --core is then the plasma at the outer boundary on the core
side, 1 cm inside the last closed surface, not at the separatrix. Needs two processors and mesh:type = island.
--wall n T: density and temperature outside the wall-facing half. Use it with the drift. The default
with --density is zero gradient: then no plasma is lost there, and the ExB flow brings back only what it carries out
elsewhere (outer_reservoir in binormal_exb_drift.hxx).
--field: direction of the magnetic field, for the upper divertor. forward: counter-clockwise from above. The programs of Flom et al. had
reversed field (Killer et al., Nucl. Fusion 65 (2025) 056026). The other field gives the mirror image.
--target: plate and radial are walls, shadow is a loss behind a line (see
make_grid.py). --limiter: distance of the target or of that line from the O-point,
over the island half width. traced (standard only): the shadow of the real targets, with the
length of the field lines in it, from the table --shadow-map (see make_grid.py). --tilt: tilt of the plate or line. --shadow-length: for
shadow, length of the field lines behind the line [m]. --conduction-limit heat: the heat that goes to the targets in the shadow beyond
the enthalpy of the particles is limited by conduction along the field; all: the particles too.
--two-point: calculate the plasma at the targets from the balances along the field line, instead of using that of
the cell for the sheath; replaces --conduction-limit. --exb-fraction: part of the ExB flow through the shadow that is stopped by targets; with --exb-from rho it
rises from 0 there to this value at the separatrix. --secondary-yield: secondary electrons from the targets,
relative to graphite. See target_shadow.hxx.
--sigma-perp [S/m], --phi-viscosity [m^2/s]: perpendicular current in the potential, see current_balance.hxx.
Default with shadow and traced: 1e-5 and 0.3. A sigma of 0.03, the default for the plates, holds the
radial electric field near the O-point at zero and heats it with the current that it drives.
--neutrals leave: neutrals that reach the outer boundary leave the island. keep: they
are reflected there. return: they leave into the confined plasma, and come back from the wall side, where the divertor is.
--wall-D, --wall-chi, --steepness-chi: see make_grid.py.
--nu: anomalous viscosity. Default: the same as D, also its profile. A viscosity much
larger than D holds pressure differences along the field line near the O-point.
--D-centre, --chi-centre: values at the O-point. D and chi then rise with the
flux, to the power --steepness, to --D and --chi at the separatrix. --hole: radius left out at the O-point, over that of the island.
--gas: density [1e17 m^-3] of the 3 eV atoms outside the wall-facing half, which stream in. The
recycled atoms leave the island after a few microseconds; this is the gas they build up in the
vessel. Use it with --neutrals leave.
--recycling: fraction of the target flux that comes back as neutrals ionised inside
the island. --carbon: fixed carbon fraction for radiation, on all surfaces. The cooling rate is close
to the one in ionisation equilibrium, or with --carbon-ntau n_e tau [s/m^3] that of carbon which
stays for a time tau only (carbon_rate.py): 10 times more at low density. --carbon-centre: fraction at the
O-point, where impurities collect because the flow stagnates there. It falls to the value of --carbon as
exp(-(rho / 0.35)^2).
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
SCAN = {"low": ((0.24, 110), None), "medium": ((1.3, 50), None), "high": ((5.0, 36), None)}

CARBON_WIDTH = 0.35  # Of the peak of the carbon at the O-point, over the island radius
GAS_ENERGY = 3.0  # [eV]: atoms from the dissociation of molecules

p = argparse.ArgumentParser()
p.add_argument("config", choices=VALUES)
p.add_argument("--drift", type=float, default=1.0)
p.add_argument("--field", choices=("forward", "reversed"), default="forward")
p.add_argument("--nx", type=int, default=32)
p.add_argument("--ny", type=int, default=64)
p.add_argument("--density", choices=SCAN)
p.add_argument("--target", choices=("plate", "radial", "shadow", "traced"), default="plate")
p.add_argument("--tilt", type=float, default=0.0)
p.add_argument("--shadow-length", type=float, default=60.0)
p.add_argument("--shadow-map")
p.add_argument("--neutrals", choices=("keep", "leave", "return"), default="keep")
p.add_argument("--sigma-perp", type=float)
p.add_argument("--phi-viscosity", type=float)
p.add_argument("--exb-fraction", type=float, default=0.0)
p.add_argument("--exb-from", type=float)
p.add_argument("--secondary-yield", type=float, default=0.0)
p.add_argument("--conduction-limit", choices=("heat", "all"))
p.add_argument("--two-point", action="store_true")
p.add_argument("--limiter", type=float)
p.add_argument("--hole", type=float, default=0.12)
p.add_argument("--recycling", type=float, default=0.95)
p.add_argument("--carbon", type=float, default=0.0)
p.add_argument("--carbon-centre", type=float)
p.add_argument("--carbon-ntau", type=float)
p.add_argument("--D", type=float)
p.add_argument("--chi", type=float, default=1.5)
p.add_argument("--nu", type=float)
p.add_argument("--shadow-recycling", type=float)
p.add_argument("--name")
p.add_argument("--D-centre", type=float)
p.add_argument("--chi-centre", type=float)
p.add_argument("--steepness", type=float, default=1.0)
p.add_argument("--steepness-chi", type=float)
p.add_argument("--wall-D", type=float)
p.add_argument("--wall-chi", type=float)
p.add_argument("--core", type=float, nargs=2)
p.add_argument("--wall", type=float, nargs=2)
p.add_argument("--gas", type=float, default=0.0)
p.add_argument("--edge", type=float, default=0.97)
p.add_argument("--xpoint", type=float)
p.add_argument("--finest", type=float, default=0.004)
o = p.parse_args()
if o.density and o.config != "standard":
    p.error("--density is for standard")
if o.carbon_centre is not None and not o.carbon:
    p.error("--carbon-centre needs --carbon")
closed = o.target in ("shadow", "traced")  # No wall
if o.target == "traced" and o.config != "standard":
    p.error("--target traced is for standard")
profile = any(q is not None for q in (o.D_centre, o.chi_centre, o.wall_D, o.wall_chi))
values = SCAN[o.density] if o.density else VALUES[o.config]
D = o.D or (0.2 if o.density else 0.5)
(nc, Tc), wall = o.core or values[0], o.wall or values[1]  # wall None: zero gradient
if o.xpoint:
    if o.target != "traced":
        p.error("--xpoint needs --target traced")
    wall = wall or (0.03 * nc, 0.2 * Tc)  # The targets have taken nearly all before
# Anomalous perpendicular conductivity [S/m]. With a plate it has to be large, and larger at high
# density: with 3e-2 that case does not converge at the target. In the shadow geometry the ion viscosity damps the cell-size structures, and sigma can
# be of the order of what ion-neutral friction and viscosity give. With 0.03 S/m its current heats the
# O-point region with several times the power that diffuses in, and holds E_r at zero on closed surfaces.
sigma = o.sigma_perp or (1e-5 if closed else 0.15 if o.density == "high" else 0.03)
phi_viscosity = o.phi_viscosity if o.phi_viscosity is not None else 0.3 if closed else 0.0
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
                    *(["--limiter", str(o.limiter)] if o.limiter is not None else []), "--hole", str(o.hole),
                    *(["--D", str(D if o.D_centre is None else o.D_centre), str(D), "--chi",
                       str(o.chi if o.chi_centre is None else o.chi_centre), str(o.chi)] if profile else []),
                    *(["--shadow-map", o.shadow_map] if o.shadow_map else []), "--tilt", str(o.tilt), "--shadow-length", str(o.shadow_length),
                    "--edge", str(o.edge), "--finest", str(o.finest), *(["--xpoint", str(o.xpoint)] if o.xpoint else []),
                    *[q for k in ("steepness-chi", "wall-D", "wall-chi") if (v := vars(o)[k.replace("-", "_")]) is not None for q in (f"--{k}", str(v))],
                    "--steepness", str(o.steepness), "--drift", str(o.drift * (-1 if o.field == "reversed" else 1) if case == "exb" else 1.0)], check=True)
    # 1 on the core-facing half and 0 on the wall-facing half. The angle around the
    # O-point goes from one end of the target to the other and is packed towards it,
    # except with the shadow, where it is uniform.
    with Dataset(f"{d}/grid.nc") as g:
        a, b = float(g["theta_target"][-1]), float(g["theta_end"][-1])
    yy = "y" if closed else "(y - 0.75*sin(y))"
    side = f"0.5 * (1 - tanh(cos({a:.4f} + {(b - a) / 2 / np.pi:.4f}*{yy}) / {0.02 if o.xpoint else 0.2}))"
    if o.gas:  # Atoms that enter through the wall-facing half: 1/4 n v per area, in the outermost cells
        with Dataset(f"{d}/grid.nc", "r+") as g:
            G = {k: np.array(g[k][:]) for k in ("g11", "dx", "J")}
            ny, x = G["J"].shape[1], G["J"].shape[0] - 3
            yy_, energy = (np.arange(ny) + 0.5) * 2 * np.pi / ny, GAS_ENERGY * 1.602e-19
            assert closed, "--gas needs --target shadow or traced"
            facing = 0.5 * (1 + np.tanh(np.cos(a + (b - a) / 2 / np.pi * yy_) / 0.2))
            v = np.sqrt(8 * energy / (np.pi * 2 * 1.6726e-27))
            flux = np.zeros_like(G["J"])
            flux[x] = 0.25 * o.gas * 1e17 * v * facing * np.sqrt(G["g11"][x]) / G["dx"][x]
            for name_, value in (("Nd_src", flux), ("Pd_src", flux * 4 / 3 * energy)):
                g.createVariable(name_, "f8", g["J"].dimensions)[:] = value
    if o.exb_from is not None:  # The part of the drift that is stopped rises from 0 there to its value at the separatrix
        with Dataset(f"{d}/grid.nc", "r+") as g:
            weight = np.clip((np.array(g["rho"][:]) - o.exb_from) / (1 - o.exb_from), 0, None)
            g.createVariable("shadow_exb_weight", "f8", g["J"].dimensions)[:] = np.repeat(weight[:, None], g["J"].shape[1], 1)
    if o.carbon_centre is not None:
        with Dataset(f"{d}/grid.nc", "r+") as g:
            peak = np.exp(-((np.array(g["rho"][:]) / CARBON_WIDTH) ** 2))
            relative = 1 + (o.carbon_centre / o.carbon - 1) * peak
            g.createVariable("carbon_profile", "f8", g["J"].dimensions)[:] = np.repeat(relative[:, None], g["J"].shape[1], 1)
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
        if o.carbon_centre is not None:
            t += "profile = carbon_profile\n"
        if o.carbon_ntau:
            from carbon_rate import RANGE, cooling
            t = t.replace("fixed_fraction_carbon", "fixed_fraction_table")
            t += (f"temperature_range = {RANGE[0]:g}, {RANGE[1]:g}   # [eV]\n# Carbon with n tau = {o.carbon_ntau:g} s/m^3\n"
                  "log10_rate = " + ", ".join("%.3f" % v for v in np.log10(cooling(o.carbon_ntau, nc * 1e19 / 2))) + "\n")
    if case == "exb" and phi_viscosity:
        t = t.replace("[current_balance] ", f"[current_balance]\nviscosity = {phi_viscosity}   # [m^2/s]\n# ", 1)
        assert "\nviscosity = " in t
    if case == "exb":  # The core-facing half is the last closed flux surface
        assert "sigma_perp = 3e-2 " in t
        t = t.replace("sigma_perp = 3e-2 ", f"outer_equipotential = mesh:side\nsigma_perp = {sigma} ", 1)
    if case == "exb" and o.target == "traced":
        t = t.replace("[current_balance]", "[current_balance]\nending_lines = shadow_part", 1)
    if o.target == "traced":  # Lines that end in the shadow carry nothing to the next cell. Last component
        t, n = re.subn(r"(?ms)^(components = \([^)]*)\)", r"\1, ending_lines)", t)
        assert n == 1
    if case == "exb" and closed and not wall:  # No plasma flows in from behind the island, except what flowed out
        assert t.count("inner_axis = true") == 1
        t = t.replace("inner_axis = true", "outer_reservoir = mesh:side\ninner_axis = true", 1)
    if closed:
        assert t.count("sheath_boundary_simple,") == 1
        t = t.replace("sheath_boundary_simple,", "target_shadow,")
        t, n = re.subn(r"(?m)^\[sheath_boundary_simple\]\n(?:(?!\[).*\n)*", "", t)  # Unused options are an error
        assert n == 1
        t += ("\n[target_shadow]\nrecycle_multiplier = "
              f"{o.recycling if o.shadow_recycling is None else o.shadow_recycling}\ndiagnose = true\n")
        if o.target == "traced":
            t = t.replace("[target_shadow]\n", "[target_shadow]\nending_lines = shadow_part\n")
        if o.secondary_yield:
            t = t.replace("[target_shadow]\n", f"[target_shadow]\nsecondary_yield = {o.secondary_yield}\n")
        if o.conduction_limit:
            t = t.replace("[target_shadow]\n", "[target_shadow]\nconduction_limit = true\n"
                          f"limit_particles = {str(o.conduction_limit == 'all').lower()}\n")
        if o.two_point:
            t = t.replace("[target_shadow]\n", "[target_shadow]\ntwo_point = true\n")
        if case == "exb" and o.exb_fraction:
            t = t.replace("[target_shadow]\n", f"[target_shadow]\nexb_drift = binormal_exb_drift\nexb_fraction = {o.exb_fraction}\n")
        if case == "exb":
            t = re.sub(r"(?m)^([ar]tol) = \S+.*", r"\1 = 1e-5", t)
    if o.xpoint:
        assert t.count("\n[mesh]\n") == 1
        t = t.replace("\n[mesh]\n", "\nNXPE = 1\n\n[mesh]\ntype = island   # See include/island_mesh.hxx\n", 1)
    if o.neutrals in ("leave", "return"):
        assert t.count("target_recycle = true\n") == 1
        t = t.replace("target_recycle = true\n", "target_recycle = true\nsol_recycle = true\n"
                      "sol_recycle_multiplier = 1\nneutral_pump = true\n"
                      "pump_recycle_multiplier = 0\n")
    if o.neutrals == "return":  # Only the side of the confined plasma takes them
        with Dataset(f"{d}/grid.nc", "r+") as g:
            ny = g["J"].shape[1]
            core = np.cos(a + (b - a) / 2 / np.pi * (np.arange(ny) + 0.5) * 2 * np.pi / ny) < 0
            g["is_pump"][:] = np.array(g["is_pump"][:]) * core
    if "lag_limiter_gradient" not in t:
        t = t.replace("type = neutral_mixed", "type = neutral_mixed\nlag_limiter_gradient = true")
    t = re.sub(r"(?m)^nout = .*\ntimestep = .*",
               "nout = 100\ntimestep = " + ("2e5" if case == "recycling" else "2.5e4"), t, count=1)
    open(f"{d}/BOUT.inp", "w").write(t)

a = name
if o.xpoint:
    print(f"""
On two processors, one for each half of the island:

mpirun -np 2 hermes-3 -d {a}-recycling
python3 {os.path.relpath(here)}/xpoint_restart.py {a}-recycling {a}-exb {sigma}
mpirun -np 2 hermes-3 -d {a}-exb restart
python3 {os.path.relpath(here)}/join_halves.py {a}-exb   # For the scripts in helium-beam/""")
    sys.exit()
print(f"""
hermes-3 -d {a}-recycling
python3 {os.path.relpath(here)}/add_potential.py {a}-recycling/BOUT.restart.0.nc {a}-exb/grid.nc {a}-exb/BOUT.restart.0.nc {sigma}
hermes-3 -d {a}-exb restart""")
