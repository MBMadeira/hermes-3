"""Set up the runs of one W7-X configuration, with the density and temperature
outside the island taken from measurements instead of a heating source.

    python3 make_case.py low|standard|high [--drift f] [--nx 32] [--ny 64]
                         [--D 0.5] [--core n T] [--wall n T]

Makes the directories <config>-recycling and <config>-exb, each with a grid and
an input file made from recycling/BOUT.inp and exb/BOUT.inp:
  - fixed density and temperature (Te = Ti) at the outer boundary, one pair on the
    core-facing half and one on the wall-facing half [1e19 m^-3, eV]
  - no volume source; D = 0.5 and chi = 1.5 m^2/s
Then prints the commands to run.
"""
import argparse, os, re, subprocess, sys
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

p = argparse.ArgumentParser()
p.add_argument("config", choices=VALUES)
p.add_argument("--drift", type=float, default=1.0)
p.add_argument("--nx", type=int, default=32)
p.add_argument("--ny", type=int, default=64)
p.add_argument("--D", type=float, default=0.5)
p.add_argument("--core", type=float, nargs=2)
p.add_argument("--wall", type=float, nargs=2)
o = p.parse_args()
(nc, Tc), (nw, Tw) = o.core or VALUES[o.config][0], o.wall or VALUES[o.config][1]

# 1 on the core-facing half and 0 on the wall-facing half, in terms of the packed y
SIDE = "0.5 * (1 - tanh(cos(y - 0.75*sin(y)) / 0.2))"


def edge(core, wall):
    return f"dirichlet({wall:.6g} + {core - wall:.6g} * mesh:side)"


for case in ("recycling", "exb"):
    d = f"{o.config}-{case}"
    os.makedirs(d, exist_ok=True)
    subprocess.run([sys.executable, f"{here}/make_grid.py", str(o.nx), str(o.ny), f"{d}/grid.nc",
                    "--config", o.config, "--no-sources",
                    "--drift", str(o.drift if case == "exb" else 1.0)], check=True)
    t = open(f"{here}/{case}/BOUT.inp").read()
    t = "# Made by make_case.py\n" + t[t.index("nout"):]
    t = re.sub(r"(?m)^file = .*", f"file = {d}/grid.nc\nside = {SIDE}   # 1: core side", t)
    pc, pw = nc * Tc / 100, nw * Tw / 100  # Tnorm = 100 eV, Nnorm = 1e19
    for sec, core, wall in (("Nd+", nc, nw), ("Pd+", pc, pw), ("Pe", pc, pw)):
        t, n = re.subn(rf"(?m)^\[{re.escape(sec)}\]\nfunction = .*\nbndry_all = neumann",
                       f"[{sec}]\nfunction = {wall:.6g}\nbndry_all = neumann\n"
                       f"bndry_xout = {edge(core, wall)}", t)
        assert n == 1, sec
    if o.config == "high" and case == "exb":  # Longer steps at the cost of more iterations
        t = t.replace("maxl = 40", "maxl = 100").replace("target_its = 7", "target_its = 20")
    t = re.sub(r"(?m)^anomalous_D = .*", f"anomalous_D = {o.D}", t)
    t = re.sub(r"(?m)^anomalous_chi = .*", f"anomalous_chi = {3 * o.D}", t)
    if "lag_limiter_gradient" not in t:
        t = t.replace("type = neutral_mixed", "type = neutral_mixed\nlag_limiter_gradient = true")
    t = re.sub(r"(?m)^nout = .*\ntimestep = .*",
               "nout = 100\ntimestep = " + ("2e5" if case == "recycling" else "2.5e4"), t, count=1)
    open(f"{d}/BOUT.inp", "w").write(t)

a = o.config
print(f"""
hermes-3 -d {a}-recycling
python3 {os.path.relpath(here)}/add_potential.py {a}-recycling/BOUT.restart.0.nc {a}-exb/grid.nc {a}-exb/BOUT.restart.0.nc
hermes-3 -d {a}-exb restart""")
