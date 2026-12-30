# 2D island SOL (limiter topology around the O-point)

Work in progress. Extends the 1D island models in `examples/stellarator-1D` to
two dimensions: radius from the island O-point (x) and angle around it (y), with
symmetry along the O-point line. The island is treated like a tokamak with a
large limiter: closed surfaces around the O-point, open ones ending on a target.
For the W7-X cases the target is a flat plate across the wall side of the island,
with nothing behind it, so each open surface ends on either side of the O-point.
Plasma enters through the outer boundary, on the core-facing half: either
from a source next to it, or from a density and temperature set outside it.

| File | Purpose |
|---|---|
| `make_case.py` | Sets up the runs for low iota, standard or high iota, with measured density and temperature outside the island. **Start here** |
| `make_grid.py` | Grid, metric and sources for an idealised island: a 5/5 test island, or one like that of low iota, standard or high iota |
| `recycling/` | D+, e, neutrals and recycling (R = 0.95), no drifts |
| `exb/` | The same with the ExB drift of a self-consistent potential |
| `add_potential.py` | Prepares the restart file for `exb`: the potential that balances the currents |
| `refine_restart.py` | Interpolates a restart file to a finer grid |
| `island_metric.py` | Test of metric components averaged along traced field lines, against exact values (not used by the grid) |

## Running

    python3 make_case.py standard --density high     # or low
    hermes-3 -d standard-highdens-recycling
    python3 add_potential.py standard-highdens-recycling/BOUT.restart.0.nc standard-highdens-exb/grid.nc standard-highdens-exb/BOUT.restart.0.nc 0.15
    hermes-3 -d standard-highdens-exb restart

`make_case.py low|standard|high` without `--density` sets up low iota, standard and
high iota at intermediate density. The low density case converges with the drift at
30% of its strength (`--drift 0.3`), not at 60% or 100%.

Needs PETSc with MUMPS. An optimised BLAS (OpenBLAS) makes the matrix
factorisation about 8 times faster than the reference one. `--drift 0.3` sets the
strength of the ExB drift, `--core n T` and `--wall n T` the plasma outside.

The test island with a heating source, without `make_case.py`:

    python3 make_grid.py 32 64 island_32x64.nc
    hermes-3 -d recycling

For 64 x 128, converge 32 x 64 first, make the finer grid, set `mesh:file` in a new
case directory, and run it with `restart` after

    python3 refine_restart.py recycling/BOUT.restart.0.nc fine/BOUT.restart.0.nc 64 128

## Target

Real W7-X targets are ten separate modules. The model spreads them along the O-line:
a surface always ends where it meets the plate. The plate is at 35% of the island half
width outside the O-point (`--limiter`). For standard this gives field lines of 240 to
360 m from target to target, against 350-440 m from field line tracing with target
positions inferred from published connection lengths.
`--target radial` is the earlier geometry, a thin plate from near the O-point outwards
with plasma on both faces. It is far from W7-X.

## Plasma outside the island

The density scan in standard, from the helium beam [1]: line-averaged density 0.7e19
m^-3 at 1 MW and 6e19 m^-3 at 4 MW, D = 0.2 and chi = 1.5 m^2/s as in [1].

| `--density` | Core side | Wall side |
|---|---|---|
| `low` | 2.4e18 m^-3, 110 eV (extrapolated from 1.7e18 m^-3, 74 eV at 2 cm) | zero gradient |
| `high` | 5e19 m^-3, 36 eV (extrapolated in Te from 29 eV at 2 cm) | zero gradient |

At intermediate density:

Density and temperature (Te = Ti) at the outer boundary, read by eye from published
figures at 3-5 MW and line-averaged densities of about 3e19 m^-3. Treat them as good
to a factor of 1.5.

| | Core side | Wall side | Sources |
|---|---|---|---|
| Standard | 1.2e19 m^-3, 50 eV | 4e18 m^-3, 17 eV | helium beam [1], reciprocating probe [2] |
| Low iota | 1.2e19 m^-3, 60 eV | 5e18 m^-3, 18 eV | wall side: reciprocating probe [3]. Core side: **estimate**, no measurement found |
| High iota | 1.5e19 m^-3, 55 eV | 2.5e18 m^-3, 13 eV | probe [2], extrapolated to the last closed surface; wall side: value about 25 mm outside it (at the outer edge of the island it is nearer 1e18 m^-3, 9 eV) |

1. Flom et al., arXiv:2312.01240, Figs 2-3 and Table 1
2. Killer et al., arXiv:2111.13478, Fig. 4
3. Killer et al., PPCF 62 (2020) 085003, Figs 1-2

D = 0.5 and chi = 1.5 m^2/s, as in many EMC3-Eirene runs.

## How the drift is included

- `current_balance`: the potential, from div(j) = 0 with Ohm's law along the field
  and an anomalous perpendicular conductivity. There are no fast electrostatic
  waves. (`relax_potential` needed timesteps far below a microsecond in early tests,
  made before the boundary conditions and the neutral limiter were fixed. It has not
  been tried since.)
- The `evolve_*` components advect with the ExB drift in the interior.
- `binormal_exb_drift` with `vE_mode = potential`: the ExB flow through the targets
  and the radial boundaries.
- `sheath_boundary_simple` and `recycling` with `exb_drift`: Bohm condition on, and
  recycling of, the total flow v_par + w, where w = v_E / pitch.

Checks (32 x 64, 30% drift): the particle balance closes to 3e-4; reversing the
field gives the mirror image to rounding error, without the anomalous viscosity.

## Results in standard, 32 x 64

| | `low`, D = 1, chi = 3 | `high`, D = 0.2, chi = 1.5 |
|---|---|---|
| Drift strength | 30% | 100% |
| Plasma time | 7 ms, steady | 25 ms, steady |
| Target flux without drift, each side [1/s, one island] | 2.9e20 | 8.2e21 |
| Target flux with drift, the two sides | 2.2e20, 4.7e18 | 4.1e21, 3.2e21 |
| Target Te without drift, each side [eV] | 92 | 6 |
| Target Te with drift, the two sides | 83, 46 | 13, 11 |

The low density case is made with `--density low --D 1 --chi 3 --drift 0.3`. With
D = 0.2 its timestep stays at 10-20 microseconds and it was not run to steady state.

`current_balance` before December 30, 2026 let a perpendicular current through the
targets that the sheath did not see. Results with drift from before then are wrong; the
total target current was off by about 10% of the ion current in the cases checked.

## Comparison with the helium beam

Te [eV] and density [1e18 m^-3] on a line through the O-point (at r - r_sep = 5.45 cm),
no drift, steady unless noted. Measured: Fig. 3 of [1], read by eye.

| Low density | Te at 2, 3, 4, 4.8 cm | n at 2, 3, 4, 4.8 cm |
|---|---|---|
| Measured | 74, 56, 41, 31 | 1.7, 1.5, 1.2, 1.1 |
| Default (`--limiter 0.35 --chi 1.5 --recycling 0.95`) | 83, 76, 73, 72 | 2.3, 2.3, 2.3, 2.4 |
| `--limiter 0.2` | 79, 70, 64, 63 | 2.3, 2.3, 2.3, 2.2 |
| `--chi 0.3` | 50, 39, 35, 34 | 2.3, 2.3, 2.3, 2.3 |
| `--recycling 0.4` | 91, 86, 84, 83 | 1.9, 1.8, 1.7, 1.6 |
| `--limiter 0.13 --chi 0.5 --recycling 0.4` | 67, 54, 47, 45 | 1.9, 1.7, 1.6, 1.5 |

| High density | Te at 2, 3, 4, 4.8 cm | n at 2, 3, 4, 4.8 cm | Te, n at 6.1 cm |
|---|---|---|---|
| Measured | 29, 26, 21, 18 | 49, 32, 22, 20 | 17, 17 |
| Default (`--limiter 0.35 --D 0.2 --chi 1.5 --recycling 0.95`) | 35, 34, 34, 32 | 46, 45, 45, 51 | 8, 160 |
| `--limiter 0.2` | 34, 33, 33, 31 | 45, 43, 42, 46 | 9, 106 |
| `--limiter 0.6` | 35, 35, 35, 33 | 48, 47, 47, 54 | 9, 178 |
| `--recycling 0.4` | 35, 35, 34, 33 | 44, 41, 39, 39 | 20, 37 |
| `--limiter 0.2 --D 0.05 --chi 0.3 --recycling 0.4` | 32, 30, 29, 27 | 30, 23, 19, 18 | 13, 13 |
| the same with `--carbon 0.01` | 26, 20, 16, 15 | 31, 25, 22, 21 | 3, 15 |

The changed cases were restarted from the default one; from a cold start they are slower.
On the closed surfaces around the O-point Te is flat without a heat sink there, whatever
the transport or the drift. The measured dip needs a sink inside, or field lines that
reach a target there too.

Without drift each case takes 5-10 minutes on one slow cloud core.

## Turbulence

`current_balance` has no turbulence. With one point along the O-line, `vorticity` can
have it only with `split_n0 = true` (otherwise its Laplacian has no y derivatives), on a
grid that resolves about 0.5 mm in y, and only with fluctuations that do not vary along
the O-line. Such fluctuations cannot follow the field, so filaments are missing.
A 3D electromagnetic model (`vorticity`, `electromagnetic` with flutter, no neutrals, no
curvature) on 64 x 32 x 64 cells needs about 2.7 evaluations of the right-hand side per
1/Omega_ci with 20-30% fluctuations, and 4.4 microseconds per cell each: about 0.8 core
hours per millisecond and thousand cells.

## Known limitations

- Next to the limiter tip and on the target from which the drift points away, w is
  several to tens of sound speeds. The plasma there is emptied, and this is what stops
  the low density case at full drift strength.
- The core side of the island is too hot, and Te is not hollow as measured at low
  density. There are no impurities.
- The power is low: without drift 0.2 MW (low density) and 0.65 MW (high density) enter
  through the core side of the five islands, against 1 and 4 MW of heating. The outermost
  3% of the island, next to the separatrix, is not in the grid.
- The potential has zero gradient at the outer boundary, so the radial electric field of
  the confined plasma does not act on the island.
- On closed surfaces the radial electric field relaxes to zero (no diamagnetic or
  neoclassical currents). No curvature drift.
- The anomalous viscosity (`Div_a_Grad_perp_upwind_flows`) takes the density from
  one side depending on the sign of the velocity gradient, so it is not mirror
  symmetric where the density changes strongly between two cells.
- The g12 metric term is neglected. An orthogonal angle is not an option: for a
  flat island its lines bunch up near the O-point.
- Do not add `binormal_stpm` or `dneut = 1/Theta^2` from the 1D model: the metric
  already contains the field line pitch.
