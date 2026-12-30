# 2D island SOL (limiter topology around the O-point)

Work in progress. Extends the 1D island models in `examples/stellarator-1D` to
two dimensions: radius from the island O-point (x) and angle around it (y), with
symmetry along the O-point line. The island is treated like a tokamak with a
large limiter: closed surfaces around the O-point, open ones ending on a target.
For the W7-X cases the target is either a flat plate across the wall side of the island,
with nothing behind it, or a loss of plasma behind a line (see Target).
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

Standard at low density, one of the cases compared with the helium beam below:

    python3 make_case.py standard --density low --target shadow --limiter 0.35 --tilt -0.5 --chi 0.3 --neutrals leave
    hermes-3 -d standard-lowdens-recycling
    python3 add_potential.py standard-lowdens-recycling/BOUT.restart.0.nc standard-lowdens-exb/grid.nc standard-lowdens-exb/BOUT.restart.0.nc 0.03
    hermes-3 -d standard-lowdens-exb restart

At high density: `--density high --limiter 0.17 --D 0.1`, the rest as above, and 0.15
instead of 0.03. `make_case.py low|standard|high` without `--density` sets up low iota,
standard and high iota at intermediate density, with a plate as target. With the plate
the low density case converges with the drift only at 30% of its strength
(`--drift 0.3`); with `--target shadow` it converges at 100%.

Needs PETSc with MUMPS. An optimised BLAS (OpenBLAS) makes the matrix
factorisation about 8 times faster than the reference one. Configure with
`-DHERMES_SLOPE_LIMITER=VanAlbada`: with the default MC limiter Newton stalls at its
kinks, and the timestep stays short. `--drift 0.3` sets the strength of the ExB drift
and `--drift -1` reverses it: 1 is forward field in an upper divertor, as seen by the
helium beam, and -1 a lower divertor. `--core n T` and `--wall n T` set the plasma outside.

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
With `--tilt` the plate is not parallel to the separatrix.

`--target shadow` has no wall. All surfaces are closed, and behind a tilted line plasma
is lost at the rate of field lines of a given length (`--shadow-length`, component
`target_shadow`). It stands for the region behind the real targets, where field lines
are short but there is plasma. In Fig. 1 of [1] the line is at 0.17 of the half width
with a tilt of -0.5, and the field lines behind it are about 40 m long (read by eye).

`--target traced` (standard) is the shadow with its real shape. The helium beam looks at a
cross section with a target: the gas nozzles are in the target, which is drawn in Fig. 1
of [1]. That plane is at a toroidal angle of 12 degrees (from the O-point position). The
edge of the shadow in the figure was read by eye and put on flux surfaces of the vacuum
field of the standard configuration, traced from the coils. On each surface it starts at
0.62-0.64 of the circuit, counted from the core side, where the field line meets this
target, and ends near 0.36-0.38, the mirror image in the other divertor. The straight line
of `--target shadow` does not have this shape. On the beam through the O-point the shadow
starts at r - r_sep = 6.6 cm, as the confined region of [1] ends there, and the target is
at 8.3 cm. Field lines in the shadow are about 40 m long (`--shadow-length 40`). The half
width (4.0 cm) and the length of the circuits (392 m at the O-point) are also traced.

`--D-centre` and `--chi-centre` make D and chi rise linearly with the flux from the
O-point to the separatrix (`--D`, `--chi`).

`--target radial` is the earlier geometry, a thin plate from near the O-point outwards
with plasma on both faces. It is far from W7-X.

`--neutrals leave`: neutrals that reach the outer boundary are lost. The ionisation
length is about 7 cm at high and 50 cm at low density (estimates), against an island half
width of 5 cm. This replaces a recycling coefficient fitted to the density.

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
In the case with carbon it radiated only on the open surfaces: `fixed_fraction_carbon` is
switched off on closed ones by default. `make_case.py` now sets `no_core_radiation = false`.

With the plate Te stays flat for any position from -40% to 35%: near the O-point the
density at low density is right (`--limiter 0`: 1.7, 1.5, 1.3, 1.2), but Te is 89, 80, 75, 74 eV.

With `--target shadow --tilt -0.5 --neutrals leave`, 32 x 64, at r - r_sep = 2, 3, 4, 4.8 cm
(core side) | 6.1, 7, 7.65 cm (wall side). The position is `--limiter`. All steady except (*).

| Low density, D = 0.2, chi = 0.3 | Te | n |
|---|---|---|
| Measured | 74, 56, 41, 31 \| 29, 44, 52 | 1.7, 1.5, 1.2, 1.1 \| 1.1, 0.9, 0.7 |
| No drift, -0.2 | 53, 39, 29, 25 \| 22, 25, 31 | 1.7, 1.4, 1.2, 1.1 \| 0.3, 0.2, 0.2 |
| No drift, 0 | 57, 43, 35, 33 \| 29, 31, 36 | 1.8, 1.5, 1.4, 1.3 \| 0.4, 0.3, 0.3 |
| No drift, 0.17 | 60, 47, 41, 39 \| 38, 38, 41 | 1.8, 1.6, 1.4, 1.4 \| 0.5, 0.5, 0.4 |
| No drift, 0.35 | 64, 54, 51, 51 \| 51, 51, 51 | 1.8, 1.6, 1.5, 1.4 \| 0.9, 0.8, 0.7 |
| No drift, -0.2, `--shadow-length 150 --chi 0.4` | 67, 54, 45, 42 \| 41, 44, 50 | 1.8, 1.5, 1.3, 1.2 \| 0.7, 0.7, 0.7 |
| Full drift, 0 | 51, 51, 51, 51 \| 45, 44, 44 | 1.8, 1.6, 1.5, 1.4 \| 0.3, 0.2, 0.2 |
| Full drift, 0.35 | 68, 69, 72, 72 \| 66, 65, 63 | 2.1, 1.9, 1.9, 1.8 \| 0.8, 0.7, 0.6 |
| Full drift, 0.35, sigma_perp = 1e-3 (*) | 73, 70, 70, 70 \| 68, 67, 66 | 1.9, 1.8, 1.6, 1.6 \| 0.7, 0.6, 0.6 |

| High density, D = 0.1, chi = 0.3 | Te | n |
|---|---|---|
| Measured | 29, 26, 21, 18 \| 17, 17, 18 | 49, 32, 22, 20 \| 17, 19, 19 |
| No drift, -0.2 | 29, 26, 22, 19 \| 3, 2, 2 | 35, 30, 26, 23 \| 11, 10, 10 |
| No drift, 0.17 | 32, 30, 28, 27 \| 6, 4, 4 | 36, 31, 29, 28 \| 22, 21, 20 |
| No drift, 0.35 | 32, 30, 29, 28 \| 8, 7, 6 | 38, 33, 31, 31 \| 35, 34, 31 |
| Full drift, 0 | 26, 24, 22, 21 \| 7, 6, 6 | 38, 36, 36, 35 \| 8, 7, 7 |
| Full drift, 0.17 | 28, 26, 25, 24 \| 7, 6, 6 | 39, 37, 36, 35 \| 14, 12, 12 |
| Full drift, 0.17, sigma_perp = 5e-3 | 31, 29, 28, 27 \| 10, 8, 8 | 44, 42, 41, 40 \| 11, 9, 8 |

- Low density: Te is hollow as measured, but only without the drift. The full drift
  flattens Te and removes the dip, at any position.
- Low density with the drift and the line at -0.2: the island empties (n = 2e17 m^-3 with
  the 150 m, steady).
- High density: the core side agrees in Te, with and without drift. The wall side stays too
  cold, and with the drift the density is too flat on the core side.
- The electric field depends on sigma_perp. At low density it is 0.3 kV/m (rms) with 3e-2
  S/m and 1.3 kV/m, at most 4 kV/m, with 1e-3; [1] infers 1-6 kV/m from Te.
- D, chi, the position and the length behind the line are chosen to fit.
- The edge density and temperature are set at the separatrix, 2 cm outside the first measured
  point. The model does not have to agree there.

### Real shadow, D(r) fitted

`--target traced --shadow-length 40 --neutrals leave`, model taken along the real beam. Edge
density and temperature, and D at the O-point and at the separatrix, fitted to the helium
beam with chi = 1.5 D, no drift (32 x 64, steady). The edge values had a prior (2.4e18
m^-3, 110 eV and 5.5e19 m^-3, 36 eV, 15-20%) and the density at most 6e19 m^-3. Last column:
rms of ln(model/measured) in Te and n.

| | Edge n, T | D O-point, separatrix | Te at 2, 3, 4, 4.8 \| 6.1, 7, 7.65 cm | n | rms |
|---|---|---|---|---|---|
| Low, measured | | | 74, 56, 41, 31 \| 29, 44, 52 | 1.7, 1.5, 1.2, 1.1 \| 1.1, 0.9, 0.7 | |
| Low, D(r) | 3.2e18, 156 eV | 0.006, 0.26 | 82, 57, 38, 33 \| 32, 33, 45 | 2.3, 1.8, 1.3, 1.1 \| 1.1, 0.6, 0.5 | 0.16, 0.21 |
| Low, D uniform | 4.7e18, 193 eV | 0.076 | 72, 50, 38, 36 \| 34, 32, 38 | 2.4, 1.8, 1.5, 1.4 \| 0.8, 0.6, 0.5 | 0.21, 0.29 |
| Low, full drift, D(r) | 2.4e18, 110 eV | 0.005, 0.27 | 66, 68, 70, 71 \| 60, 59, 58 | 1.9, 1.8, 1.7, 1.7 \| 0.5, 0.4, 0.4 | 0.56, 0.50 |
| High, measured | | | 29, 26, 21, 18 \| 17, 17, 18 | 49, 32, 22, 20 \| 17, 19, 19 | |
| High, D(r) | 6e19, 49 eV | 0.008, 0.12 | 40, 34, 28, 26 \| 11, 8, 8 | 41, 32, 23, 20 \| 20, 13, 11 | 0.47, 0.21 |
| High, full drift, D(r) | 5.5e19, 40 eV | 0.008, 0.12 | 27, 26, 25, 25 \| 11, 9, 9 | 33, 32, 32, 32 \| 8, 7, 6 | 0.38, 0.63 |

- The fit at low density prefers little transport at the O-point. D there is only known to be
  small (below about 0.02 m^2/s).
- At high density the recycling in the shadow was fitted too and went to its limit (30%, against
  95% elsewhere and with the drift): the wall side is too cold without it.
- With the full drift the density and Te are flat in front of the shadow at both densities,
  whatever D is.

Each case takes 3-10 minutes on one slow cloud core, with the drift too (the low density
ones above from a cold start: 3.5 minutes without and 8 with it).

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
  the low density case at full drift strength with the plate.
- With the full drift Te is not hollow as measured at low density.
- With `--target shadow` the flow to the target is a loss in the volume: there is no sheath,
  strike point or target flux profile.
- The power is low: without drift 0.2 MW (low density) and 0.65 MW (high density) enter
  through the core side of the five islands, against 1 and 4 MW of heating. The outermost
  3% of the island, next to the separatrix, is not in the grid.
- The potential has zero gradient at the outer boundary, so the radial electric field of
  the confined plasma does not act on the island. With sigma_perp = 3e-2 S/m a potential set
  there would reach across the whole island (by estimate, 18 cm); 1 cm needs about 1e-4 S/m.
- On closed surfaces the radial electric field relaxes to zero (no diamagnetic or
  neoclassical currents). No curvature drift.
- The anomalous viscosity (`Div_a_Grad_perp_upwind_flows`) takes the density from
  one side depending on the sign of the velocity gradient, so it is not mirror
  symmetric where the density changes strongly between two cells.
- The g12 metric term is neglected. An orthogonal angle is not an option: for a
  flat island its lines bunch up near the O-point.
- Do not add `binormal_stpm` or `dneut = 1/Theta^2` from the 1D model: the metric
  already contains the field line pitch.
