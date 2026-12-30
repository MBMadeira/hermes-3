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
| `helium-beam/` | Field line tracing (`w7x.py`), what the helium beam sees (`beam_view.py`), fit of the model to its profiles (`fit_profiles.py`) |
| `flux-tube/` | First turbulence case: grid (`flux_tube.py`), input, perturbation (`seed.py`), analysis (`fluctuations.py`) |
| `island_metric.py` | Test of metric components averaged along traced field lines, against exact values (not used by the grid) |

## Running

Standard at low density, as in the comparison with the helium beam below:

    python3 make_case.py standard --density low --target traced --shadow-length 40 --neutrals leave --D-centre 0.02 --D 0.5 --chi-centre 0.03 --chi 0.75
    hermes-3 -d standard-lowdens-recycling
    python3 add_potential.py standard-lowdens-recycling/BOUT.restart.0.nc standard-lowdens-exb/grid.nc standard-lowdens-exb/BOUT.restart.0.nc 0.03
    hermes-3 -d standard-lowdens-exb restart

At high density: `--density high`, and 0.15 instead of 0.03. `make_case.py low|standard|high` without `--density` sets up low iota,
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
  and the radial boundaries. With `inner_axis = true` the flow crosses the hole at the
  O-point, and what comes out carries the average of what went in.
- `outer_equipotential` in `current_balance`: the core-facing half of the outer boundary is
  an equipotential, as the last closed flux surface, with no net current through it.
- `sheath_boundary_simple` and `recycling` with `exb_drift`: Bohm condition on, and
  recycling of, the total flow v_par + w, where w = v_E / pitch.

Checks (32 x 64, 30% drift): the particle balance closes to 3e-4; reversing the
field gives the mirror image to rounding error, without the anomalous viscosity.

## Comparison with the helium beam in standard

`helium-beam/fit_profiles.py`, on 32 x 64, steady: edge density and temperature, D at the
O-point and at the separatrix (linear in the flux in between), chi = 1.5 D, viscosity = D. At
high density also the recycling R in the shadow, 95% elsewhere. `--target traced
--shadow-length 40 --neutrals leave`. Te [eV] and n [1e18 m^-3] along the real beam at
r - r_sep = 2, 3, 4, 4.8 cm (core side) | 6.1, 7, 7.65 cm (wall side); rms of
ln(model/measured) in Te and n. Measured: Fig. 3 of [1], read by eye.

| Low density | Edge n [m^-3], T [eV] | D [m^2/s] | Te | n | rms |
|---|---|---|---|---|---|
| Measured | | | 74, 56, 41, 31 \| 29, 44, 52 | 1.7, 1.5, 1.2, 1.1 \| 1.1, 0.9, 0.7 | |
| No drift, D(r) | 2.4e18, 112 | 0.02 to 0.52 | 70, 54, 40, 36 \| 35, 35, 43 | 1.8, 1.5, 1.1, 1.0 \| 1.2, 0.9, 0.8 | 0.17, 0.07 |
| No drift, D uniform | 2.9e18, 129 | 0.19 | 63, 48, 40, 38 \| 36, 35, 38 | 1.7, 1.4, 1.2, 1.2 \| 1.0, 0.9, 0.9 | 0.23, 0.08 |
| Full drift, not fitted | 2.7e18, 112 | 0.02 to 0.5 | 76, 82, 94, 88 \| 71, 63, 64 | 2.1, 1.7, 1.3, 1.2 \| 1.2, 1.0, 0.8 | 0.72, 0.13 |

| High density | Edge n, T | D, R | Te | n | rms |
|---|---|---|---|---|---|
| Measured | | | 29, 26, 21, 18 \| 17, 17, 18 | 49, 32, 22, 20 \| 17, 19, 19 | |
| No drift, D(r) | 4.1e19, 32 | 0.02 to 0.44, 30% | 29, 27, 23, 21 \| 10, 8, 7 | 34, 29, 23, 21 \| 30, 26, 22 | 0.43, 0.28 |
| Full drift, D(r) | 4.7e19, 35 | 0.2 to 0.44, 72% | 31, 29, 26, 23 \| 20, 13, 11 | 40, 35, 30, 26 \| 23, 17, 14 | 0.23, 0.25 |

- The parameters of the last row were fitted before the separatrix was made an equipotential.
  Several runs of that fit are equally good, with D at the O-point between 0.02 and 0.2.
- Low density without drift: a D that is lower at the O-point improves Te, but not much. The
  measured minimum of 25 eV is not reached.
- Low density with the full drift: the density agrees, Te is far too high, whatever the edge
  temperature and D are. The ExB flow carries plasma from the separatrix to the O-point.
- High density: the wall side is too cold without the drift; the drift brings it closer.
- R at high density without drift is at the limit set in the fit.
- The measured Te at low density is the same to 3% on both sides of the O-point at the same
  flux surface, out to 40% of the radius.
- `fixed_fraction_carbon` is switched off on closed surfaces by default. `make_case.py` sets
  `no_core_radiation = false`.

What was wrong before December 31, 2026, in all results with this model:

- The viscosity was 1 m^2/s whatever D was. Near the O-point it held pressure differences of
  a factor 2 and more along the field.
- With the drift, plasma that crossed the small hole at the O-point came out with the density
  of the other side (`inner_axis` in `binormal_exb_drift`): a jump by a factor 3-4 there.
- With the drift, phi had zero gradient all along the outer boundary, and the ExB flow through
  the separatrix carried as much heat as diffusion (`outer_equipotential` in `current_balance`).

Other targets, with the old viscosity and without drift: with a plate Te stays flat in the
island at every position from -40% to 35% of the half width. With `--target shadow` it is
hollow, more so the closer the line is to the O-point.

A run takes 1-2 minutes without and 2-8 minutes with drift on one slow cloud core, starting
from a similar case.

## Turbulence

`flux-tube/` is a first case for turbulence with the drift-reduced Braginskii equations
(electromagnetic, with flutter and electron inertia; no neutrals): a flux tube from near the
O-point to the separatrix, on the core side, one toroidal turn long, with the metric, shear
and curvature of traced field lines. **No saturated turbulence yet.**

- The curvature averaged along the field line is a few percent of the local one. A turbulence
  model on the 2D island grid would have almost no curvature drive.
- 48 x 36 x 32 cells (1 mm across the field), gradients of the high density case: nothing
  grows in 11 microseconds with a viscosity of 0.1 m^2/s. 1 mm is about 4 ion sound radii, too
  coarse for drift waves.
- Without viscosity and `damp_core_vorticity`, phi runs away in the cells next to the O-point.
- Growth of very small amplitudes, as at the start of a run for wavenumbers that were not
  seeded, is noise of the solver: with rtol = 1e-2 those modes decay once they are made larger.
- Cost: 1 microsecond per minute on one core with rtol = 1e-2. With 0.25 mm across the field
  that gives about 30 core hours for 0.1 ms if the timestep does not change. It will be
  shorter once there is turbulence: expect 100 or more (estimate).

`current_balance` has no turbulence. On the 2D grid (one point along the O-line) `vorticity`
can have it only with `split_n0 = true` and with fluctuations that do not vary along the O-line.

## Known limitations

- Next to the limiter tip and on the target from which the drift points away, w is
  several to tens of sound speeds. The plasma there is emptied, and this is what stops
  the low density case at full drift strength with the plate.
- With the full drift Te is not hollow as measured at low density, but far too high.
- With `--target shadow` the flow to the target is a loss in the volume: there is no sheath,
  strike point or target flux profile.
- The power is low: without drift 0.2 MW (low density) and 0.65 MW (high density) enter
  through the core side of the five islands, against 1 and 4 MW of heating. The outermost
  3% of the island, next to the separatrix, is not in the grid.
- The core side of the outer boundary is an equipotential at a floating value. The radial
  electric field of the confined plasma is not imposed. The wall side has zero gradient.
- The hole at the O-point (12% of the radius) mixes the plasma that crosses it. There is no
  diffusion across it. Profiles shown there are interpolated.
- On closed surfaces the radial electric field relaxes to zero (no diamagnetic or
  neoclassical currents). No curvature drift.
- The anomalous viscosity (`Div_a_Grad_perp_upwind_flows`) takes the density from
  one side depending on the sign of the velocity gradient, so it is not mirror
  symmetric where the density changes strongly between two cells.
- The g12 metric term is neglected. An orthogonal angle is not an option: for a
  flat island its lines bunch up near the O-point.
- Do not add `binormal_stpm` or `dneut = 1/Theta^2` from the 1D model: the metric
  already contains the field line pitch.
