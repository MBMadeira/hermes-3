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
| `carbon_rate.py` | Cooling rate of carbon that is lost before it reaches ionisation equilibrium, for `make_case.py --carbon-ntau` |
| `helium-beam/` | Field line tracing (`w7x.py`), what the helium beam sees (`beam_view.py`), its measured profiles with error bars (`measured.py`), fit of the model to them (`fit_profiles.py`), figure (`plot_profiles.py`) |
| `flux-tube/` | Turbulence: grid (`flux_tube.py`, and `w7x_128x36.nc` made with it), input, perturbation (`seed.py`), job script (`job.sh`), modules and build for Raven (`raven_modules.sh`, `raven_build.sh`), analysis (`fluctuations.py`) |
| `island_metric.py` | Test of metric components averaged along traced field lines, against exact values (not used by the grid) |

## Running

Standard with the full drift, fitted to the helium beam (see below). Low density:

    python3 make_case.py standard --density low --target traced --neutrals leave --core 0.31 101 --D-centre 0.03 --D 0.4 --chi-centre 0.025 --chi 0.72 --shadow-length 84 --conduction-limit heat --secondary-yield 0.5 --carbon 0.015 --carbon-centre 0.037 --carbon-ntau 2e15 --gas 0.02
    hermes-3 -d standard-lowdens-recycling
    python3 add_potential.py standard-lowdens-recycling/BOUT.restart.0.nc standard-lowdens-exb/grid.nc standard-lowdens-exb/BOUT.restart.0.nc 1e-5
    hermes-3 -d standard-lowdens-exb restart
    hermes-3 -d standard-lowdens-exb restart nout=40 timestep=2.5e5

The last line adds 40 ms: after 10 ms Te at the O-point is not steady yet. High density:

    python3 make_case.py standard --density high --target traced --neutrals leave --core 4.33 29.65 --D-centre 0.0742 --D 0.2379 --chi-centre 0.0989 --chi 0.461 --shadow-length 202 --conduction-limit heat --shadow-recycling 0.49 --carbon 0.0003 --carbon-centre 0.0075 --carbon-ntau 5e16
    cp helium-beam/standard-highdens.restart.nc standard-highdens-exb/BOUT.restart.0.nc
    hermes-3 -d standard-highdens-exb restart

This case needs that start: it is close to a second solution, cold and dense, with Te of 3-7 eV around the O-point.

`make_case.py` always makes both cases, without (`-recycling`) and with drift (`-exb`), but the parameters that fit without drift
are others: see the table below. `--drift f` multiplies the ExB velocity. Only f = 1, the default, is self-consistent; it is not used below.

`make_case.py low|standard|high` without `--density` sets up low iota, standard and high iota at intermediate
density, with a plate as target. With the plate the low density case converges with the drift only at 30% of
its strength (`--drift 0.3`).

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

Te [eV] and n [1e18 m^-3] along the real beam at r - r_sep = 2, 3, 4, 4.8 cm (core side) | 6.1, 7, 7.65 cm
(wall side); rms of ln(model/measured) in Te and n; number of measured points for which the model is inside the
error bars. Measured: Fig. 3 of [1], read by eye, programs 20230117.51-52 and 20230117.69-70. The error bars do not
include the systematic error of the atomic data, more than 30% [1]. 32 x 64 cells.

| | Te | n | rms | inside |
|---|---|---|---|---|
| **Low density** (0.7e19 m^-3, 1 MW), measured | 74, 56, 41, 31 \| 29, 44, 52 | 1.7, 1.5, 1.2, 1.1 \| 1.1, 0.9, 0.7 | | |
| Full drift | 75, 61, 41, 28 \| 28, 39, 48 | 1.7, 1.2, 1.1, 1.1 \| 1.1, 1.1, 1.1 | 0.09, 0.16 | 6 and 16 of 20 |
| No drift | 73, 58, 40, 28 \| 25, 36, 48 | 1.6, 1.4, 1.2, 1.0 \| 1.1, 0.9, 0.8 | 0.11, 0.05 | 10 and 20 of 20 |
| **High density** (6e19 m^-3, 4 MW), measured | 29, 26, 21, 18 \| 17, 17, 18 | 49, 32, 22, 20 \| 17, 19, 19 | | |
| Full drift | 28, 27, 25, 22 \| 19, 16, 15 | 36, 31, 25, 20 \| 18, 16, 15 | 0.13, 0.13 | 17 of 19 and 15 of 20 |
| No drift | 26, 23, 20, 19 \| 18, 17, 17 | 30, 25, 21, 19 \| 20, 19, 18 | 0.07, 0.19 | 18 of 19 and 15 of 20 |

| Parameter | Low, full drift | Low, no drift | High, full drift | High, no drift |
|---|---|---|---|---|
| Edge n [m^-3], T [eV] | 3.1e18, 101 | 1.9e18, 108 | 4.3e19, 29.7 | 4.2e19, 31.4 |
| D, O-point to separatrix [m^2/s] | 0.03 to 0.40 | 0.018 to 0.75 | 0.074 to 0.24 | 0.054 to 0.21 |
| chi, O-point to separatrix [m^2/s] | 0.025 to 0.72 | 0.040 to 1.1 | 0.099 to 0.46 | 0.058 to 0.32 |
| Length in the shadow [m] | 84 | 58 | 202 | 62 |
| Carbon, O-point and elsewhere; n tau [s/m^3] | 3.7%, 1.5%; 2e15 | 7.5%, 1.7%; 2e15 | 0.75%, 0.03%; 5e16 | none |
| Recycling in the shadow | 0.95 (not fitted) | 0.95 (not fitted) | 0.49 | 0.09 |
| Secondary electron yield | 0.5 of graphite | - | 0 | - |
| Atoms outside [m^-3] | 2e15 (not fitted) | 2e15 (not fitted) | 0 | 0 |
| To the targets, radiated (five islands) [MW] | 0.16, 0.02 | 0.13, 0.01 | 0.07, 0.05 | 0.24, 0 |

All are steady (20-33 ms). The low density case with drift was adjusted by hand, the others are from the fit script.

What made the difference, in the order of importance:

1. **The perpendicular conductivity in the potential.** With 0.03 S/m it drove parallel currents at 0.2 of the electron
   thermal speed (the limit in the input), whose Joule heating put several times the power into the O-point region that diffuses in, and it
   tied the potential of the closed surfaces to that of the edge. The flow then crossed the island instead of going
   around it, and Te was flat at 60-90 eV at low density with the full drift. The viscosity of the ions and friction with neutrals
   give 1e-5 S/m or less. With 1e-5 S/m and an ion viscosity in `current_balance` against cell-size structures, the potential follows
   the sheath, E_r is 4 kV/m rms, the plasma rotates around the O-point and the dip in Te stays. A run that starts from the old flat profile also gets it.
2. **Heat sinks near the O-point.** Without them Te there stays at 33-35 eV. Carbon that is lost after a few
   milliseconds radiates 10 to 20 times more at 25-75 eV than in ionisation equilibrium (`carbon_rate.py`). A higher
   carbon concentration at the O-point, where the flow stagnates, is an **assumption** here.
3. **Less heat loss in the shadow** than for free streaming over 40 m: `--conduction-limit heat`, and a fitted length of 84 and 200 m. At
   high density heat conduction to the target explains most of it.
4. chi is not 1.5 D: 0.8 to 2.2 D at the O-point, 1.5 to 2 D at the separatrix.

What the comparison does not say:

- The fits have 9-11 free numbers for 39 or 40 points, and some were adjusted by hand. Several combinations are nearly as good: they show what is possible.
- **The density on the two sides of the O-point.** Measured at 40% of the island radius, the pressure is 2 times lower on the wall side than on the core side at both
  densities, as for a flow that reaches the sound speed at a target. At low density all of it is in n, because heat conduction along the field
  (0.6 ms) keeps Te equal; at high density conduction takes 70 ms and both n and Te drop. Without drift the model gives this. With the
  full drift at low density the plasma goes around the O-point in 0.3 ms, faster than it is lost in the shadow (0.65 ms), and n is equal on both sides.
  Secondary electrons (`--secondary-yield`) lower the sheath potential where Te is high and help a little. More loss
  (`--exb-fraction`, also rising outwards with `--exb-from`, or a shorter `--shadow-length`), up to with 5 times more transport, does lower n on the wall side in some runs, but then the
  potential becomes lopsided, the flow crosses the O-point and Te is flat at 50-80 eV. No run had both the dip in Te and the difference in n.
- At high density the solution is close to a thermal instability of the carbon radiation. The same input has a cold solution too (see
  Running), and 0.86% instead of 0.75% of carbon at the O-point leads there. So this case is fragile. The one without drift has no carbon and is not.
- **The power is far too low**: 0.12-0.24 MW in all islands against 1 and 4 MW of heating. With the measured profiles, more power needs a larger chi and
  a stronger sink. A test at low density with D, chi and the loss in the shadow 4 times larger carries 0.36 MW, but Te at the O-point is then 60 eV. Heat that goes directly along the separatrix to the targets (the outer 3% of the island is not in the grid) could be a part of it.
- The profile between 4.8 and 6.1 cm is interpolated across the hole at the O-point.

`helium-beam/fit_profiles.py` makes the fits, `helium-beam/plot_profiles.py` the figure.

What was wrong before December 31, 2026, in all results with this model:

- The viscosity was 1 m^2/s whatever D was. Near the O-point it held pressure differences of
  a factor 2 and more along the field.
- With the drift, plasma that crossed the small hole at the O-point came out with the density
  of the other side (`inner_axis` in `binormal_exb_drift`): a jump by a factor 3-4 there.
- With the drift, phi had zero gradient all along the outer boundary (`outer_equipotential` in
  `current_balance`). `make_case.py` of commit 786c7f1 still did not set this option.
- With the drift, the perpendicular conductivity was far too large (above).

Other targets, with the old viscosity and without drift: with a plate Te stays flat in the
island at every position from -40% to 35% of the half width. With `--target shadow` it is
hollow, more so the closer the line is to the O-point.

A run takes about a minute without and 1-7 minutes with drift on one cloud core, starting from a similar case.

## Turbulence

`flux-tube/`: drift-reduced Braginskii equations, electromagnetic with flutter and electron
inertia, no neutrals, in a flux tube from near the O-point to the separatrix, on the core side, one
toroidal turn long, with the metric, shear and curvature of traced field lines.

**Test with a small island** (`flux_tube.py 48 36 small.nc --scale 0.2`: 1 cm instead of
5 cm from the O-point to the separatrix, cells of 0.2-0.3 mm; 5-15 eV, viscosity 0.01 m^2/s, 3% perturbation; 55 000
cells). The model does not break:

- Growth at 2e5 1/s, then saturation after about 20 microseconds with density fluctuations of 7-9% rms (25% locally). The
  ExB transport corresponds to 0.2-0.4 m^2/s. After 35 microseconds it flattens the profile and the fluctuations decay, to 3% at
  63 microseconds: a first burst, not steady turbulence.
- 1 and 2 processes give the same result to 1e-14; rtol 1e-3 instead of 1e-2 changes the density by
  0.3% of the fluctuations in 1.5 microseconds and is not slower.
- The radial (geodesic) curvature has to average to zero along the tube, weighted with J / B. Otherwise it drives a net
  current, and the average potential rises without limit. `flux_tube.py` removes the average; the average
  potential then stays below 3 V.
- Without viscosity and `damp_core_vorticity`, phi runs away in the cells next to the O-point.

**W7-X size, for a cluster**: `w7x_128x36.nc`, 128 x 36 x 96 cells of 0.3-0.4 mm (a bit more than the ion sound
gyroradius at 25 eV), gradients of the high density case. On Raven (MPCDF), in `flux-tube/` on raven03i or raven04i:

    ./raven_build.sh
    sbatch job.sh

The run goes to `/ptmp/$USER/island-tube/w7x`; submit again to continue it. Neither script has been run on Raven itself: the build
without PETSc and `job.sh` were tested elsewhere (2 processes), the module versions in `raven_modules.sh` come from the BOUT++ manual. Expect about 100 MB
of output per microsecond. For another cluster see the top of `job.sh`.

The first 11 microseconds, on one core here: seeded modes with wavelengths of 2 to 5 mm grow at about 1e5 1/s, longer ones more slowly, and
the average phi stays below 2 V. Saturation needs 0.1 ms or more. 1 microsecond takes 3-4 minutes on one slow core. 0.3 ms are
then 20 core hours at this timestep and perhaps 100 once there is turbulence (estimate): a few hours on one node.

Turbulence runs made before December 31, 2026 are wrong: the currents in the coil file are relative, and the field in the grid was 15-20 T
instead of 2.5 T (`w7x.py` now scales it). This does not affect traced field lines or the 2D model.
A turbulence model on the 2D island grid would have almost no drive: the curvature averaged along the
field line is a few percent of the local one. `current_balance` has no turbulence. `vorticity` can have
it on the 2D grid only with `split_n0 = true` and with fluctuations that do not vary along the O-line.

## Known limitations

- Next to the limiter tip and on the target from which the drift points away, w is
  several to tens of sound speeds. The plasma there is emptied, and this is what stops
  the low density case at full drift strength with the plate.
- With `--target shadow` the flow to the target is a loss in the volume: there is no sheath,
  strike point or target flux profile.
- The power is low, see above. The outermost 3% of the island, next to the separatrix, is not in the grid.
- The core side of the outer boundary is an equipotential at a floating value. The radial
  electric field of the confined plasma is not imposed. The wall side has zero gradient.
- The hole at the O-point (12% of the radius) mixes the plasma that crosses it. There is no
  diffusion across it. Profiles shown there are interpolated.
- On the surfaces that no target reaches (inside 28% of the radius) the radial electric field relaxes
  slowly to zero (no diamagnetic or neoclassical currents). No curvature drift.
- The anomalous viscosity (`Div_a_Grad_perp_upwind_flows`) takes the density from
  one side depending on the sign of the velocity gradient, so it is not mirror
  symmetric where the density changes strongly between two cells.
- The g12 metric term is neglected. An orthogonal angle is not an option: for a
  flat island its lines bunch up near the O-point.
- Do not add `binormal_stpm` or `dneut = 1/Theta^2` from the 1D model: the metric
  already contains the field line pitch.
