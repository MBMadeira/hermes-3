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
| `helium-beam/` | Field line tracing (`w7x.py`) to the real targets (`walls.py`), the shadow of the targets in the coordinates of the model (`target_view.py`), what the helium beam sees (`beam_view.py`), its measured profiles with error bars (`measured.py`), fit of the model to them (`fit_profiles.py`), figure (`plot_profiles.py`). The same for the reciprocating probes: `probe_view.py`, `probes.py`, `plot_probes.py`, and for the probes in the targets: `divertor_view.py`, `divertor_probes.py` |
| `field_line_check.py` | Test of the plasma at the targets that `target_shadow` calculates, against solutions along a field line |
| `flux-tube/` | Turbulence: grid (`flux_tube.py`, and `w7x_128x36.nc` made with it), input, perturbation (`seed.py`), job script (`job.sh`), modules and build for Raven (`raven_modules.sh`, `raven_build.sh`), analysis (`fluctuations.py`) |
| `island_metric.py` | Test of metric components averaged along traced field lines, against exact values (not used by the grid) |

## Running

Standard, fitted to the helium beam without drift (see below). Low density:

    python3 make_case.py standard --density low --field reversed --target traced --neutrals leave --two-point --secondary-yield 0.2 --core 0.194 97.6 --D-centre 0.0188 --D 0.77 --chi-centre 0.025 --chi 1.9 --carbon 0.0133 --carbon-centre 0.129 --carbon-ntau 2e15 --gas 0.02
    hermes-3 -d standard-lowdens-recycling

High density, without drift, and then the same plasma parameters with the full drift:

    python3 make_case.py standard --density high --field reversed --target traced --neutrals leave --two-point --secondary-yield 0.2 --core 5.12 26.0 --D-centre 0.049 --D 0.179 --chi-centre 0.053 --chi 1.15 --shadow-recycling 0.046
    hermes-3 -d standard-highdens-recycling
    python3 add_potential.py standard-highdens-recycling/BOUT.restart.0.nc standard-highdens-exb/grid.nc standard-highdens-exb/BOUT.restart.0.nc 1e-5
    hermes-3 -d standard-highdens-exb restart
    hermes-3 -d standard-highdens-exb restart nout=40 timestep=2.5e5

Fitted with the full drift: `--core 2.49 31.0 --D-centre 0.013 --D 0.186 --chi-centre 0.041 --chi 0.030 --shadow-recycling 0.02`. At low density the
full drift does not start from the plasma without drift (the timestep stays short); start from another run with drift, for instance with more transport. `make_case.py` always makes both cases, without
(`-recycling`) and with drift (`-exb`). `--drift f` multiplies the ExB velocity. Only f = 1, the default, is self-consistent; it is not used below.

`make_case.py low|standard|high` without `--density` sets up low iota, standard and high iota at intermediate
density, with a plate as target. With the plate the low density case converges with the drift only at 30% of
its strength (`--drift 0.3`).

Needs PETSc with MUMPS. An optimised BLAS (OpenBLAS) makes the matrix
factorisation about 8 times faster than the reference one. Configure with
`-DHERMES_SLOPE_LIMITER=VanAlbada`: with the default MC limiter Newton stalls at its
kinks, and the timestep stays short. `--field reversed` reverses the ExB drift. The upper divertor is meant, where the helium beam is; the lower one in forward field is
the same as the upper one in reversed field. `--core n T` and `--wall n T` set the plasma outside.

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

`--target traced` (standard) is the shadow of the **real targets**. The horizontal and vertical targets, the baffles and the
vessel are public, as contours at many toroidal angles, in the library of J. D. Lore (ORNL, MIT licence, see `helium-beam/walls.py`). They are not copied here.
`target_view.py` follows field lines from the surfaces of the traced island to them, in 15 planes along one toroidal turn. Lines shorter than 60 m are in the shadow; the others wind around the O-point for
hundreds of m, or never end (inside 35% of the radius). The model uses the average along the island (`helium-beam/shadow_mean.txt`): in each cell the part of the lines that is in the shadow, and their length. The shadow begins at 35-45% of the radius on the wall side, with
lines of 35-38 m; further out, near the symmetry line, all lines are in it, 7 to 24 m long, 12-17 m on average. `shadow_beam.txt` (`--shadow-map`) is the same in the plane of the helium beam only: 17-24 m. **Nothing here is fitted to the plasma.** Checks:

- The target in the plane of the helium beam is within 1.5 mm of the one in Fig. 1 of [1] (read by eye).
- The shadow starts at R = 6.056 and 6.087 m on the lower and upper reciprocating probe; [4] has 6.06 and 6.083 m. The lines behind it are 15-22 m long; [4, 5] have 15-30 m.
- The averaged shadow is symmetric between the upper and lower divertor, as it has to be. This also fixed the zero of the angle around the O-point, which was off by 2.6% of a circuit before.

One correction was needed. With the ideal coils the islands are 7-10 mm further out than in [1] and [4], in two planes far from each other. `beam_view.py` raises iota by about 0.4% to bring them back (real coils move under load). This
matters: with the ideal coils the shadow on the helium beam starts 11 mm from the O-point, with the correction 24 mm, just where the measured profiles end. Fig. 1 of [1] itself has 12 mm. With the ideal coils a trial at low density
with D = 2 m^2/s had only a fifth of the measured density at the end of the beam. The files of the targets are from 2013-2017, before the present water-cooled divertor; the baffles may have changed (not checked).

In the shadow a cell stands for whole field lines between two targets. So no parallel current flows from one such cell to the next (`ending_lines` in `current_balance`): they are different lines. Without this the electrons linked the
long lines to the nearly empty shadow behind them, with e phi = T ln(n ratio), 140 V at low density.

`--D-centre` and `--chi-centre` make D and chi rise with the flux from the
O-point to the separatrix (`--D`, `--chi`), linearly or to the power `--steepness`.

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

## The sheath

With `--target shadow` or `traced` there is no wall cell. `target_shadow` takes plasma out of the shadow at the rate at which it
reaches the targets at the ends of field lines of length L (`--shadow-length`, or traced). Until December 31, 2026 the sheath had the
density and temperature of the cell. With `--two-point` (use it) they are those at the target, from the balance of heat, particles and
pressure along the line, with the cell values as averages over the line; see `include/field_line_targets.hxx`. This adds no free number. It includes

- the drop of Te towards the target: conduction and what the particles carry have to supply the sheath and the ionisation in front of it;
- the potential between the cell and the target: thermal force, the drop in front of the sheath (0.6-0.7 Te), and the resistance for the current;
- twice the pressure at the target gives the flow: colder targets get more particles.

`field_line_check.py` compares it with solutions along a line: Te at the target, flow and potential agree within 14%, mostly within 3%.
The potential in the shadow is then 3.3 Te at low density (2.5 with the old sheath and half the secondary electrons of graphite) and 2.1-2.4 Te at high
density (2.8), where the target is at 0.5-0.6 Te.

Secondary electrons (`--secondary-yield`): a magnetic field at 2-3 degrees to the surface sends most of them back. The formula of Costin (Sci. Rep. 2021,
doi 10.1038/s41598-021-81345-x) for the part that escapes gives 0.1 to 0.35 for 2.5 T, electrons of 3 eV, reflection of half of them and a field in the sheath of about Te per Debye length (estimate). 0.2 is used, and lowers phi by 0.1 Te. The 0.5 used
before was a guess.

## Comparison with the helium beam in standard

Te [eV] and n [1e18 m^-3] along the real beam at r - r_sep = 2, 3, 4, 4.8 cm (core side) | 6.1, 7, 7.65 cm
(wall side); rms of ln(model/measured) in Te and n; number of measured points for which the model is inside the
error bars. Measured: Fig. 3 of [1], read by eye, programs 20230117.51-52 and 20230117.69-70. The error bars do not
include the systematic error of the atomic data, more than 30% [1]. 32 x 64 cells.

These programs had **reversed field**: 20230117.67 is given as such in [4], and 20230117.65 in the paper on the x-ray spectrometer (OSTI 3376658). [1] does not say it. The beam goes along the
symmetry line of the model island, so its profiles are the same for both directions, to 0.3e18 m^-3.

| | Te | n | rms | inside |
|---|---|---|---|---|
| **Low density** (0.7e19 m^-3, 1 MW), measured | 74, 56, 41, 31 \| 29, 44, 52 | 1.7, 1.5, 1.2, 1.1 \| 1.1, 0.9, 0.7 | | |
| No drift | 72, 59, 45, 30 \| 27, 38, 45 | 1.7, 1.5, 1.2, 1.1 \| 1.0, 0.9, 0.6 | 0.10, 0.05 | 7 and 20 of 20 |
| The same with full drift | 83, 78, 75, 73 \| 72, 74, 74 | 1.4, 1.0, 0.7, 0.5 \| 0.5, 0.4, 0.3 | 0.66, 0.66 | 0 and 0 of 20 |
| **High density** (6e19 m^-3, 4 MW), measured | 29, 26, 21, 18 \| 17, 17, 18 | 49, 32, 22, 20 \| 17, 19, 19 | | |
| No drift | 24, 23, 21, 20 \| 17, 16, 14 | 36, 28, 21, 19 \| 19, 19, 14 | 0.12, 0.15 | 18 of 19 and 15 of 20 |
| The same with full drift | 25, 24, 23, 21 \| 19, 18, 15 | 48, 46, 41, 36 \| 30, 22, 12 | 0.12, 0.48 | 17 of 19 and 3 of 20 |
| Full drift, fitted | 27, 25, 22, 19 \| 18, 16, 13 | 24, 23, 21, 20 \| 19, 17, 13 | 0.10, 0.28 | 18 of 19 and 14 of 20 |

| Parameter | Low, no drift | High, no drift | High, full drift |
|---|---|---|---|
| Edge n [m^-3], T [eV] | 1.9e18, 98 | 5.1e19, 26.0 | 2.5e19, 31.0 |
| D, O-point to separatrix [m^2/s] | 0.019 to 0.77 | 0.049 to 0.18 | 0.013 to 0.19 |
| chi, O-point to separatrix [m^2/s] | 0.025 to 1.9 | 0.053 to 1.15 | 0.041 to 0.030 |
| Carbon, O-point and elsewhere; n tau [s/m^3] | 13%, 1.3%; 2e15 | none | none |
| Recycling in the shadow | 0.95 (not fitted) | 0.05 | 0.02 |
| Atoms outside [m^-3] | 2e15 (not fitted) | 0 | 0 |
| To the targets, radiated (five islands) [MW] | 0.13, 0.01 | 0.22, 0 | 0.19, 0 |

All cases without drift, and at high density those with drift, were run from scratch with the commands above. The fits use the beam only. The low density case with drift was started from another run with drift and followed for 42 ms.

**Without drift the model fits both densities**, now without a free number for the geometry. D at high density, 0.05 to 0.18 m^2/s, is of the order of what the reciprocating probe measures from the fluctuations: 0.02-0.1, up to
0.3 at the edge of the shadow, the same at all densities ([5], Fig. 10, forward field). At low density the fit has D = 0.8 at the separatrix.

**With the full drift at low density no steady plasma fits.** With the same parameters the island is half empty and Te is flat at 73 eV. The plasma goes around the O-point in about 0.3 ms and loses a large part of its density each time it crosses the
shadow; the potential then differs by tens of volts along the closed surfaces, and the flow that follows from it mixes the inside. D and chi up to 6 and 5 m^2/s at the separatrix, also steeper (`--steepness 3`), raise the density around the O-point only to 0.4-0.8e18 m^-3 (measured 1.1e18). One run of
these had a dip in Te to 13 eV, but it filled up again within some ms. The fit of December 31 with the full drift (commit fb4da24) had needed field lines of 104 m in the shadow. The traced ones are 12-17 m, so that agreement was not real.

What made the difference, in the order of importance:

1. **The perpendicular conductivity in the potential.** With 0.03 S/m it drove parallel currents at 0.2 of the electron
   thermal speed (the limit in the input), whose Joule heating put several times the power into the O-point region that diffuses in, and it
   tied the potential of the closed surfaces to that of the edge. The flow then crossed the island instead of going
   around it, and Te was flat at 60-90 eV at low density with the full drift. The viscosity of the ions and friction with neutrals
   give 1e-5 S/m or less. With 1e-5 S/m and an ion viscosity in `current_balance` against cell-size structures, the potential follows
   the sheath, E_r is 3-4 kV/m rms, the plasma rotates around the O-point and, with the 100 m long lines in the shadow assumed then, the dip in Te stayed. With the real targets it does not (above).
2. **Heat sinks near the O-point** at low density. Without them Te there stays at 33-35 eV. Carbon that is lost after a few
   milliseconds radiates 10 to 20 times more at 25-75 eV than in ionisation equilibrium (`carbon_rate.py`). A higher
   carbon concentration at the O-point, where the flow stagnates, is an **assumption** here.
3. **Where the shadow begins** and how long the lines in it are (`--target traced` above).

What the comparison does not say:

- The fits have 7 or 8 free numbers. Several combinations are nearly as good: they show what is possible. At high density with drift chi at the separatrix is far below D, and the recycling is at the lower limit of the fit: not credible as physics.
- **The density on the two sides of the O-point.** At high density with drift n falls too little from the edge to the O-point on the core side (from 24 to 20e18 m^-3, measured 49 to 20).
- **The power is far too low**: 0.13-0.28 MW in all islands against 1 and 4 MW of heating. With the measured profiles, more power needs a larger chi and
  a stronger sink. A test at low density with D, chi and the loss in the shadow 4 times larger carries 0.36 MW, but Te at the O-point is then 60 eV. Heat that goes directly along the separatrix to the targets (the outer 3% of the island is not in the grid) could be a part of it.
- The profile between 4.8 and 6.1 cm is interpolated across the hole at the O-point.

## Comparison with the reciprocating probes and gas puff imaging

[4] shows Te and n from two triple probes 10 cm apart in standard with reversed field, at a line integral of 8e19 m^-2. Over 1.33 m this is the 6e19 m^-3 of the high density
programs of the beam, and other figures of [4] are from program 20230117.67. `probe_view.py` follows the flux tubes from the plane of the beam (12 degrees) to that of the probes (272.8 degrees), so both are in the same coordinates
of the island. The traced O-point is there at R = 6.029 m, Z = -0.267 m (6.033 and -0.266 m with the ideal coils), where [4] has it for the gas puff imaging. The closed region and the last closed surface in Fig. 9 of [4] are 9-10 mm further in than
those of the ideal coils. The correction of iota takes up half of that and the probes are moved by the rest, 5 mm.

- **The two diagnostics agree with each other** where they are on the same surfaces, also on the wall side: 17-24e18 m^-3 at 30-45% of the radius on the lower probe, 18-19e18 m^-3 on the beam. Te is 19-24 and 17-18 eV.
- **The model without drift agrees with the upper probe**, which the fit does not use: within 25% of the range of the two measured profiles for 9 (Te) and 14 (n) of 15 points. On the lower probe 7 and 8 of 15; there Te and n are 25% too low. With the full drift (same
  parameters) 12 and 8 of 15 on the upper one, 8 and 2 on the lower one.
- **Probes in the targets** ([5], Fig. 9), at the strike line and at the edge of the shadow. `divertor_view.py` finds these two places on the real target: rho = 0.85 (chosen, see there) and 0.41. Ratio of the density in the upper to that in the lower divertor in
  reversed field, measured from low (2.7e19 m^-2) to high (8e19 m^-2) line-integrated density, by eye:

  | | Edge of the shadow | Strike line |
  |---|---|---|
  | Measured | 2.5 to 1.4 | 0.74 to 1.0 |
  | Model, low density (0.9e19 m^-2), full drift | 0.47 | 0.21 |
  | Model, high density, full drift, same parameters as without | 0.62 | 1.5 |
  | Model, high density, full drift, fitted | 0.68 | 1.7 |

  Without drift it is 1. So the drift moves plasma to the right side only at the strike line at low density, and there three times too much; at the edge of the shadow it is the wrong side. The probes say that the drift matters, and that the model does not have its
  effect right.
- Gas puff imaging in forward field [5] has 1.8 km/s upwards near the last closed surface, 1.2 km/s downwards before the O-point and 1.3 km/s upwards at the O-point, at 8e19 m^-2. The model has 0.9 km/s upwards on the core side and 1.2 km/s upwards on the wall side,
  and no downward flow between. At 3e19 m^-2 the measured flow is 4 km/s near the last closed surface; the model at 0.9e19 m^-2 has 2.7 km/s.

4. Killer et al., Nucl. Fusion 65 (2025) 056026, Figs 9 and 11 (`probes.py`: read from the figure)
5. Killer et al., Nucl. Fusion 66 (2026) 056031, Figs 6 and 8-10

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
- With `--target shadow` or `traced` the flow to the target is a loss in the volume: there is no
  strike point or profile along the target, and no difference between places near and far from one.
- The power is low, see above. The outermost 3% of the island, next to the separatrix, is not in the grid.
- The core side of the outer boundary is an equipotential at a floating value. The radial
  electric field of the confined plasma is not imposed. The wall side has zero gradient.
- The hole at the O-point (12% of the radius) mixes the plasma that crosses it. There is no
  diffusion across it. Profiles shown there are interpolated.
- On the surfaces that no target reaches (inside about 35% of the radius) the radial electric field relaxes
  slowly to zero (no diamagnetic or neoclassical currents). No curvature drift.
- The anomalous viscosity (`Div_a_Grad_perp_upwind_flows`) takes the density from
  one side depending on the sign of the velocity gradient, so it is not mirror
  symmetric where the density changes strongly between two cells.
- The g12 metric term is neglected. An orthogonal angle is not an option: for a
  flat island its lines bunch up near the O-point.
- Do not add `binormal_stpm` or `dneut = 1/Theta^2` from the 1D model: the metric
  already contains the field line pitch.
