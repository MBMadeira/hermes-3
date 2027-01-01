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

Medium and high density:

    python3 make_case.py standard --density medium --field reversed --target traced --neutrals leave --two-point --secondary-yield 0.2 --core 1.71 81.7 --D-centre 0.0224 --D 0.321 --chi-centre 0.0329 --chi 0.087 --carbon 0.00116 --carbon-centre 0.0023 --carbon-ntau 1.6e16 --shadow-recycling 0.063
    python3 make_case.py standard --density high --field reversed --target traced --neutrals leave --two-point --secondary-yield 0.2 --core 5.12 26.0 --D-centre 0.049 --D 0.179 --chi-centre 0.053 --chi 1.15 --shadow-recycling 0.046

**With the full drift**, give the plasma outside the wall side of the island too (`--wall n T`, see "The wall side" below). Low density: the command above with `--wall 0.05 35`, then

    hermes-3 -d standard-lowdens-recycling
    python3 add_potential.py standard-lowdens-recycling/BOUT.restart.0.nc standard-lowdens-exb/grid.nc standard-lowdens-exb/BOUT.restart.0.nc 1e-5
    hermes-3 -d standard-lowdens-exb restart

and the fitted case from the restart file of this one. Medium density: the same with `--wall 0.4 17`. At high density `--wall 0.35 12` stalls from there: start with zero gradient (no `--wall`) and
go on with `--wall 1.2 18`, `0.7 15` and `0.35 12`, 1-2 minutes each. In general the solver copes with changes of 10-20% and with a wall plasma thinner than the plasma next to it. Fitted:

| | Options (the others as above) |
|---|---|
| Low | `--core 0.195 83.8 --wall 0.05 35 --D-centre 0.055 --D 2.66 --chi-centre 0.0274 --chi 2.98 --steepness 1.77 --carbon-centre 0.115` |
| Medium | `--core 2.78 38.7 --wall 0.4 17 --D-centre 0.057 --D 0.067 --chi-centre 0.0024 --chi 0.024 --steepness 6 --carbon 0.001 --carbon-centre 0.0003 --shadow-recycling 0.023` |
| High | `--core 6.57 23.4 --wall 0.35 12 --D-centre 0.197 --D 0.32 --chi-centre 0.0234 --chi 0.2 --steepness 2.44 --shadow-recycling 0.098` |

`make_case.py` always makes both cases, without (`-recycling`) and with drift (`-exb`). `--drift f` multiplies the ExB velocity. Only f = 1, the default, is self-consistent; it is not used below.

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

One correction was needed. With the ideal coils the islands are 7-10 mm further out than in [1] and [4], in two planes far from each other. `beam_view.py` raises iota by about 0.4% to bring them back. Part of it can be the plasma current: [1] notes (Fig. 2) that at low density the bootstrap current moves the islands; the coils also move under load. The correction is the same for all densities here. This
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
m^-3 at 1 MW, 3e19 m^-3 at 3 MW and 6e19 m^-3 at 4 MW, D = 0.2 and chi = 1.5 m^2/s as in [1].

| `--density` | Core side | Wall side |
|---|---|---|
| `low` | 2.4e18 m^-3, 110 eV (extrapolated from 1.7e18 m^-3, 74 eV at 2 cm) | zero gradient |
| `medium` | 1.3e19 m^-3, 50 eV (extrapolated) | zero gradient |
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
  O-point, and what comes out carries the average of what went in. With `outer_reservoir` the flow that
  enters through the wall-facing half carries only what left through it at about the same potential (used when `--wall` is not given).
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
error bars. Measured: Fig. 3 of [1], read by eye, programs 20230117.51-52, .63-66 and .69-70. The error bars do not
include the systematic error of the atomic data, more than 30% [1]. 32 x 64 cells.

These programs had **reversed field**: 20230117.67 is given as such in [4], and 20230117.65 in the paper on the x-ray spectrometer (OSTI 3376658). [1] does not say it. The beam goes along the
symmetry line of the model island, so its profiles are the same for both directions, to 0.3e18 m^-3.

| | Te | n | rms | inside |
|---|---|---|---|---|
| **Low density** (0.7e19 m^-3, 1 MW), measured | 74, 56, 41, 31 \| 29, 44, 52 | 1.7, 1.5, 1.2, 1.1 \| 1.1, 0.9, 0.7 | | |
| No drift | 72, 59, 45, 30 \| 27, 38, 45 | 1.7, 1.5, 1.2, 1.1 \| 1.0, 0.9, 0.6 | 0.10, 0.05 | 7 and 20 of 20 |
| Full drift, zero gradient on the wall side | 82 to 71, flat | 1.6, 1.3, 0.9, 0.7 \| 0.6, 0.4, 0.3 | | 0 and 3 of 20 |
| Full drift, plasma outside the wall side, fitted | 68, 60, 49, 30 \| 27, 45, 49 | 1.8, 1.5, 1.0, 0.8 \| 0.8, 0.7, 0.5 | 0.09, 0.25 | 10 and 11 of 20 |
| **Medium density** (3e19 m^-3, 3 MW), measured | 36, 29, 23, 20 \| 25, 30, 31 | 10.5, 9.2, 7.4, 6.9 \| 7.5, 7.7, 7.2 | | |
| No drift | 47, 34, 24, 20 \| 24, 26, 22 | 12.5, 9.9, 7.4, 6.5 \| 7.3, 7.2, 5.5 | 0.15, 0.09 | 10 and 15 of 20 |
| Full drift, plasma outside the wall side, fitted | 34, 32, 28, 27 \| 28, 27, 22 | 16, 12, 8.7, 7.6 \| 7.8, 6.9, 5.0 | 0.19, 0.21 | 7 and 7 of 20 |
| **High density** (6e19 m^-3, 4 MW), measured | 29, 26, 21, 18 \| 17, 17, 18 | 49, 32, 22, 20 \| 17, 19, 19 | | |
| No drift | 24, 23, 21, 20 \| 17, 16, 14 | 36, 28, 21, 19 \| 19, 19, 14 | 0.12, 0.15 | 18 of 19 and 15 of 20 |
| Full drift, plasma outside the wall side, fitted | 23, 23, 22, 22 \| 22, 21, 19 | 49, 38, 26, 19 \| 18, 13, 9 | 0.19, 0.26 | 11 of 19 and 12 of 20 |

| Parameter | Low, no drift | Low, drift | Medium, no drift | Medium, drift | High, no drift | High, drift |
|---|---|---|---|---|---|---|
| Edge n [m^-3], T [eV] | 1.9e18, 98 | 2.0e18, 84 | 1.7e19, 82 | 2.8e19, 39 | 5.1e19, 26 | 6.6e19, 23 |
| Outside the wall side | - | 5e17, 35 (assumed) | - | 4e18, 17 (probe) | - | 3.5e18, 12 (probe) |
| D, O-point to separatrix [m^2/s] | 0.019 to 0.77 | 0.055 to 2.7 | 0.022 to 0.32 | 0.057 to 0.067 | 0.049 to 0.18 | 0.20 to 0.32 |
| chi [m^2/s] | 0.025 to 1.9 | 0.027 to 3.0 | 0.033 to 0.087 | 0.002 to 0.024 | 0.053 to 1.15 | 0.023 to 0.20 |
| Steepness | 1 | 1.8 | 1 | 6 (limit) | 1 | 2.4 |
| Carbon, O-point and elsewhere | 13%, 1.3% | 12%, 1.3% | 0.2%, 0.1% | 0.03%, 0.1% | none | none |
| Recycling in the shadow | 0.95 (not fitted) | 0.95 (not fitted) | 0.06 | 0.02 | 0.05 | 0.10 |
| Power in / to the targets, all islands [MW] | 0.18 / 0.13 | 0.14 / 0.12 | 0.46 / 0.27 | 0.16 / 0.14 | 0.39 / 0.22 | 0.18 / 0.14 |

The cases without drift were run from scratch with the commands above. Those with drift are steady (followed for 42 ms, last change below 0.6%) and were started as described there. The fits use the beam only.

**Without drift the model fits all three densities**, without a free number for the geometry, including the hollow Te at low and medium density. D is of the order of what the reciprocating probe measures from the fluctuations: 0.02-0.1 m^2/s, up to
0.3 at the edge of the shadow, the same at all densities ([5], Fig. 10, forward field). Only at low density it is larger at the separatrix (0.8).

**With the full drift the plasma outside the wall side of the island decides.** With zero gradients there Te is flat at low density (70-80 eV), whatever the transport: D from 1.2 to 6.5 m^2/s at the separatrix, chi 2 to 6.
With a thin and colder plasma outside, the dip in Te is there and the fit in Te is as good as without drift. n around the O-point is then 25% too low.

## The wall side

Until January 1, 2027 density and temperature had zero gradient on the wall-facing half of the outer boundary: no plasma was lost across it. In W7-X the field lines behind the island are short and the plasma there is thin. `--wall n T` sets it. At high density the reciprocating
probes [4] have 2.3-5e18 m^-3 and 11-13 eV at 90% of the radius on the wall side; 3.5e18 m^-3 and 12 eV are used. At medium density 4e18 m^-3 and 17 eV are from probe [2]. **At low density there is no measurement**: 5e17 m^-3 and 35 eV are an assumption
(the last point of the beam, at the edge of the shadow, has 7e17 m^-3 and 52 eV). It matters: with 7e17 m^-3 and 50 eV and nothing else changed, Te at the O-point falls from 27 to 15 eV.

**A false source, in all results with drift before that.** The ExB flow through the wall-facing half brought in plasma with the density next to the boundary, as from an endless reservoir. At high density this was half or more of all the power (166 of 194 kW in the case called "fitted"), so those
results, and their ratios at the divertor probes, were not valid. At low density it was small (6 kW). Without `--wall` the flow now brings in only what it carried out (`outer_reservoir`).

What made the difference, in the order of importance:

1. **The perpendicular conductivity in the potential.** With 0.03 S/m it drove parallel currents at 0.2 of the electron
   thermal speed (the limit in the input), whose Joule heating put several times the power into the O-point region that diffuses in, and it
   tied the potential of the closed surfaces to that of the edge. The flow then crossed the island instead of going
   around it, and Te was flat at 60-90 eV at low density with the full drift. The viscosity of the ions and friction with neutrals
   give 1e-5 S/m or less. With 1e-5 S/m and an ion viscosity in `current_balance` against cell-size structures, the potential follows
   the sheath, and E_r is 3-4 kV/m rms.
2. **Heat sinks near the O-point** at low density. Without them Te there stays at 33-35 eV. Carbon that is lost after a few
   milliseconds radiates 10 to 20 times more at 25-75 eV than in ionisation equilibrium (`carbon_rate.py`). A higher
   carbon concentration at the O-point, where the flow stagnates, is an **assumption** here.
3. **The plasma outside the wall side**, with drift (above).
4. **Where the shadow begins** and how long the lines in it are (`--target traced` above).

What the comparison does not say:

- The fits have 7 to 9 free numbers. Several combinations are nearly as good: they show what is possible. At medium density with drift chi is ten times smaller than D or less, and the steepness is at the limit of the fit: not credible as physics. At high density with drift the edge density, 6.6e19 m^-3, is above the line average of the plasma.
- With drift at medium density the dip in Te is almost gone (27 eV at the O-point, measured 20), and the density at 2 cm is 50% too high.
- The profile between 4.8 and 6.1 cm is interpolated across the hole at the O-point.

## Power

The power that enters the islands is the diffusive and conductive flow through the outer boundary plus the net ExB flow (`power()` in `helium-beam/model.py`; the difference to what reaches the targets is ionisation, charge exchange, radiation and the work of the
pressure on the flow). An independent balance over the volume closes within 1%. Earlier versions of this page gave only the power to the targets and compared it with the heating.

Heating was 1, 3 and 4 MW, and less than half of it was radiated [1], so at least 0.5, 1.5 and 2 MW cross the separatrix. **The model has 0.14-0.46 MW.** Two reasons:

- **The sink.** Without drift, plasma leaves the island along field lines with a pitch of 0.0024. At the sound speed they carry 0.2 (low), 0.4 (medium) and 1.4 MW (high density) with the measured profiles, continued to the separatrix. At low density chi
  10 times and D 5 times larger leave the power at 0.2 MW and only make the profiles flat. 10 to 40 times more transport in the shadow changes it from 0.39 to 0.40-0.45 MW (high density).
- **The first 2 cm from the separatrix**, where the beam does not measure. `fit_profiles.py --power P` fits the power too. Without drift it reaches the target only with a steep layer there:

  | Without drift, power fitted | Edge n [m^-3], T [eV] | Te | n | inside | Power in / to the targets [MW] |
  |---|---|---|---|---|---|
  | Low | 2.7e18, 283 | 103, 57, 38, 32 \| 32, 36, 39 | 1.8, 1.4, 1.1, 1.1 \| 0.9, 0.9, 0.7 | 3 and 20 of 20 | 0.74 / 0.55 |
  | Medium | 3.2e19, 198 | 63, 38, 23, 19 \| 25, 29, 24 | 15, 9, 6.5, 6.0 \| 7.4, 7.7, 6.8 | 11 and 15 of 20 | 2.24 / 1.39 |
  | High | 1.8e20, 42 | 41, 41, 39, 36 \| 32, 28, 22 | 48, 27, 17, 15 \| 22, 23, 19 | 0 of 19 and 11 of 20 | 2.53 / 1.48 |

  The edge is then not credible: at medium density its density is above the line average of the whole plasma (3e19 m^-3), at high density three times above it, and 283 eV is 2.5 times what the beam extrapolates to. So the missing power does not go through the part of the island that the beam
  sees. What is left is a thin layer at the separatrix (the outermost 3% of the island is not in the grid) or a way around the islands, neither of which the model has.

With the full drift the ExB flow (1-4 km/s) is faster than the flow along the field lines, so it could carry more. At low density, with zero gradient on the wall side, 3.5 times more D and 2 times more chi raised the power from 0.16 to 0.23 MW, with flat Te.
Raising the edge temperature of the fitted case to 105 or 140 eV stalled the solver: no result with the power fitted and the full drift.

## Comparison with the reciprocating probes and gas puff imaging

[4] shows Te and n from two triple probes 10 cm apart in standard with reversed field, at a line integral of 8e19 m^-2. Over 1.33 m this is the 6e19 m^-3 of the high density
programs of the beam, and other figures of [4] are from program 20230117.67. `probe_view.py` follows the flux tubes from the plane of the beam (12 degrees) to that of the probes (272.8 degrees), so both are in the same coordinates
of the island. The traced O-point is there at R = 6.029 m, Z = -0.267 m (6.033 and -0.266 m with the ideal coils), where [4] has it for the gas puff imaging. The closed region and the last closed surface in Fig. 9 of [4] are 9-10 mm further in than
those of the ideal coils. The correction of iota takes up half of that and the probes are moved by the rest, 5 mm.

- **The two diagnostics agree with each other** where they are on the same surfaces, also on the wall side: 17-24e18 m^-3 at 30-45% of the radius on the lower probe, 18-19e18 m^-3 on the beam. Te is 19-24 and 17-18 eV.
- **The model without drift agrees with the upper probe**, which the fit does not use: within 25% of the range of the two measured profiles for 9 (Te) and 14 (n) of 15 points. On the lower probe 7 and 8 of 15; there Te and n are 25% too low. With the full drift (same
  parameters, zero gradient on the wall side: not valid, see above) 12 and 8 of 15 on the upper one, 8 and 2 on the lower one.
- **Probes in the targets** ([5], Fig. 9), at the strike line and at the edge of the shadow. `divertor_view.py` finds these two places on the real target: rho = 0.85 (chosen, see there) and 0.41. Ratio of the density in the upper to that in the lower divertor in
  reversed field, measured from low (2.7e19 m^-2) to high (8e19 m^-2) line-integrated density, by eye:

  | | Edge of the shadow | Strike line |
  |---|---|---|
  | Measured, 2.7 / 4 / 8e19 m^-2 | 2.5 / 2.0 / 1.4 | 0.74 / 0.8 / 1.0 |
  | Model, low density (0.9e19 m^-2), full drift, fitted | 1.27 | 1.22 |
  | Model, medium density (4e19 m^-2), full drift, fitted | 0.65 | 4.0 |
  | Model, high density (8e19 m^-2), full drift, fitted | 0.60 | 1.0 |

  Without drift it is 1. At the edge of the shadow only the low density case is on the right side, and there half as strong as measured at 2.7e19 m^-2. At the strike line only high density agrees. [5] finds E_r mostly positive, so that in reversed field the plasma flows from
  the upper to the lower side. The model has this near the symmetry line at all densities, and on the whole wall side at low density. At medium and high density it has a hole in phi and n next to the shadow in the upper half, at 35-45% of the radius, and around it
  the plasma flows the other way. The probes are not part of the fits.
- Gas puff imaging in forward field [5] has 1.8 km/s upwards near the last closed surface, 1.2 km/s downwards before the O-point and 1.3 km/s upwards at the O-point, at 8e19 m^-2. The model (runs before January 1, 2027, not repeated) has 0.9 km/s upwards on the core side and 1.2 km/s upwards on the wall side,
  and no downward flow between. At 3e19 m^-2 the measured flow is 4 km/s near the last closed surface; the model at 0.9e19 m^-2 has 2.7 km/s.

4. Killer et al., Nucl. Fusion 65 (2025) 056026, Figs 9 and 11 (`probes.py`: read from the figure)
5. Killer et al., Nucl. Fusion 66 (2026) 056031, Figs 6 and 8-10

`helium-beam/fit_profiles.py` makes the fits, `helium-beam/plot_profiles.py` the figure.

What was wrong before January 1, 2027, in all results with this model:

- The viscosity was 1 m^2/s whatever D was. Near the O-point it held pressure differences of
  a factor 2 and more along the field.
- With the drift, plasma that crossed the small hole at the O-point came out with the density
  of the other side (`inner_axis` in `binormal_exb_drift`): a jump by a factor 3-4 there.
- With the drift, plasma flowed in from behind the island (`outer_reservoir`, see "The wall side").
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
- The power is low, see Power. The outermost 3% of the island, next to the separatrix, is not in the grid.
- The core side of the outer boundary is an equipotential at a floating value. The radial
  electric field of the confined plasma is not imposed. phi has zero gradient on the wall side, also with `--wall`.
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
