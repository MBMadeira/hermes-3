# 2D island SOL (limiter topology around the O-point)

Work in progress. Extends the 1D island models in `examples/stellarator-1D` to
two dimensions: radius from the island O-point (x) and angle around it (y), with
symmetry along the O-point line. The island is treated like a tokamak with a
large limiter: closed surfaces around the O-point, open ones ending on a target.
For the W7-X cases the target is either a flat plate across the wall side of the island,
with nothing behind it, or a loss of plasma behind a line (see Target). With `--xpoint` the grid also has the plasma on both sides of the separatrix.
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
| `xpoint_restart.py`, `join_halves.py` | For runs that go through the separatrix (`--xpoint`): start from another run; output as if from one processor, for the scripts in `helium-beam/` |
| `carbon_rate.py` | Cooling rate of carbon that is lost before it reaches ionisation equilibrium, for `make_case.py --carbon-ntau` |
| `helium-beam/` | Field line tracing (`w7x.py`) to the real targets (`walls.py`), the shadow of the targets in the coordinates of the model (`target_view.py`, and `outside_view.py` outside of the separatrix), what the helium beam sees (`beam_view.py`), its measured profiles with error bars (`measured.py`), fit of the model to them (`fit_profiles.py`), figure (`plot_profiles.py`). The same for the reciprocating probes: `probe_view.py`, `probes.py`, `plot_probes.py`, and for the probes in the targets: `divertor_view.py`, `divertor_probes.py` |
| `field_line_check.py` | Test of the plasma at the targets that `target_shadow` calculates, against solutions along a field line |
| `flux-tube/` | Turbulence: grid (`flux_tube.py`, and `w7x_128x36.nc` made with it), input, perturbation (`seed.py`), job script (`job.sh`), modules and build for Raven (`raven_modules.sh`, `raven_build.sh`), analysis (`fluctuations.py`) |
| `island_metric.py` | Test of metric components averaged along traced field lines, against exact values (not used by the grid) |

## Running

Standard, through the separatrix and with the real targets, fitted to the helium beam without drift (see below). On two processors, one for each half of the island:

    python3 make_case.py standard --density low --field reversed --target traced --neutrals leave --two-point --secondary-yield 0.2 --xpoint 1.3 --finest 0.015 --nx 38 --core 0.223 111 --D-centre 0.0566 --D 1.03 --chi-centre 0.02 --chi 2.29 --steepness 1.38 --carbon 0.0133 --carbon-centre 0.0625 --carbon-ntau 2e15 --gas 0.02
    mpirun -np 2 hermes-3 -d standard-lowdens-recycling
    python3 join_halves.py standard-lowdens-recycling

The options from `--core` on for the other cases (`--carbon-ntau 1.6e16` at medium density, no carbon and no `--gas` at high):

| | Options |
|---|---|
| Medium | `--core 2.15 64.6 --D-centre 0.0123 --D 0.341 --chi-centre 0.0111 --chi 0.245 --steepness 0.89 --carbon 0.00116 --carbon-centre 0.00108 --shadow-recycling 0.0335` |
| High | `--core 7.94 32.7 --D-centre 0.0772 --D 0.163 --chi-centre 0.0472 --chi 0.709 --steepness 1.24 --shadow-recycling 0.094` |
| Low, power too | `--core 0.244 105 --D-centre 0.102 --D 1.77 --chi-centre 0.0316 --chi 16.9 --steepness 3.61 --carbon 0.0133 --carbon-centre 0.0159` |
| Medium, power too | `--core 1.54 113 --D-centre 0.0366 --D 4.37 --chi-centre 0.0252 --chi 0.188 --steepness 3.75 --carbon 0.00116 --carbon-centre 0.00106 --shadow-recycling 0.0893` |
| High, power too | `--core 10.3 41.1 --D-centre 0.0944 --D 0.236 --chi-centre 0.104 --chi 9.18 --steepness 6 --shadow-recycling 0.0221` |

With the full drift, from the run without (`1e-5`: `sigma_perp` in the input):

    python3 xpoint_restart.py standard-lowdens-recycling standard-lowdens-exb 1e-5
    mpirun -np 2 hermes-3 -d standard-lowdens-exb restart

`--finest 0.004` also works without drift; with it the solver stalls. Without `--xpoint` the grid ends at 97% of the radius, on one processor: `--core` is then the plasma at the separatrix and `--wall` the plasma behind the
island, and the commands that `make_case.py` prints use `add_potential.py`.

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

## Through the separatrix

With `--xpoint R` the grid does not end at the separatrix. It goes on to R times the radius of the island, 1.2 cm further at the O-point and 3 cm at the X-points for R = 1.3, on both sides: the confined plasma on the core side, and on the wall side
the region between the islands and the targets. x is still the flux H, and y runs along the lines H = const from one X-point to the next. At an X-point the next island begins, which is the same as this one. So outside of the separatrix each half is periodic by itself,
while inside y goes around the O-point (`mesh:type = island`, `include/island_mesh.hxx`). Density and temperature are set 1.2 cm inside the last closed surface. Their values at the separatrix, and the power that crosses it, are results.

`helium-beam/outside_view.py` follows the field lines outside of the separatrix on the wall side to the real targets, in 15 planes. Near the X-points they are 100-300 m long, near the middle of the island 6-15 m. Inside, near the separatrix, they are 400-1000 m long.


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
include the systematic error of the atomic data, more than 30% [1]. 38 x 64 cells, `--xpoint 1.3`.

These programs had **reversed field**: 20230117.67 is given as such in [4], and 20230117.65 in the paper on the x-ray spectrometer (OSTI 3376658). [1] does not say it. The beam goes along the
symmetry line of the model island, so its profiles are the same for both directions, to 0.3e18 m^-3.

| | Te | n | rms | inside | Separatrix, core side: n [1e18 m^-3], Te [eV] | Power in [MW] |
|---|---|---|---|---|---|---|
| **Low density** (0.7e19 m^-3, 1 MW), measured | 74, 56, 41, 31 \| 29, 44, 52 | 1.7, 1.5, 1.2, 1.1 \| 1.1, 0.9, 0.7 | | | 2.4 [1]; 50-120 [6] | 0.5-1 |
| No drift | 71, 58, 43, 29 \| 27, 38, 45 | 1.7, 1.5, 1.2, 1.1 \| 1.0, 0.9, 0.6 | 0.09, 0.05 | 10 of 20, 20 of 20 | 1.9, 95 | 0.36 |
| No drift, power fitted | 88, 67, 41, 30 \| 29, 36, 47 | 1.9, 1.4, 1.1, 1.0 \| 1.0, 1.0, 0.8 | 0.14, 0.08 | 3 of 20, 18 of 20 | 2.2, 100 | 0.62 |
| **Medium density** (3e19 m^-3, 3 MW), measured | 36, 29, 23, 20 \| 25, 30, 31 | 10.5, 9.2, 7.4, 6.9 \| 7.5, 7.7, 7.2 | | | 9-10 [1]; 50-120 [6], 30-100 [7] | 1.5-3 |
| No drift | 39, 31, 24, 20 \| 26, 28, 22 | 12.5, 10.0, 7.7, 6.6 \| 7.1, 6.9, 5.2 | 0.11, 0.11 | 12 of 20, 13 of 20 | 16.5, 56 | 0.66 |
| No drift, power fitted | 56, 37, 24, 21 \| 25, 27, 23 | 14.1, 11.2, 7.6, 6.8 \| 7.5, 7.4, 5.6 | 0.19, 0.14 | 9 of 20, 13 of 20 | 14.2, 102 | 1.99 |
| Full drift, parameters of the first | 55, 50, 43, 42 \| 43, 42, 38 | 14.2, 10.7, 6.4, 5.8 \| 6.2, 5.9, 4.0 | 0.55, 0.24 | 0 of 20, 7 of 20 | 16.2, 57 | 0.59 |
| Full drift, parameters of the second | 93, 87, 84, 80 \| 79, 85, 82 | 11.4, 5.7, 1.8, 1.9 \| 1.9, 1.9, 2.0 | 1.17, 1.18 | 0 of 20, 3 of 20 | 13.9, 100 | 2.73 |
| **High density** (6e19 m^-3, 4 MW), measured | 29, 26, 21, 18 \| 17, 17, 18 | 49, 32, 22, 20 \| 17, 19, 19 | | | | 2-4 |
| No drift | 27, 24, 21, 20 \| 18, 17, 15 | 35, 27, 21, 19 \| 20, 19, 15 | 0.08, 0.15 | 19 of 19, 14 of 20 | 56, 31 | 0.97 |
| No drift, power fitted | 37, 31, 26, 24 \| 26, 25, 21 | 44, 32, 25, 23 \| 22, 21, 18 | 0.31, 0.16 | 2 of 19, 11 of 20 | 77, 40 | 2.64 |
| Full drift, parameters of the first | 31, 30, 29, 27 \| 26, 23, 19 | 52, 44, 35, 29 \| 24, 18, 11 | 0.31, 0.34 | 5 of 19, 3 of 20 | 56, 31 | 0.78 |

"Power in": the measured range is the heating power minus up to half of it for radiation [1]. Te of [6] is from Thomson scattering just inside the last closed surface, in low iota, with little dependence on density and power; [7] gives 30-100 eV
for standard at 4.7 MW. n of [1] is what EMC3-Eirene needed. The cases without drift were run from scratch with the commands above, 4-5 minutes each, and are steady. Those with drift were followed until the last output
changed by less than 0.5%, the one with the power only to 7%.

**Without drift the model fits the beam at all three densities**, and with more transport at the separatrix the power at the same time. At low density the values at the separatrix are then as measured. At medium density n there is 40-60% above that of [1], and at high density above the line average, which is not credible.
The fitted transport at the separatrix is then large: chi = 17 m^2/s (low), D = 4.4 (medium), chi = 9 (high), falling to 0.02-0.1 at the O-point, most of it in the last 1-2 cm. See Power.

**With the full drift it does not**, and its effect is too strong. These cases are not refitted. With the same parameters Te at the O-point goes from 22 to 42 eV at medium density. With the transport that fits the power Te is 80 eV everywhere. High density changes least, but n falls too slowly from the core side and too fast on the wall side. At low density the
solver stalls with these parameters. There a steady case with drift exists only on the grid that ends at the separatrix (`--wall 0.05 35`, without `--xpoint`): `--core 0.195 83.8 --D-centre 0.055 --D 2.66 --chi-centre 0.0274 --chi 2.98 --steepness 1.77 --carbon 0.0133 --carbon-centre 0.115`, with
Te 67, 59, 48, 30 | 28, 44, 48 and n 1.8, 1.5, 1.1, 0.8 | 0.7, 0.7, 0.5; 10 and 11 of 20 points. The plasma behind the island is an assumption there.

The plasma crosses the island, from one X-point to the other, because phi falls nearly all the way, from 235 V at the last closed surface to 40-110 V behind the island (medium density). Measurements say that it does not: gas puff imaging sees the flow change its direction twice between the last closed
surface and the O-point (at 8e19 m^-2) [5]. Near the last closed surface E_r itself is not too large: in the model up to 4 kV/m at medium and 1 kV/m at high density, on the beam; Doppler reflectometry has 9-10 kV/m in the scrape-off layer at 4.5 MW [8], and [1] estimates 6 to 1 kV/m from low to high density. What is too large is the drop across
the rest of the island. The likely reason is that the plasma on the wall side is too thin and cold: at high density the reciprocating probes have 18-28 eV out to 70% of the radius behind the edge of the shadow, the model 5-12 eV. More recycling there (up to 0.9), D and chi of 1 m^2/s in the shadow, and friction and viscosity that act on
the diamagnetic flow of the ions too were tried at medium density. Each changed little.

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
3. **Where the shadow begins** and how long the lines in it are (`--target traced` above).

What the comparison does not say:

- The fits have 7 to 9 free numbers. Several combinations are nearly as good: they show what is possible.
- The profile between 4.8 and 6.1 cm is interpolated across the hole at the O-point.

## Power

The power into the islands is the diffusive and conductive flow through the outer boundary on the core side (`power()` in `helium-beam/model.py`; the ExB flow does not cross it). Heating was 1, 3 and 4 MW, and less than half of it was radiated [1].

Until January 1, 2027 the grid ended at 97% of the radius, and the islands were 25% too small (below). The model then took only 0.14-0.46 MW, and more only with a separatrix that was much too hot or dense. Now 0.36, 0.66 and 0.97 MW enter at low, medium and high density
with the transport that fits the beam, and the power can be raised further by more transport at the separatrix. The rest goes **through the region of the X-points**:

| Without drift | Medium, beam only | Medium, beam and power |
|---|---|---|
| Power in [MW] | 0.66 | 1.99 |
| - through the separatrix within 23 degrees of the X-points, from the core side | 0.15 | 1.15 |
| - out of the island through the separatrix on the wall side | 0.15 | 1.32 |
| To the targets, from inside the separatrix | 0.19 | 0.27 |
| To the targets from outside, and out of the grid on the wall side | 0.13 | 1.29 |

The difference is ionisation, charge exchange and radiation. At the X-points the two sides of the island touch, so heat gets across in a few mm to the long lines on the wall side. What flows along the field around the island is limited by the pitch (0.0024) and hardly changes.
In the grid up to 1.3 times the radius 0.84 of the 1.99 MW leave through its outer boundary on the wall side, where the plasma is set to nearly nothing. With a grid up to 1.6 times the radius this is 0.32 MW and the total 1.76 MW. With 128 cells in angle and half as wide cells at the separatrix the total is 1.90 MW, and 1.13 MW near the X-points.

What carries the heat across the X-points is not answered: 4-17 m^2/s is far above the 0.02-0.3 m^2/s that the reciprocating probe finds from the fluctuations [5]. In the model the ExB flow goes in and out of the islands there with 1-1.5 MW in each direction.
With the power fitted at low and high density, 0.21 of 0.62 and 1.01 of 2.64 MW cross near the X-points.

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

  These are from the grid that ends at the separatrix, before the area was corrected. With `--xpoint` and the full drift (parameters of the fit without drift): 0.5-0.6 at the edge of the shadow and 1.8-2.2 at the strike line at medium and high density, so still on the wrong side.

  Without drift it is 1. At the edge of the shadow only the low density case is on the right side, and there half as strong as measured at 2.7e19 m^-2. At the strike line only high density agrees. [5] finds E_r mostly positive, so that in reversed field the plasma flows from
  the upper to the lower side. The model has this near the symmetry line at all densities, and on the whole wall side at low density. At medium and high density it has a hole in phi and n next to the shadow in the upper half, at 35-45% of the radius, and around it
  the plasma flows the other way. The probes are not part of the fits.
- Gas puff imaging in forward field [5] has 1.8 km/s upwards near the last closed surface, 1.2 km/s downwards before the O-point and 1.3 km/s upwards at the O-point, at 8e19 m^-2. The model (runs before January 1, 2027, not repeated) has 0.9 km/s upwards on the core side and 1.2 km/s upwards on the wall side,
  and no downward flow between. At 3e19 m^-2 the measured flow is 4 km/s near the last closed surface; the model at 0.9e19 m^-2 has 2.7 km/s.

4. Killer et al., Nucl. Fusion 65 (2025) 056026, Figs 9 and 11 (`probes.py`: read from the figure)
5. Killer et al., Nucl. Fusion 66 (2026) 056031, Figs 6 and 8-10
6. Kriete et al., Nucl. Fusion 63 (2023) 026022
7. Bold et al., arXiv:2407.12072
8. Carralero et al., arXiv:2210.02134

`helium-beam/fit_profiles.py` makes the fits, `helium-beam/plot_profiles.py` the figure.

What was wrong before January 1, 2027, in all results with this model:

- **The island was 25% too small** with `--target traced`. The half width of 4.0 cm is right, but the distance between the X-points was 0.82 instead of 1.07 m (`rs` in `make_grid.py`). The area inside each surface is now within 6% of that of the traced ones. The plasma turned around
  the O-point 30% too fast with the drift: the time of a turn has to be B dA/dphi. The power and the loss to the targets were too small by the same factor.

- The viscosity was 1 m^2/s whatever D was. Near the O-point it held pressure differences of
  a factor 2 and more along the field.
- With the drift, plasma that crossed the small hole at the O-point came out with the density
  of the other side (`inner_axis` in `binormal_exb_drift`): a jump by a factor 3-4 there.
- With the drift, without `--wall`, the ExB flow through the wall-facing boundary brought in plasma as from an endless reservoir: at high density 166 of 194 kW. Now it brings in only what it carried out (`outer_reservoir`).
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
- Without `--xpoint` the outermost 3% of the island is not in the grid and the power is too low. With it, density and temperature are set close to the separatrix, and the islands of the chain are all the same.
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
