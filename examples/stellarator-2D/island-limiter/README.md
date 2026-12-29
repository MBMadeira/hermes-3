# 2D island SOL (limiter topology around the O-point)

Work in progress. Extends the 1D island models in `examples/stellarator-1D` to
two dimensions: radius from the island O-point (x) and angle around it (y), with
symmetry along the O-point line. The island is treated like a tokamak with a
large limiter: closed surfaces around the O-point, open ones ending on two target
faces. Plasma enters through the outer boundary, on the core-facing half: either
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

    python3 make_case.py standard      # or low, high
    hermes-3 -d standard-recycling
    python3 add_potential.py standard-recycling/BOUT.restart.0.nc standard-exb/grid.nc standard-exb/BOUT.restart.0.nc
    hermes-3 -d standard-exb restart

Needs PETSc with MUMPS. An optimised BLAS (OpenBLAS) makes the matrix
factorisation about 8 times faster than the reference one. `--drift 0.3` sets the
strength of the ExB drift, `--core n T` and `--wall n T` the plasma outside.

The test island with a heating source, without `make_case.py`:

    python3 make_grid.py 32 64 island_32x64.nc
    hermes-3 -d recycling

For 64 x 128, converge 32 x 64 first, make the finer grid, set `mesh:file` in a new
case directory, and run it with `restart` after

    python3 refine_restart.py recycling/BOUT.restart.0.nc fine/BOUT.restart.0.nc 64 128

## Plasma outside the island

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

## Timings (one slow cloud core)

| Case | Grid | Plasma time | Wall time |
|---|---|---|---|
| `low`, `standard`, `high`, `-recycling` | 32 x 64 | 84 ms, steady | 3-6 min |
| `standard-exb`, full drift | 32 x 64 | 6.7 ms, steady | 28 min |
| `low-exb`, full drift | 32 x 64 | 8.8 ms, steady | 16 min |
| `high-exb`, full drift | 32 x 64 | 3.2 ms, within about 5% of steady | 65 min, partly on two cores |
| Test island, `recycling` (reference BLAS) | 32 x 64 | 1.3 s, steady | 19 min |
| Test island, `recycling` from the coarse state (reference BLAS) | 64 x 128 | 21 ms | about 13 min |

Turbulence is a different matter. A 3D electromagnetic drift-reduced model
(`vorticity`, `electromagnetic` with flutter, no neutrals, no curvature) on
64 x 32 x 64 cells of the standard island needs about 2.7 evaluations of the
right-hand side per ion gyro-time with 20-30% fluctuations, and 4.4 microseconds per
cell each: about 0.8 core hours per millisecond and thousand cells. With nz = 1 there is
no turbulence, because `vorticity` inverts the Laplacian in x and z only.

## Known limitations

- The plasma outside the island has to be set. With a source and a floating edge
  (the test island) the ExB inflow through the outer boundary grows without limit
  after about 6 ms, already at 30% of the drift strength.
- Where the drift points away from a target, w reaches 12 (standard) to 35 (low
  iota) sound speeds in a cell or two at the limiter tip, where the potential falls
  from the last closed surface to the target.
- The timestep of the drift case falls to a fraction of a microsecond when the wall
  side is thin and the closed surfaces hot (high iota with 1e18 m^-3 outside).
- The power is low. Without drift, 0.15 MW (low iota), 0.2 MW (standard) and 0.35 MW
  (high iota) enter through the core side of all islands, against
  2-5 MW of heating in the experiments. The outermost 3% of the island, next to the
  separatrix, is not in the grid.
- The potential has zero gradient at the outer boundary, so the radial electric field
  of the confined plasma does not act on the island. The drift speeds are of order
  0.1 km/s and at most 0.8 km/s; measured ones are 1-3 km/s [1].
- On closed surfaces the radial electric field relaxes to zero (no diamagnetic or
  neoclassical currents). No curvature drift.
- The anomalous viscosity (`Div_a_Grad_perp_upwind_flows`) takes the density from
  one side depending on the sign of the velocity gradient, so it is not mirror
  symmetric where the density changes strongly between two cells.
- The g12 metric term is neglected. An orthogonal angle is not an option: for a
  flat island its lines bunch up near the O-point.
- Do not add `binormal_stpm` or `dneut = 1/Theta^2` from the 1D model: the metric
  already contains the field line pitch.
