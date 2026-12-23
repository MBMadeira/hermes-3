# 2D island SOL (limiter topology around the O-point)

Work in progress. Extends the 1D island models in `examples/stellarator-1D` to
two dimensions: radius from the island O-point (x) and angle around it (y), with
symmetry along the O-point line. The island is treated like a tokamak with a
large limiter: closed surfaces around the O-point, open ones ending on two target
faces. The plasma source is at the outer boundary, on the core-facing half.

| File | Purpose |
|---|---|
| `make_grid.py` | Grid, metric and sources for an idealised 5/5 island |
| `recycling/` | D+, e, neutrals and recycling (R = 0.95), no drifts |
| `exb/` | The same with the ExB drift of a self-consistent potential. **Work in progress** |
| `add_potential.py` | Prepares the restart file for `exb`: the potential that balances the currents |
| `refine_restart.py` | Interpolates a restart file to a finer grid |
| `island_metric.py` | Test of metric components averaged along traced field lines, against exact values (not used by the grid) |

## Running

    python3 make_grid.py 32 64 0.6 island_32x64.nc
    hermes-3 -d recycling

Needs PETSc with MUMPS. For 64 x 128, converge 32 x 64 first, make the finer grid,
set `mesh:file` in a new case directory, and run it with `restart` after

    python3 refine_restart.py recycling/BOUT.restart.0.nc fine/BOUT.restart.0.nc 64 128

The drift case starts from the converged recycling case, here at 30% of the drift
strength:

    python3 make_grid.py 32 64 0.6 island_32x64_drift0.3.nc 0.3
    python3 add_potential.py recycling/BOUT.restart.0.nc island_32x64_drift0.3.nc exb/BOUT.restart.0.nc
    hermes-3 -d exb restart

An optimised BLAS (OpenBLAS) makes the matrix factorisation about 8 times faster
than the reference one.

## How the drift is included

- `current_balance`: the potential, from div(j) = 0 with Ohm's law along the field
  and an anomalous perpendicular conductivity. There are no fast electrostatic
  waves, unlike with `vorticity` or `relax_potential`, which needed timesteps far
  below a microsecond here.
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
| `recycling` (reference BLAS) | 32 x 64 | 1.3 s, steady | 19 min |
| `recycling`, from the coarse state (reference BLAS) | 64 x 128 | 21 ms | about 13 min |
| `exb`, 30% drift | 32 x 64 | 2.1 ms | 6 min |

## Known limitations

- Drift strength: 30% runs with timesteps of tens of microseconds; at 60% they are
  about 20 times shorter or worse, and starting at 100% fails. Where the drift
  points away from a target w reaches several sound speeds, most of all at the
  limiter tip, where the potential falls from the last closed surface to the target
  within a cell or two.
- No steady state yet: at 30% the ExB inflow through the outer boundary, which
  brings plasma of the density at the edge, grows after about 6 ms until it is more
  than ten times the core source. The plasma outside the boundary has to be
  specified.
- On closed surfaces the radial electric field relaxes to zero (no diamagnetic or
  neoclassical currents). No curvature drift.
- The anomalous viscosity (`Div_a_Grad_perp_upwind_flows`) takes the density from
  one side depending on the sign of the velocity gradient, so it is not mirror
  symmetric where the density changes strongly between two cells.
- The g12 metric term is neglected. An orthogonal angle is not an option: for a
  flat island its lines bunch up near the O-point.
- Do not add `binormal_stpm` or `dneut = 1/Theta^2` from the 1D model: the metric
  already contains the field line pitch.
