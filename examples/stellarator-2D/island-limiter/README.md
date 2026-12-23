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
| `exb/` | Evolving potential and ExB drift, no neutrals. **Not physical yet** |
| `refine_restart.py` | Interpolates a restart file to a finer grid |
| `island_metric.py` | Test of metric components averaged along traced field lines, against exact values (not used by the grid) |

## Running

    python3 make_grid.py 32 64 0.6 island_32x64.nc
    hermes-3 -d recycling

Needs PETSc with MUMPS. For 64 x 128, converge 32 x 64 first, make the finer grid,
set `mesh:file` in a new case directory, and run it with `restart` after

    python3 refine_restart.py recycling/BOUT.restart.0.nc fine/BOUT.restart.0.nc 64 128

## Timings (one slow cloud core)

| Case | Grid | Plasma time | Wall time |
|---|---|---|---|
| `recycling` | 32 x 64 | 1.3 s, steady | 19 min |
| `recycling`, from the coarse state | 64 x 128 | 21 ms | about 13 min |
| `exb` | 32 x 64 | 0.9 ms, not steady | 9.5 min |

## Known limitations

- The sheath and target boundaries do not carry the ExB flow, so in `exb` one
  target is emptied (density ratio about 40 within 0.1 ms).
- The g12 metric term is neglected. An orthogonal angle is not an option: for a
  flat island its lines bunch up near the O-point.
- The outer boundary has no loss to the private flux region.
- `relax_potential:diamagnetic = false` crashes (curvature vector never
  initialised), hence `true` with zero curvature in the grid.
- Do not add `binormal_exb_drift`, `binormal_stpm` or `dneut = 1/Theta^2` from the
  1D model: the metric already contains the field line pitch.
