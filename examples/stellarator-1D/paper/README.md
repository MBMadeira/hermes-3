# Reproducing the paper

Scripts that rerun every simulation behind the paper "Binormal E×B drift in a
1D model of the W7-X island scrape-off layer: analytic solutions and Hermes-3
simulations" and print the numbers in its tables.

| File | Purpose |
| --- | --- |
| `run_paper.sh HERMES OUT [STEP ...]` | Makes and runs all cases (steps `isothermal pressure fullsheath recycling sheath weak viscosity detachment`) |
| `mkrun.py RUN SOURCE [options] [section:key=value ...]` | Makes one run directory: a complete, edited copy of an input file, optionally with restart files |
| `paper_tables.py OUT` | Prints each table of the paper, with the published value next to the recomputed one |

```bash
./run_paper.sh /path/to/build/hermes-3 runs            # everything, about 80 minutes on one core
python3 paper_tables.py runs
python3 ../synthetic-cis/analyse_runs.py runs cis       # section 6.1
```

The runs use the inputs in `../kriete-exb-drift`, `../kriete-exb-drift-pressure`
and `../kriete-exb-drift-recycling`, edited by `mkrun.py`. Every run directory
holds the complete `BOUT.inp` it was run with; if it has a file `restart_from`,
it was restarted from the run named there. The run names are those expected by
`../synthetic-cis/analyse_runs.py`.

Finished runs are skipped, so `run_paper.sh` can be stopped and started again,
and single steps can be run on their own (`./run_paper.sh HERMES runs pressure`).
The steps `fullsheath`, `recycling`, `sheath`, `weak` and `detachment` need
BOUT++ built with PETSc for the Newton solver; `sheath`, `weak` and `viscosity`
start from runs of `recycling`.

The momentum-flux and target-flux check of section 3.4 is
`../kriete-exb-drift-pressure/check_momentum_flux.py`, which `paper_tables.py`
calls for sections 5.2 and 5.3.
