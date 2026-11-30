# Time-domain simulations

This study contains the paper's A/B/C comparison and the Case C pre-fault / clearing +1 s power-flow pair. A and B use Droop with `tau_p = 0.02 s` and `1 s`; C uses VSM with `H = 2.5 s`, `D1 = 0`, `D2 = 100`, `omega_D = 50 s^-1`. See [cases.csv](cases.csv).

- `run.jl`: recompute A/B/C using the shared model.
- `plot.py`: redraw the time-response comparison; display range, colors and line styles are defined at its top. Case names and control parameters are read from the case/run metadata.
- `power_flow.py`: redraw the two saved, audited Case C power-flow snapshots.
- `data/`: preserved publication observations, equilibria, per-machine classifications and flow snapshots. The full native trajectories can be regenerated; they are not duplicated in this archive.
- `figures/`: reference figures used by the manuscript.
- `outputs/`: new calculations and plots (ignored by Git).

From the repository root, after [environment setup](../../README.md#environment-setup):

```bash
python studies/time_domain/plot.py
python studies/time_domain/power_flow.py
OPENBLAS_NUM_THREADS=1 julia +1.12.5 --project=. studies/time_domain/run.jl
```

Use `--case C` or `--case A,B`, `--strict`, `--horizon <seconds>` and `--output <directory>` as needed. The publication horizon is 1000 s after clearing; a short horizon is only an execution check. Calculations reject conflicting existing output directories. Plots accept `--results <directory>` to read a fresh run instead of the saved observations.

The CSV snapshots used by `power_flow.py` are fixed reference data for the paper; that command does not derive snapshots from a new run. The shared model/parameters are in [src](../../src/). Data hashes and their source revision are recorded in `data/manifest.toml`.
