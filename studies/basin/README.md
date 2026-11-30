# VSM basin section and fault-duration comparison

This study corresponds to the paper's single VSM Case C phase-plane figure. With `Gf = 20 pu`, a 0.15 s fault produces negative rotation and a 0.50 s fault is followed by recovery. The background is a prescribed initial-state section with 376 sampled points classified over 1000 s.

- `settings.toml`: case, two fault durations, conductance, horizon and solver policy.
- `run.jl`: recompute section classifications and/or physical fault trajectories.
- `plot.py`: redraw the paper figure from the point and trajectory CSVs.
- `import_data.py`: import just the required data from the author's ZIP/extracted archive.
- `data/`: equilibrium/saddle projections and, after import, the point/trajectory CSVs.
- `figures/`: the supplied paper [PDF](figures/vsm_basin_fault_duration.pdf) and [PNG](figures/vsm_basin_fault_duration.png).

## Current data status

The required `case_C_basin_two_trajectories.zip` is **not included yet**. Its 376-point background and two archived trajectory CSVs cannot be reconstructed from the supplied PNG/PDF. The old coarse 43-point section has been removed from this publication tree and is not presented as the paper's dataset.

After obtaining the archive, import it once:

```bash
python studies/basin/import_data.py /path/to/case_C_basin_two_trajectories.zip
python studies/basin/plot.py
```

The importer also accepts an extracted directory. It checks the expected columns, Case C point count and fault settings, and records hashes. Once these CSVs are imported and committed, replotting needs no external archive or Julia simulation.

## Recompute

```bash
# Physical trajectories can be recomputed without the missing point archive.
OPENBLAS_NUM_THREADS=1 julia +1.12.5 --project=. studies/basin/run.jl --mode trajectories

# Recompute classifications at the imported 376 points and both trajectories.
OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=8 julia +1.12.5 --project=. studies/basin/run.jl
```

`--case A,B,C` permits additional control cases without adding study directories. Section computation requires a point CSV with `case`, `angle_rad`, and `frequency_deviation_hz` columns containing the chosen cases. Use `--points FILE` for a new sampling design, `--mode section` or `--mode trajectories` to run only one task, and `--data DIR` for another run. `--horizon` and `--limit` support short execution checks; their outputs are not publication classifications.

Each case writes a single section CSV, two trajectory CSVs and a summary under `data/<case>/`. Existing case directories are preserved; use `--data DIR` for another run. Initial/final states are retained in the section table. The plot entry is the paper's Case C renderer. To redraw newly computed paths with the imported background:

```bash
python studies/basin/plot.py studies/basin/data/C/C_duration_0.5.csv studies/basin/data/C/C_duration_0.15.csv studies/basin/figures/vsm_basin_fault_duration --states studies/basin/data/points.csv
```

## Section definition and interpretation

Only the internal angles and frequency coordinates of GFMs at buses 2/3/7 are changed from the post-fault equilibrium. Their angle offsets are preserved. Electrical states, PI states, Q-filter states, Bus 1 and VSM washout states retain equilibrium values initially. Network voltages are reconstructed algebraically. All differential states then evolve.

Coordinates are arithmetic means of unwrapped internal angles relative to Bus 6 and frequency deviations from 60 Hz. Fault trajectories are projections of full-state evolutions, generally outside the initial-state section. A background color at a projected clearing state does not predict its outcome. Triangle interiors are not verified by vertex classifications; finite-time rotation is not a proof of a stable rotating attractor.

The saved roots are from the same Case C post-fault model; the full equilibrium states are shared with the time-domain study. The imported archive identifies the new section and trajectories; archived figures originated from upstream `GFM-negative-rotation` commit `08448ac`.
