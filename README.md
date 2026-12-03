# GFM deceleration

Implementation accompanying **Fault-induced Decelerating Loss of Synchronism in Multi-Grid-Forming Inverter Systems**.

Four grid-forming inverters in an eight-bus network are compared under Droop and VSM control. The model retains LCL filters, voltage/current PI controllers, a circular current-command limiter, and network switching.

<p align="center"><img src="docs/figures/system.png" alt="Eight-bus network and GFM model" width="520"></p>

The fault is represented at the Bus 4 end of L7. The reference Droop/VSM runs apply it at 1.00 s and clear it at 1.15 s by removing the shunt and opening L7.

## Paper and code

| Study | Paper content | Contents and commands |
|---|---|---|
| [Time domain](studies/time_domain/) | Droop/VSM time responses and VSM power-flow comparison | [Study guide](studies/time_domain/README.md) |
| [Basin](studies/basin/) | VSM: initial-state section and fault-duration comparison | [Study guide](studies/basin/README.md) |

`studies/` contains these two studies. Each keeps its own scripts, numerical results in `data/`, and plots in `figures/`. Shared equations, physical parameters, solver settings are in [models](models/). The [complete model specification](docs/model.md) gives the equations, line impedances, controller parameters, switching and initialization in one page.

The current model uses rounded network parameters: L2/L3 admittance magnitudes 5.03/1.00 pu and load conductance 2.27 pu. The included numerical data and figures still use the preceding parameters; regenerate time-domain results before using them to evaluate the rounded settings. The supplied Basin figure also predates this change.

The Basin study can generate its own regular grid and equilibria from the current model, then plot each cell's computed outcome. It observes each point for 30 s and extends unresolved points to 60 s. The previously supplied 376-point manuscript figure and existing data are retained separately; their original point/trajectory archive is still unavailable.

## Environment setup

Prerequisites: Julia **1.12.5**, Python **3.12+** with `venv` and `pip`, a Bash-compatible shell, and `gzip`. On Windows, use WSL for these commands. Internet access is needed for the initial dependency installation. Run commands from the repository root.

| File | Purpose |
|---|---|
| [JuliaProject.toml](JuliaProject.toml) | Julia dependencies and compatibility requirements |
| [JuliaManifest.toml](JuliaManifest.toml) | Exact resolved Julia dependency versions, including transitive dependencies |
| [requirements-python.txt](requirements-python.txt) | Pinned Python plotting/data packages |

```bash
juliaup add 1.12.5
julia +1.12.5 --project=. -e 'using Pkg; Pkg.instantiate()'
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements-python.txt
```

If Julia 1.12.5 was installed directly, use that installation's `julia` instead of `julia +1.12.5`. Keep both Julia environment files. `--project=.` selects this repository; `Pkg.instantiate()` installs its recorded dependencies. No installation as a registered Julia package is needed. Activate `.venv` in each new shell for Python commands.

## Reproduce

```bash
# Redraw the saved Droop/VSM time responses; no Julia integration needed.
python studies/time_domain/plot_time_series.py

# Recompute the three publication cases, or select just VSM with --case vsm.
OPENBLAS_NUM_THREADS=1 julia +1.12.5 --project=. studies/time_domain/compute_time_domain.jl

# Compute a new VSM basin grid and its fault trajectories, then plot.
OPENBLAS_NUM_THREADS=1 JULIA_NUM_THREADS=8 julia +1.12.5 --project=. studies/basin/compute_basin.jl
python studies/basin/plot.py
```

For time-domain studies, `compute_time_domain.jl` saves numerical results to `data/<case>/`; `plot_time_series.py` and `plot_power_flow.py` read them and write PDFs/PNGs to `figures/`. A successful run replaces the selected case's data, and plotting replaces its figures. Use `--data DIR` and the plotting option `--figures DIR` for separate experiments. See the study guides for details and the [model specification](docs/model.md) for equations, parameters and PowerDynamics-derived components.

<details>
<summary>Figure files and redraw commands</summary>

| Paper content | Study / inputs | Saved figure | Redraw command |
|---|---|---|---|
| System and GFM model | [Model parameters and settings](models/parameters.toml) | [System PDF](docs/figures/system.pdf) | `python docs/figures/system.py` |
| Droop/VSM time responses | [Time-domain study](studies/time_domain/), `cases.csv`, `data/droop_fast`, `data/droop_slow`, `data/vsm` | [Time-response PDF](studies/time_domain/figures/time_response_angle.pdf) | `python studies/time_domain/plot_time_series.py` |
| VSM electrical responses | Time-domain `data/vsm/observations.csv.gz` | [VSM voltage/current/power PDF](studies/time_domain/figures/vsm_electrical_response.pdf) | `python studies/time_domain/plot_time_series.py` |
| Combined four-panel time-response layout (candidate) | Time-domain `data/droop_fast`, `data/droop_slow`, `data/vsm` | [Two-column PDF](studies/time_domain/figures/time_response_overview.pdf) | `python studies/time_domain/plot_time_series.py --layout wide` |
| VSM power flows across fault clearing | Time-domain `data/vsm/observations.csv.gz`, stage-exact records at 1.15 s | [Compact PDF](studies/time_domain/figures/power_flow_vsm_fault_vs_post.pdf); [full reference](studies/time_domain/figures/power_flow_vsm_fault_vs_post_full.pdf) | `python studies/time_domain/plot_power_flow.py` |
| Stable-equilibrium power-flow comparison (candidate) | Time-domain `data/vsm/pre_root.csv`, `post_root.csv`, `equilibria.csv` | [Compact PDF](studies/time_domain/figures/power_flow_vsm_equilibria.pdf); [full reference](studies/time_domain/figures/power_flow_vsm_equilibria_full.pdf) | `python studies/time_domain/plot_power_flow.py --comparison equilibria` |
| VSM basin grid / fault duration | [Basin study](studies/basin/), `data/vsm/` | New output: `vsm_basin_grid.pdf`; [retained manuscript figure](studies/basin/figures/vsm_basin_fault_duration.pdf) | `python studies/basin/plot.py` after the Julia grid run |

The new Basin grid is computed locally without an external archive. Its figure, the equilibrium plots and combined time-response layout are candidates rather than additional adopted manuscript figures.

</details>
