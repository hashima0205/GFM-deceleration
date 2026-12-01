# GFM deceleration

Implementation accompanying **Fault-induced Decelerating Loss of Synchronism in Multi-Grid-Forming Inverter Systems**.

Four grid-forming inverters in an eight-bus network are compared under Droop and VSM control. The model retains LCL filters, voltage/current PI controllers, a circular current-command limiter, and network switching.

<p align="center"><img src="docs/figures/system.png" alt="Eight-bus network and GFM model" width="520"></p>

The fault is represented at the Bus 4 end of L7. The reference A/B/C runs apply it at 1.00 s and clear it at 1.15 s by removing the shunt and opening L7.

## Paper and code

| Study | Paper content | Contents and commands |
|---|---|---|
| [Time domain](studies/time_domain/) | A/B/C time responses and Case C power-flow comparison | [Study guide](studies/time_domain/README.md) |
| [Basin](studies/basin/) | VSM Case C: initial-state section and fault-duration comparison | [Study guide and data status](studies/basin/README.md) |

`studies/` contains these two studies. Each keeps its own scripts, numerical results in `data/`, and plots in `figures/`. Shared equations, physical parameters, solver settings are in [models](models/). The [complete model specification](docs/model.md) gives the equations, line impedances, controller parameters, switching and initialization in one page.

The paper's 376-point Basin figure is included, but its point/trajectory CSV archive has not yet been supplied to this repository. Replotting that figure requires importing the archive described in the Basin guide. The old 43-point section is not used as a replacement.

## Environment setup

Prerequisites: Julia **1.12.5**, Python **3.12+** with `venv` and `pip`, a Bash-compatible shell, and `gzip`. On Windows, use WSL for these commands. Internet access is needed for the initial dependency installation. Run commands from the repository root.

| File | Purpose |
|---|---|
| [JuliaProject.toml](JuliaProject.toml) | Julia dependencies and compatibility requirements |
| [JuliaManifest.toml](JuliaManifest.toml) | Exact resolved Julia dependency versions, including transitive dependencies |
| [requirements-python.txt](requirements-python.txt) | Pinned Python plotting/data packages, including SciPy for Basin triangulation |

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
# Redraw the saved A/B/C time responses; no Julia integration needed.
python studies/time_domain/plot_time_series.py

# Recompute the three publication cases, or select just C with --case C.
OPENBLAS_NUM_THREADS=1 julia +1.12.5 --project=. studies/time_domain/run.jl
```

For time-domain studies, `run.jl` saves numerical results to `data/<case>/`; `plot_time_series.py` and `plot_power_flow.py` read them and write PDFs/PNGs to `figures/`. A successful run replaces the selected case's data, and plotting replaces its figures. Use `--data DIR` and the plotting option `--figures DIR` for separate experiments. See the study guides for details and the [model specification](docs/model.md) for equations, parameters and PowerDynamics-derived components.

<details>
<summary>Figure files and redraw commands</summary>

| Paper content | Study / inputs | Saved figure | Redraw command |
|---|---|---|---|
| System and GFM model | [Model parameters and settings](models/parameters.toml) | [System PDF](docs/figures/system.pdf) | `python docs/figures/system.py` |
| A/B/C time responses | [Time-domain study](studies/time_domain/), `cases.csv`, `data/A`, `data/B`, `data/C` | [Time-response PDF](studies/time_domain/figures/time_response_angle.pdf) | `python studies/time_domain/plot_time_series.py` |
| Case C electrical responses | Time-domain `data/C/observations.csv.gz` | [VSM voltage/current/power PDF](studies/time_domain/figures/vsm_electrical_response.pdf) | `python studies/time_domain/plot_time_series.py` |
| Combined four-panel time-response layout (candidate) | Time-domain `data/A`, `data/B`, `data/C` | [Two-column PDF](studies/time_domain/figures/time_response_overview.pdf) | `python studies/time_domain/plot_time_series.py --layout wide` |
| VSM power flows across fault clearing | Time-domain `data/C/observations.csv.gz`, stage-exact records at 1.15 s | [Compact PDF](studies/time_domain/figures/power_flow_vsm_fault_vs_post.pdf); [full reference](studies/time_domain/figures/power_flow_vsm_fault_vs_post_full.pdf) | `python studies/time_domain/plot_power_flow.py` |
| Stable-equilibrium power-flow comparison (candidate) | Time-domain `data/C/pre_root.csv`, `post_root.csv`, `equilibria.csv` | [Compact PDF](studies/time_domain/figures/power_flow_vsm_equilibria.pdf); [full reference](studies/time_domain/figures/power_flow_vsm_equilibria_full.pdf) | `python studies/time_domain/plot_power_flow.py --comparison equilibria` |
| VSM Case C basin / fault duration | [Basin study](studies/basin/), `settings.toml` | [Basin PDF](studies/basin/figures/vsm_basin_fault_duration.pdf) | `python studies/basin/plot.py` after CSV import |

The Basin plot requires the missing 376-point CSV archive described in its study guide. The equilibrium and combined-layout plots are candidates rather than additional adopted manuscript figures.

</details>
