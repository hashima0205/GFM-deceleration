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

`studies/` contains these two studies. Each keeps its own scripts, numerical results in `data/`, and plots in `figures/`. Shared equations, physical parameters, solver settings, and classification rules are in [models](models/). Model documentation and the system drawing are in [docs](docs/).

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

# Check equations and the full saved 1000 s classifications.
OPENBLAS_NUM_THREADS=1 julia +1.12.5 --project=. models/check.jl
```

For time-domain studies, `run.jl` saves numerical results to `data/<case>/`; `plot_time_series.py` and `plot_power_flow.py` read them and write PDFs/PNGs to `figures/`. A successful run replaces the selected case's data, and plotting replaces its figures. Use `--data DIR` and the plotting option `--figures DIR` for separate experiments. See the study guides for details. The [paper map](docs/paper-map.md) lists all figure commands and the Basin data dependency. [Model and assumptions](docs/model.md) · [Third-party components](docs/third-party.md).
