# Paper-to-code map

| Paper content | Study / inputs | Saved figure | Redraw command |
|---|---|---|---|
| System and GFM model | [Model parameters and settings](../models/parameters.toml) | [System PDF](figures/system.pdf) | `python docs/figures/system.py` |
| A/B/C time responses | [Time-domain study](../studies/time_domain/), `cases.csv`, `data/A`, `data/B`, `data/C` | [Time-response PDF](../studies/time_domain/figures/time_response_angle.pdf) | `python studies/time_domain/plot_time_series.py` |
| Case C electrical responses | Time-domain `data/C/observations.csv.gz` | [VSM voltage/current/power PDF](../studies/time_domain/figures/vsm_electrical_response.pdf) | `python studies/time_domain/plot_time_series.py` |
| Combined four-panel time-response layout (candidate) | Time-domain `data/A`, `data/B`, `data/C` | [Two-column PDF](../studies/time_domain/figures/time_response_overview.pdf) | `python studies/time_domain/plot_time_series.py --layout wide` |
| VSM power flows across fault clearing | Time-domain `data/C/observations.csv.gz`, stage-exact records at 1.15 s | [Compact PDF](../studies/time_domain/figures/power_flow_vsm_fault_vs_post.pdf); [full reference](../studies/time_domain/figures/power_flow_vsm_fault_vs_post_full.pdf) | `python studies/time_domain/plot_power_flow.py` |
| Stable-equilibrium power-flow comparison (candidate) | Time-domain `data/C/pre_root.csv`, `post_root.csv`, `equilibria.csv` | [Compact PDF](../studies/time_domain/figures/power_flow_vsm_equilibria.pdf); [full reference](../studies/time_domain/figures/power_flow_vsm_equilibria_full.pdf) | `python studies/time_domain/plot_power_flow.py --comparison equilibria` |
| VSM Case C basin / fault duration | [Basin study](../studies/basin/), `settings.toml` | [Basin PDF](../studies/basin/figures/vsm_basin_fault_duration.pdf) | `python studies/basin/plot.py` after CSV import |

The Basin row refers to the new 376-point figure. Its required archive is still missing; see the study's explicit data status. No old 43-point figure is substituted. Figure filenames identify manuscript content even if figure numbers change during editing.

The included A/B/C observations are publication runs. Computations write to `data/` and plotting writes to `figures/` in each study; rerunning a time-domain case replaces its saved data after successful completion. Historical validation runs, alternative initial-state sections and parameter searches are not part of the working publication tree.

The manuscript time-response figures use absolute simulation time (fault at 1.00 s, clearing at 1.15 s). The angle figure shows the mean change over buses 2/3/7; the VSM electrical figure retains individual buses. See the time-domain guide for definitions and voltage clipping.
