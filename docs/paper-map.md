# Paper-to-code map

| Paper content | Study / inputs | Saved figure | Redraw command |
|---|---|---|---|
| System and GFM model | [Model parameters and settings](../models/parameters.toml) | [System PDF](figures/system.pdf) | `python docs/figures/system.py` |
| A/B/C time responses | [Time-domain study](../studies/time_domain/), `cases.csv`, `data/A`, `data/B`, `data/C` | [Time-response PDF](../studies/time_domain/figures/time_response_angle.pdf) | `python studies/time_domain/plot_time_series.py` |
| Case C electrical responses (candidate) | Time-domain `data/C/observations.csv.gz` | [VSM voltage/current/power PDF](../studies/time_domain/figures/vsm_electrical_response.pdf) | `python studies/time_domain/plot_time_series.py` |
| Combined four-panel time-response layout (candidate) | Time-domain `data/A`, `data/B`, `data/C` | [Two-column PDF](../studies/time_domain/figures/time_response_overview.pdf) | `python studies/time_domain/plot_time_series.py --layout wide` |
| Case C pre-fault / clearing +1 s flows | Time-domain `data/C/observations.csv.gz` (network reconstructed at each snapshot) | [Pre-fault](../studies/time_domain/figures/power_flow_C_prefault.pdf), [post-fault](../studies/time_domain/figures/power_flow_C_postfault_1s.pdf) | `python studies/time_domain/plot_power_flow.py` |
| VSM Case C basin / fault duration | [Basin study](../studies/basin/), `settings.toml` | [Basin PDF](../studies/basin/figures/vsm_basin_fault_duration.pdf) | `python studies/basin/plot.py` after CSV import |

The Basin row refers to the new 376-point figure. Its required archive is still missing; see the study's explicit data status. No old 43-point figure is substituted. Figure filenames identify manuscript content even if figure numbers change during editing.

The included A/B/C observations are publication runs. Computations write to `data/` and plotting writes to `figures/` in each study; rerunning a time-domain case replaces its saved data after successful completion. Historical validation runs, alternative initial-state sections and parameter searches are not part of the working publication tree.

The new time-response candidates use absolute simulation time (fault at 1.00 s, clearing at 1.15 s), whereas the manuscript currently describes a clearing-relative time axis. See the time-domain guide for quantity definitions and draft captions before replacing manuscript figures.
