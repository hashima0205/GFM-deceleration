# Paper-to-code map

| Paper content | Study / inputs | Saved figure | Redraw command |
|---|---|---|---|
| System and GFM model | [Physical parameters](../src/parameters.toml), [network settings](../src/settings.toml) | [System PDF](figures/system.pdf) | `python docs/figures/system.py` |
| A/B/C time responses | [Time-domain study](../studies/time_domain/), `cases.csv`, `data/A`, `data/B`, `data/C` | [Time-response PDF](../studies/time_domain/figures/time_response_ABC.pdf) | `python studies/time_domain/plot.py` |
| Case C pre-fault / clearing +1 s flows | Time-domain `data/flows/pre` and `data/flows/post_1s` | [Pre-fault](../studies/time_domain/figures/C_pre_equilibrium.pdf), [post-fault](../studies/time_domain/figures/C_post_1s.pdf) | `python studies/time_domain/power_flow.py` |
| VSM Case C basin / fault duration | [Basin study](../studies/basin/), `settings.toml` | [Basin PDF](../studies/basin/figures/vsm_basin_fault_duration.pdf) | `python studies/basin/plot.py` after CSV import |

The Basin row refers to the new 376-point figure. Its required archive is still missing; see the study's explicit data status. No old 43-point figure is substituted. Figure filenames identify manuscript content even if figure numbers change during editing.

Saved A/B/C observations are unchanged publication runs. New computations and figures go into each study's ignored `outputs/`. Historical validation runs, alternative initial-state sections and parameter searches are not part of the working publication tree.
