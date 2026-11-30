# Publication studies

- [time_domain](time_domain/): the three A/B/C simulations, their time responses, and Case C power flows.
- [basin](basin/): the VSM initial-state section and fault-duration comparison.

Run commands from the repository root. Inputs and results are kept with the study they serve. Numerical results go into each study's `data/`; plotting writes to `figures/`. Shared physical/model settings are in [models](../models/); exploratory runs are not part of this publication tree.

`io.jl` contains only the CSV I/O and calculation-setting records shared by the two studies. Both run scripts load `models/simulation.jl` for the model, shared solver and classification routines; the time-domain schedule and Basin section construction stay in their respective `run.jl`.
