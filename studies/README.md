# Publication studies

- [time_domain](time_domain/): the three Droop/VSM simulations, their time responses, and VSM power flows.
- [basin](basin/): the VSM initial-state section and fault-duration comparison.

Run commands from the repository root. Inputs and results are kept with the study they serve. Numerical results go into each study's `data/`; plotting writes to `figures/`. Shared physical/model settings are in [models](../models/); exploratory runs are not part of this publication tree.

`study_io.jl` contains only the CSV I/O and calculation-setting records shared by the two studies. Both calculation scripts load `models/simulation.jl` for the model and shared solver; the time-domain schedule and Basin section construction/classification stay in `time_domain/compute_time_domain.jl` and `basin/compute_basin.jl`, respectively.
