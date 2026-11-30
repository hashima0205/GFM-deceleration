# Third-party components

The LCL filter, dq transformations, PI-controller equations and DroopOuter derive from [PowerDynamics.jl](https://github.com/JuliaEnergy/PowerDynamics.jl), version 4.4.0, registered source tree `b2c2d56c664c475b4dbb19280b8420c5b0d68f30`. The supplied model uses a recorded 60 Hz nominal-frequency adaptation.

The derived electrical and inner-control equations are implemented in [gfm_dynamics.jl](../models/gfm_dynamics.jl); their parameter definitions and coordinate conventions are in [model.jl](../models/model.jl). The shared electrical/PI path is distinct from the Droop and VSM outer-control branches in `rhs!`. The detailed source-migration audits remain available in Git history at tag `before-study-cleanup-2026-12-01`. The current publication tree retains the numerical equations and their compact regression fixtures, without the historical validation datasets.

The complete upstream copyright and license notices are retained in [PowerDynamics.txt](licenses/PowerDynamics.txt). This notice does not assign a license to the repository as a whole.
