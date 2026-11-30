# Model and implementation

The balanced averaged model contains four grid-forming inverters at buses 1/2/3/7, a fixed 60 Hz infinite bus at bus 6, and a constant-impedance load with parallel capacitive compensation at bus 5. Lines are algebraic series impedances. PWM and DC-source dynamics are outside the model.

| Component | Implementation |
|---|---|
| Typed parameters, state ordering, coordinate definitions | [model.jl](../models/model.jl), [parameters.toml](../models/parameters.toml) |
| Network stages and exact algebraic-voltage solution | [network_model.jl](../models/network_model.jl) |
| LCL, PI loops, limiter, Droop, VSM and washout | [gfm_dynamics.jl](../models/gfm_dynamics.jl) |
| Equilibria, observations, Jacobian and spectrum | [equilibria.jl](../models/equilibria.jl) |
| Shared time integration | [simulation.jl](../models/simulation.jl) |
| Time-domain switching schedule and CSV output | [run.jl](../studies/time_domain/run.jl) |
| Finite-time classifications | [Basin run.jl](../studies/basin/run.jl) |
| Basin coordinates and initial-state section | [run.jl](../studies/basin/run.jl) |
| Shared I/O and run records | [io.jl](../studies/io.jl) |

Power is measured as `P + jQ = Vc conj(Ig)` at the filter capacitor and grid-side current. Positive P/Q denote injection. Internal angles are unwrapped in the fixed infinite-bus frame. The 1.2 pu limiter acts on current commands, rather than clipping physical currents. PI integrators continue evolving during saturation; no anti-windup loop is included. Inner-loop decoupling uses nominal frequency.

## Outer control

With `nu = (omega - omega0)/omega0`, `omega0 = 2 pi 60`, and `delta_dot = omega0 nu`:

```math
\tau_p\dot P_f=P-P_f,\qquad \nu=m_p(P^*-P_f) \quad\text{(Droop)}.
```

```math
2H\dot\nu=P^*-P-(1/m_p+D_1)\nu-D_2(\nu-z),\qquad \dot z=\omega_D(\nu-z) \quad\text{(VSM)}.
```

Both use `tau_q Qf_dot = Q - Qf` and `Vref = Vset - Kq (Qf - Qset)`. When `D1 = D2 = 0`, the transformation `nu = mp (Pset - Pf)` gives `2H = tau_p/mp`; this identity alone is not independent validation.

[Parameter and state details](PARAMETERS.md) · [Third-party components](third-party.md) · [Basin section definition](../studies/basin/README.md#section-definition-and-interpretation).

The equilibrium solver starts from [prefault_equilibrium_guess.csv](../models/prefault_equilibrium_guess.csv) and [postfault_equilibrium_guess.csv](../models/postfault_equilibrium_guess.csv). These are initial guesses for the pre-fault and post-fault equilibria, respectively; each run saves the converged solutions as `data/<case>/pre_root.csv` and `post_root.csv`.
