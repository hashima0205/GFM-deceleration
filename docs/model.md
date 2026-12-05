# Model specification

This page specifies the equations, parameters, network switching and initialization used by the current implementation. Read Sections 1–6 to define the physical/control model, and Section 7 to reproduce its initial conditions and numerical integration. The same equations serve the time-domain and Basin studies; their sampling and plotting choices belong to the study guides.

The numerical source of truth is [parameters.toml](../models/parameters.toml), together with [cases.csv](../studies/time_domain/cases.csv). The values below describe the checked-in reference configuration, including its **0.10 s fault duration**.

Contents: [conventions](#1-scope-and-conventions) · [network and fault](#2-network-load-and-fault) · [LCL filter](#3-inverter-electrical-model-and-power-feedback) · [primary control](#4-primary-control) · [inner control](#5-voltagecurrent-controllers-and-limiter) · [states and code](#6-states-and-implementation) · [initialization and solver](#7-initialization-and-numerical-reproduction) · [origin and drawing](#8-equation-origin-and-drawing)

## 1. Overview

The network is adapted from the IEEE 14-bus system. The present model uses an eight-bus network, with modified sources, load and grid-connection strengths.

<p align="center"><img src="figures/network.png" alt="Pre-fault eight-bus network" width="520"></p>

The fault is described as occurring on L7 very close to bus 4. Numerically, it is a shunt at the bus-4 terminal.
Clearing removes the shunt and opens the whole line simultaneously.

| Stage      | Time / s           | Fault shunt at bus 4            | L7 (4–5) |
| ---------- | ------------------ | ------------------------------- | --------- |
| Pre-fault  | $0\le t<1.00$    | Absent                          | Closed    |
| Fault      | $1.00\le t<1.10$ | $G_f=20$ pu, purely resistive | Closed    |
| Post-fault | $t\ge1.10$       | Removed                         | Open      |



## 2. Network, load and fault

Bus voltages are obtained from the algebraic network equations at each evaluation; lines add no dynamic states. See [network_model.jl](../models/network_model.jl).

All lines have a common **impedance angle of $75^\circ$**. Their series-admittance magnitudes $y_{ab}=1/|Z_{ab}|$ are listed below.

| Line | Buses $a$–$b$ | Series-admittance magnitude $y_{ab}$ / pu |
| ---- | ------------------ | ------------------------------------------- |
| L1   | 1–4               | 2.14                                        |
| L2   | 4–6               | 5.03                                        |
| L3   | 5–6               | 1.19                                        |
| L4   | 3–5               | 2.21                                        |
| L5   | 2–3               | 1.91                                        |
| L6   | 2–5               | 2.14                                        |
| L7   | 4–5               | 1.80                                        |
| L8   | 2–8               | 2.17                                        |
| L9   | 2–7               | 6.39                                        |
| L10  | 7–8               | 1.69                                        |
| L11  | 5–8               | 8.96                                        |

L2 and L3 use adjusted admittance magnitudes; the other magnitudes retain the values from Table I of the reference. Exact resistance/reactance pairs used by the solver are stored in [parameters.toml](../models/parameters.toml). There are no line shunt admittances or transformers. L7 (4–5) opens at fault clearing.

- **Infinite bus (bus 6):** $U_6=1\angle0$ pu at 60 Hz.
- **Load and capacitor (bus 5):** shunt admittance $G+jB$, with $G=2.605$ pu and $B=1.00$ pu. The load consumes $G|U_5|^2$ pu of active power, and the capacitor supplies $B|U_5|^2$ pu of reactive power.

All differential states carry through both switching events continuously. Algebraic bus voltages and terminal powers can jump. Output contains both stage-sided values at switching times; the stage column distinguishes them.

## 3. Inverter electrical model and power feedback

### 3.1 LCL filter

Write $V_I$ for the commanded converter voltage, $I_f$ for converter-side current, $V_C$ for capacitor voltage, $I_g$ for grid-side current, and $U$ for the network terminal voltage. Each inverter obeys

$$
\frac{L_f}{\omega_0}\dot I_f=V_I-V_C-(R_f+jL_f)I_f,
$$

$$
\frac{C}{\omega_0}\dot V_C=I_f-I_g-jCV_C,
$$

$$
\frac{L_g}{\omega_0}\dot I_g=V_C-cU-(R_g+jL_g)I_g.
$$

The connection flag is $c=1$ for every inverter. The parameters named `Lf`, `Lg`, and `C` are normalized values used with the $\omega_0$ factors above, not inductances in henries or capacitances in farads. The $jL$ and $jC$ terms arise from the common nominal-frequency frame; they use $\omega_0$, not the varying internal frequency.

| Parameter    | TOML key (prefix `vsrc₊`) | Value, all GFMs          |
| ------------ | ---------------------------- | ------------------------ |
| $R_f$      | `Rf`                       | 0.0139                   |
| $L_f$      | `Lf`                       | 0.0196                   |
| $C$        | `C`                        | 0.1086                   |
| $R_g$      | `Rg`                       | 0.01                     |
| $L_g$      | `Lg`                       | 0.0209                   |
| $\omega_0$ | `ω0`                      | 376.99111843077515 rad/s |
| $c$        | `filter₊connected`        | 1                        |

### 3.2 Power measurement points

The primary controllers use

$$
P+jQ=V_C I_g^*.
$$

The output calls these `Pcap_pu` and `Qcap_pu`: they are measured using **capacitor voltage and grid-side current**, not capacitor-element power. The terminal/network injection is separately

$$
P_{\rm terminal}+jQ_{\rm terminal}=U I_g^*.
$$

Consequently $P$ and $P_{\rm terminal}$ need not coincide, even at an equilibrium, because of the grid-side filter resistance and stored energy during transients. In a synchronous equilibrium with zero frequency deviation, the primary controller sets $P=P^\star$.

## 4. Primary control

### 4.1 Shared reactive-power/voltage loop

$$
\tau_q\dot Q_f=Q-Q_f,\qquad V^\star=V_{\rm set}-K_q(Q_f-Q^\star).
$$

All GFMs use $K_q=0.05$, $\tau_q=0.02$ s, $V_{\rm set}=1.0$ pu and the nominal frequency above. These are TOML keys `droop₊Kq`, `droop₊τ_q`, `droop₊Vset`, and `droop₊ω0`.

| GFM bus | $P^\star$ / pu (`droop₊Pset`) | $Q^\star$ / pu (`droop₊Qset`) |
| ------- | ---------------------------------- | ---------------------------------- |
| 1       | 0.5                                | 0.16370094127236381                |
| 2       | 0.4                                | 0.197690040391902                  |
| 3       | 0.4                                | 0.11248584940369824                |
| 7       | 0.4                                | 0.05232080478579085                |

### 4.2 Droop

$$
\tau_p\dot P_f=P-P_f,\qquad \nu=m_p(P^\star-P_f),\qquad \dot\delta=\omega_0\nu.
$$

The filter is a dynamic state; the Droop branch does not integrate a separate frequency state.

### 4.3 VSM

$$
2H\dot\nu=P^\star-P-\left(\frac1{m_p}+D_1\right)\nu-D_2(\nu-z),
$$

$$
\dot z=\omega_D(\nu-z),\qquad \dot\delta=\omega_0\nu.
$$

The VSM uses instantaneous $P$ from Section 3.2, without a separate active-power measurement-filter state. The $z$ state forms a washout damping term $D_2(\nu-z)$, which vanishes at constant frequency deviation. $H$ is in seconds; $D_1,D_2$ scale pu frequency deviation to pu power and $\omega_D$ is in s$^{-1}$.

### 4.4 Primary-control parameters

Values come from [cases.csv](../studies/time_domain/cases.csv); each applies to all four GFMs.

| Control | $m_p$ | $\tau_p$ / s | $H$ / s | $D_1$ | $D_2$ | $\omega_D$ / s$^{-1}$ |
| ------- | ------- | -------------- | --------- | ------- | ------- | ------------------------- |
| Droop   | 0.05    | 0.02           | —        | —      | —      | —                        |
| Droop   | 0.05    | 1.0            | —        | —      | —      | —                        |
| VSM     | 0.05    | —             | 2.5       | 0       | 100     | 50                        |

$m_p$ is pu frequency deviation per pu power; a slope in rad/s per pu power would be $\omega_0m_p$. With $D_1=D_2=0$, differentiating the Droop relation yields the same primary frequency equation as VSM when $2H=\tau_p/m_p$. The VSM configuration additionally includes washout damping. Although `load_config` computes $2Hm_p$ as a bookkeeping `taup` value for VSM, that value does not introduce a VSM power-filter state.

## 5. Voltage/current controllers and limiter

### 5.1 Voltage reference and PI controller

All vectors below have component order $(d,q)$ in the inverter's local frame. Define

$$
W=\begin{bmatrix}0&1\\-1&0\end{bmatrix},\qquad
\boldsymbol v_{\rm ref}=\begin{bmatrix}V^\star-R_v I_{g,d}+X_v I_{g,q}\\-R_v I_{g,q}-X_v I_{g,d}\end{bmatrix}.
$$

The voltage error, integral state and unlimited current command are

$$
\boldsymbol e_V=\boldsymbol v_{\rm ref}-\boldsymbol v_C,\qquad \dot{\boldsymbol\gamma}_V=\boldsymbol e_V,
$$

$$
\boldsymbol r_I=-F_{V,c}CW\boldsymbol v_C+K_{P,V}\boldsymbol e_V+K_{I,V}\boldsymbol\gamma_V+F_V\boldsymbol i_g.
$$

### 5.2 Circular current-command limiter

$$
\alpha=\min\left(1,\frac{I_{\max}}{\sqrt{r_{I,d}^2+r_{I,q}^2+\epsilon}}\right),\qquad
\boldsymbol i_f^\star=\alpha\boldsymbol r_I,
$$

where $I_{\max}=1.2$ pu and $\epsilon=10^{-6}$ (`network.command_norm_regularizer`). Both components receive the same scale factor, preserving the command direction.

The limit acts on the **converter-side current reference**. It is not a hard clamp on the actual $I_f$ or $I_g$; actual transient current may exceed 1.2 pu. Neither PI loop includes anti-windup, so voltage PI integrators continue integrating voltage error during saturation.

### 5.3 Current PI controller and voltage command

$$
\boldsymbol e_I=\boldsymbol i_f^\star-\boldsymbol i_f,\qquad \dot{\boldsymbol\gamma}_I=\boldsymbol e_I,
$$

$$
\boldsymbol v_I=-F_{I,c}L_fW\boldsymbol i_f+K_{P,I}\boldsymbol e_I+K_{I,I}\boldsymbol\gamma_I+F_I\boldsymbol v_C.
$$

Finally $V_I=(v_{I,d}+jv_{I,q})e^{j\delta}$ directly drives the filter equations. There is no additional modulation or converter-voltage saturation.

### 5.4 Common controller parameters

| Symbol       | TOML key (prefix `vsrc₊`) | Value, all GFMs |
| ------------ | ---------------------------- | --------------- |
| $K_{P,V}$  | `VC_KP`                    | 1.4476          |
| $K_{I,V}$  | `VC_KI`                    | 0.0273          |
| $F_V$      | `VC_F`                     | 1               |
| $F_{V,c}$  | `VC_Fcoupl`                | 1               |
| $K_{P,I}$  | `CC1_KP`                   | 0.9817          |
| $K_{I,I}$  | `CC1_KI`                   | 0.0018          |
| $F_I$      | `CC1_F`                    | 1               |
| $F_{I,c}$  | `CC1_Fcoupl`               | 1               |
| $I_{\max}$ | `I_max`                    | 1.2 pu          |
| $R_v$      | `R_virt`                   | 0               |
| $X_v$      | `X_virt`                   | 0               |

$\boldsymbol\gamma_V$ integrates pu voltage error over seconds; $\boldsymbol\gamma_I$ integrates pu current error over seconds. Thus the integral gains multiply these unscaled integral states; no implicit division by $\omega_0$ is applied to the PI equations. All signs and gains above follow [gfm_dynamics.jl](../models/gfm_dynamics.jl).

## 6. States and implementation

### 6.1 State vector

Each GFM has the following 13 real states, with blocks ordered by buses $(1,2,3,7)$:

| Offset within block | State                                         |
| ------------------- | --------------------------------------------- |
| 1, 2                | $\gamma_{I,q},\gamma_{I,d}$                 |
| 3, 4                | $\operatorname{Im}I_g,\operatorname{Re}I_g$ |
| 5, 6                | $\operatorname{Im}V_C,\operatorname{Re}V_C$ |
| 7, 8                | $\operatorname{Im}I_f,\operatorname{Re}I_f$ |
| 9, 10               | $\gamma_{V,q},\gamma_{V,d}$                 |
| 11                  | $Q_f$                                       |
| 12                  | $P_f$ (Droop) or $\nu$ (VSM)              |
| 13                  | $\delta$                                    |

Droop has **52 differential states**. VSM appends four washout states $z_{1,2,3,7}$ at indices 53–56, giving **56 differential states**. The network adds no differential states.

The CSV initial guesses retain a historical 66-entry representation that includes algebraic voltages. `legacy_to_native` selects the differential states and, for VSM, converts the old $P_f$ slot to $\nu=m_p(P^\star-P_f)$ and appends $z=0$. Conversely, the VSM legacy export uses $P^\star-\nu/m_p$ as an auxiliary slot, not an actual filtered-power state. Native equilibrium files `pre_root.csv` and `post_root.csv` use the 52/56-state ordering above.

### 6.2 Source responsibilities

| File                                               | Responsibility                                                            |
| -------------------------------------------------- | ------------------------------------------------------------------------- |
| [model.jl](../models/model.jl)                      | Parameter loading, types, bus/state ordering; includes the equation files |
| [network_model.jl](../models/network_model.jl)      | Stage admittances and algebraic voltage elimination                       |
| [gfm_dynamics.jl](../models/gfm_dynamics.jl)        | Primary control, PI loops, limiter and filter ODEs                        |
| [equilibria.jl](../models/equilibria.jl)            | State conversion, measurements, equilibrium and Jacobian calculations     |
| [simulation.jl](../models/simulation.jl)            | Shared ODE solver entry; loading it starts no simulation                  |
| [time_domain/compute_time_domain.jl](../studies/time_domain/compute_time_domain.jl) | Simulation initialization, switching schedule and result export           |
| [basin/compute_basin.jl](../studies/basin/compute_basin.jl)             | Initial-state section, trajectories and Basin-specific classification     |
| [studies/study_io.jl](../studies/study_io.jl)                   | CSV and run-record utilities                                              |

## 7. Initialization and numerical reproduction

### 7.1 Equilibria and initial condition

The time-domain study starts at a **pre-fault stable equilibrium**, not at a flat voltage guess. It also calculates a stable equilibrium of the post-fault topology as a reference target; the trajectory is never reset to that target.

The supplied [pre-fault](../models/prefault_equilibrium_guess.csv) and [post-fault](../models/postfault_equilibrium_guess.csv) guess files select the solution branches. They are Newton initial guesses, not model parameters or final solutions. The solver finds $F_s(y)=0$ using a central finite-difference Jacobian with perturbation $10^{-6}\max(1,|y_j|)$, at most 60 Newton iterations, and backtracking factors $2^{-k}$ for $k=0,\ldots,16$. It stops when $\|F_s\|_\infty<10^{-9}$.

The study requires both equilibrium residuals to be below $10^{-8}$ and all eigenvalues of the reduced ODE Jacobian to have negative real part. It also checks that pre-fault $|U_5|\ge0.97$ pu. The computed roots and residual/stability summaries are saved in each simulation's `data/` directory. Post-fault equilibrium existence does not imply that the fault-cleared trajectory lies in its basin of attraction.

### 7.2 Integration settings

Integration uses `Rodas5P` from OrdinaryDiffEq, separately for each network stage, carrying the final state into the next stage.

| Setting                      | Default      | `--strict` |
| ---------------------------- | ------------ | ------------ |
| Relative tolerance           | $10^{-9}$  | $10^{-10}$ |
| Absolute tolerance           | $10^{-11}$ | $10^{-12}$ |
| Maximum internal step / s    | 0.005        | 0.0025       |
| Maximum iterations per stage | 100000000    | 100000000    |

Saved output intervals are 0.01 s before the fault, 0.0005 s during it, and 0.02 s afterward. These are output intervals, not fixed integration steps. Stage endpoints are always included. The reference simulation table specifies a 1000 s **post-clearing** horizon; `--horizon` can shorten it for exploration without changing model equations or the fault duration.

For environment installation and commands, see the [root README](../README.md), the [time-domain guide](../studies/time_domain/README.md) and the [Basin guide](../studies/basin/README.md). Basin sampling, recovery/running classifications and data availability are described in the Basin guide; they are analysis choices, not additional physical-model equations.

## 8. Equation origin and drawing

### 8.1 PowerDynamics-derived components

The LCL filter, dq transformations, PI-controller equations and DroopOuter-derived parts originate from PowerDynamics.jl **4.4.0**, registered source tree `b2c2d56c664c475b4dbb19280b8420c5b0d68f30`, with a recorded 60 Hz adaptation. The current shared electrical/PI path and the distinct Droop/VSM outer branches are explicitly specified above; this statement does not claim that the complete model is identical to a single publication.

The complete upstream copyright/license notices remain in [licenses/PowerDynamics.txt](licenses/PowerDynamics.txt), and the derived source retains its notice. That license notice does not assign a license to the repository as a whole. Earlier migration audits remain in Git history at tag `before-study-cleanup-2026-12-01`.

### 8.2 System drawing

The network-only [PDF](figures/network.pdf), [SVG](figures/network.svg) and [PNG](figures/network.png) are used in Section 1. Redraw from the repository root with:

```bash
python docs/figures/system.py --network-only
```

This replaces the three network-only drawing formats without running a simulation. The combined network/control drawing in the root README is generated by the same command without `--network-only`. It includes pre-fault active-power flows from the saved VSM equilibrium and its recorded parameters (`studies/time_domain/data/vsm/pre_root.csv` and the run record); line identifiers L1–L11 are separate from the $P_{i,j}$ labels, which report power at the pre-fault sending bus $i$, with arrows showing that direction. Bus labels show only bus numbers; voltage magnitudes and phase angles are omitted. Use `--output DIR` for a separate preview. The script checks the drawn branch topology against `models/parameters.toml`; the equations and parameter tables above specify the numerical model beyond that schematic.
