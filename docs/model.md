# Model specification

This page specifies the equations, parameters, network switching and initialization used by the current implementation. Read Sections 1–6 to define the physical/control model, and Section 7 to reproduce its initial conditions and numerical integration. The same equations serve the time-domain and Basin studies; their sampling and plotting choices belong to the study guides.

The numerical source of truth is [parameters.toml](../models/parameters.toml), together with [cases.csv](../studies/time_domain/cases.csv). The values below describe the checked-in reference configuration, including its **0.15 s fault duration**.

Contents: [conventions](#1-scope-and-conventions) · [network and fault](#2-network-load-and-fault) · [LCL filter](#3-inverter-electrical-model-and-power-feedback) · [primary control](#4-primary-control) · [inner control](#5-voltagecurrent-controllers-and-limiter) · [states and code](#6-states-and-implementation) · [initialization and solver](#7-initialization-and-numerical-reproduction) · [origin and drawing](#8-equation-origin-and-drawing)

## 1. Scope and conventions

- Four balanced, averaged GFMs connect to buses **1, 2, 3 and 7** through individual LCL filters. All four use the same primary-control configuration in each simulation. Bus 6 is an infinite bus; bus 5 has a constant-impedance load and a parallel capacitor.
- The model retains LCL-filter dynamics, voltage/current PI integrators, primary control and current-command saturation. Network lines are static series impedances. Switching harmonics, PWM delay, DC-side dynamics, PLL and additional protection logic are omitted.
- Time is in seconds. Electrical quantities use a common per-unit base; no physical kV/MVA base is specified. Active-power setpoints are operating commands, not inverter nameplate ratings.
- The nominal frequency is $f_0=60$ Hz and $\omega_0=2\pi f_0=376.99111843077515$ rad/s. Complex electrical variables are envelopes in a common synchronous frame rotating at $\omega_0$; the infinite-bus envelope is fixed at $U_6=1+j0$.
- Each inverter's internal angle $\delta$ is relative to that frame. Its per-unit frequency deviation $\nu$ satisfies $\dot\delta=\omega_0\nu$, with $\Delta f=f_0\nu$ and $\omega=\omega_0(1+\nu)$. Local dq coordinates obey $x_d+jx_q=x e^{-j\delta}$.
- Current $I_g$ is positive from the filter into the network, and power injection is positive for generation. Branch power at end $a$ is positive from bus $a$ into the branch; the two ends differ when there are losses.

## 2. Network, load and fault

<p align="center"><img src="figures/network.png" alt="Pre-fault eight-bus network" width="520"></p>

### 2.1 Line impedances

For each line, $Z_{ab}=R_{ab}+jX_{ab}$ in pu. The endpoint order below also defines the first-end power reported in compact power-flow figures.

| Line | Buses $a$–$b$ | $R$ / pu | $X$ / pu |
|---|---|---|---|
| L1 | 1–4 | 0.1209434790198695 | 0.4513672085462936 |
| L2 | 4–6 | 0.05140712362360391 | 0.1918539972342641 |
| L3 | 5–6 | 0.259303579454355 | 0.9677341331081263 |
| L4 | 3–5 | 0.11711269009163834 | 0.4370705096330626 |
| L5 | 2–3 | 0.13550735345681714 | 0.5057203279000357 |
| L6 | 2–5 | 0.1209434790198695 | 0.4513672085462936 |
| L7 | 4–5 | 0.1437883583902893 | 0.5366254590494824 |
| L8 | 2–8 | 0.11927144935600034 | 0.44512710888897156 |
| L9 | 2–7 | 0.04050376292684206 | 0.15116210114069928 |
| L10 | 7–8 | 0.1531473639659886 | 0.5715537433663126 |
| L11 | 5–8 | 0.02888605414090633 | 0.1078042216840478 |

There are no line shunt admittances or transformers. The line between buses 5 and 6 is **L3**, whereas the line opened on fault clearing is **L7 (4–5)**.

For an active line,

$$I_{ab}=\frac{U_a-U_b}{Z_{ab}},\qquad S_{ab}=U_a I_{ab}^*,\qquad P_{\rm loss,ab}=R_{ab}|I_{ab}|^2.$$

Here $^*$ on a complex quantity denotes conjugation. The setpoint superscript $\star$ used below has a different meaning.

### 2.2 Infinite bus and shunt elements

The infinite bus fixes $U_6=1\angle0$ pu and provides whatever current is required by the remaining network.

At bus 5, the combined shunt admittance is

$$Y_5=G+jB,\qquad G=2.268230115233306,\qquad B=1.0.$$

The conductance consumes $P_{\rm load}=G|U_5|^2$, and the capacitor supplies $Q_{\rm cap}=B|U_5|^2$. Thus the net bus-5 device injection is $-G|U_5|^2+jB|U_5|^2$. The load power changes with voltage; it is not a constant-power load.

### 2.3 Algebraic network solution

Each active line contributes $1/Z_{ab}$ to $Y_{aa},Y_{bb}$ and $-1/Z_{ab}$ to $Y_{ab},Y_{ba}$. Add $G+jB$ at bus 5 and, during the fault, $G_f$ at bus 4.

Let $n=(1,2,3,4,5,7,8)$ denote the non-slack buses and let $E$ place the four inverter currents, ordered $(1,2,3,7)$, into their bus rows. At every RHS evaluation,

$$Y_{nn}U_n+Y_{n6}U_6=E I_g,\qquad U_n=Y_{nn}^{-1}(E I_g-Y_{n6}U_6).$$

The implementation uses linear solves and precomputes this affine map for each network stage. The 14 real non-slack voltage variables are eliminated exactly, without introducing a voltage time constant. See [network_model.jl](../models/network_model.jl).

### 2.4 Fault and clearing

| Stage | Time / s | Fault shunt at bus 4 | L7 (4–5) |
|---|---|---|---|
| Pre-fault | $0\le t<1.00$ | Absent | Closed |
| Fault | $1.00\le t<1.15$ | $G_f=20$ pu, purely resistive | Closed |
| Post-fault | $t\ge1.15$ | Removed | Open |

The fault is described as occurring on L7 very close to bus 4. Numerically, it is a shunt at the bus-4 terminal; no finite line segment to the fault point is modeled. Clearing removes the shunt and opens the whole line simultaneously.

All differential states carry through both switching events continuously. Algebraic bus voltages and terminal powers can jump. Output contains both stage-sided values at switching times; the stage column distinguishes them.

## 3. Inverter electrical model and power feedback

### 3.1 LCL filter

Write $V_I$ for the commanded converter voltage, $I_f$ for converter-side current, $V_C$ for capacitor voltage, $I_g$ for grid-side current, and $U$ for the network terminal voltage. Each inverter obeys

$$\frac{L_f}{\omega_0}\dot I_f=V_I-V_C-(R_f+jL_f)I_f,$$

$$\frac{C}{\omega_0}\dot V_C=I_f-I_g-jCV_C,$$

$$\frac{L_g}{\omega_0}\dot I_g=V_C-cU-(R_g+jL_g)I_g.$$

The connection flag is $c=1$ for every inverter. The parameters named `Lf`, `Lg`, and `C` are normalized values used with the $\omega_0$ factors above, not inductances in henries or capacitances in farads. The $jL$ and $jC$ terms arise from the common nominal-frequency frame; they use $\omega_0$, not the varying internal frequency.

| Parameter | TOML key (prefix `vsrc₊`) | Value, all GFMs |
|---|---|---|
| $R_f$ | `Rf` | 0.0139 |
| $L_f$ | `Lf` | 0.0196 |
| $C$ | `C` | 0.1086 |
| $R_g$ | `Rg` | 0.01 |
| $L_g$ | `Lg` | 0.0209 |
| $\omega_0$ | `ω0` | 376.99111843077515 rad/s |
| $c$ | `filter₊connected` | 1 |

### 3.2 Power measurement points

The primary controllers use

$$P+jQ=V_C I_g^*.$$

The output calls these `Pcap_pu` and `Qcap_pu`: they are measured using **capacitor voltage and grid-side current**, not capacitor-element power. The terminal/network injection is separately

$$P_{\rm terminal}+jQ_{\rm terminal}=U I_g^*.$$

Consequently $P$ and $P_{\rm terminal}$ need not coincide, even at an equilibrium, because of the grid-side filter resistance and stored energy during transients. In a synchronous equilibrium with zero frequency deviation, the primary controller sets $P=P^\star$.

## 4. Primary control

### 4.1 Shared reactive-power/voltage loop

$$\tau_q\dot Q_f=Q-Q_f,\qquad V^\star=V_{\rm set}-K_q(Q_f-Q^\star).$$

All GFMs use $K_q=0.05$, $\tau_q=0.02$ s, $V_{\rm set}=1.0$ pu and the nominal frequency above. These are TOML keys `droop₊Kq`, `droop₊τ_q`, `droop₊Vset`, and `droop₊ω0`.

| GFM bus | $P^\star$ / pu (`droop₊Pset`) | $Q^\star$ / pu (`droop₊Qset`) |
|---|---|---|
| 1 | 0.5 | 0.16370094127236381 |
| 2 | 0.4 | 0.197690040391902 |
| 3 | 0.4 | 0.11248584940369824 |
| 7 | 0.4 | 0.05232080478579085 |

### 4.2 Droop

$$\tau_p\dot P_f=P-P_f,\qquad \nu=m_p(P^\star-P_f),\qquad \dot\delta=\omega_0\nu.$$

The filter is a dynamic state; the Droop branch does not integrate a separate frequency state.

### 4.3 VSM

$$2H\dot\nu=P^\star-P-\left(\frac1{m_p}+D_1\right)\nu-D_2(\nu-z),$$

$$\dot z=\omega_D(\nu-z),\qquad \dot\delta=\omega_0\nu.$$

The VSM uses instantaneous $P$ from Section 3.2, without a separate active-power measurement-filter state. The $z$ state forms a washout damping term $D_2(\nu-z)$, which vanishes at constant frequency deviation. $H$ is in seconds; $D_1,D_2$ scale pu frequency deviation to pu power and $\omega_D$ is in s$^{-1}$.

### 4.4 Primary-control parameters

Values come from [cases.csv](../studies/time_domain/cases.csv); each applies to all four GFMs.

| Control | $m_p$ | $\tau_p$ / s | $H$ / s | $D_1$ | $D_2$ | $\omega_D$ / s$^{-1}$ |
|---|---|---|---|---|---|---|
| Droop | 0.05 | 0.02 | — | — | — | — |
| Droop | 0.05 | 1.0 | — | — | — | — |
| VSM | 0.05 | — | 2.5 | 0 | 100 | 50 |

$m_p$ is pu frequency deviation per pu power; a slope in rad/s per pu power would be $\omega_0m_p$. With $D_1=D_2=0$, differentiating the Droop relation yields the same primary frequency equation as VSM when $2H=\tau_p/m_p$. The VSM configuration additionally includes washout damping. Although `load_config` computes $2Hm_p$ as a bookkeeping `taup` value for VSM, that value does not introduce a VSM power-filter state.

## 5. Voltage/current controllers and limiter

### 5.1 Voltage reference and PI controller

All vectors below have component order $(d,q)$ in the inverter's local frame. Define

$$W=\begin{bmatrix}0&1\\-1&0\end{bmatrix},\qquad
\boldsymbol v_{\rm ref}=\begin{bmatrix}V^\star-R_v I_{g,d}+X_v I_{g,q}\\-R_v I_{g,q}-X_v I_{g,d}\end{bmatrix}.$$

The voltage error, integral state and unlimited current command are

$$\boldsymbol e_V=\boldsymbol v_{\rm ref}-\boldsymbol v_C,\qquad \dot{\boldsymbol\gamma}_V=\boldsymbol e_V,$$

$$\boldsymbol r_I=-F_{V,c}CW\boldsymbol v_C+K_{P,V}\boldsymbol e_V+K_{I,V}\boldsymbol\gamma_V+F_V\boldsymbol i_g.$$

### 5.2 Circular current-command limiter

$$\alpha=\min\left(1,\frac{I_{\max}}{\sqrt{r_{I,d}^2+r_{I,q}^2+\epsilon}}\right),\qquad
\boldsymbol i_f^\star=\alpha\boldsymbol r_I,$$

where $I_{\max}=1.2$ pu and $\epsilon=10^{-6}$ (`network.command_norm_regularizer`). Both components receive the same scale factor, preserving the command direction.

The limit acts on the **converter-side current reference**. It is not a hard clamp on the actual $I_f$ or $I_g$; actual transient current may exceed 1.2 pu. Neither PI loop includes anti-windup, so voltage PI integrators continue integrating voltage error during saturation.

### 5.3 Current PI controller and voltage command

$$\boldsymbol e_I=\boldsymbol i_f^\star-\boldsymbol i_f,\qquad \dot{\boldsymbol\gamma}_I=\boldsymbol e_I,$$

$$\boldsymbol v_I=-F_{I,c}L_fW\boldsymbol i_f+K_{P,I}\boldsymbol e_I+K_{I,I}\boldsymbol\gamma_I+F_I\boldsymbol v_C.$$

Finally $V_I=(v_{I,d}+jv_{I,q})e^{j\delta}$ directly drives the filter equations. There is no additional modulation or converter-voltage saturation.

### 5.4 Common controller parameters

| Symbol | TOML key (prefix `vsrc₊`) | Value, all GFMs |
|---|---|---|
| $K_{P,V}$ | `VC_KP` | 1.4476 |
| $K_{I,V}$ | `VC_KI` | 0.0273 |
| $F_V$ | `VC_F` | 1 |
| $F_{V,c}$ | `VC_Fcoupl` | 1 |
| $K_{P,I}$ | `CC1_KP` | 0.9817 |
| $K_{I,I}$ | `CC1_KI` | 0.0018 |
| $F_I$ | `CC1_F` | 1 |
| $F_{I,c}$ | `CC1_Fcoupl` | 1 |
| $I_{\max}$ | `I_max` | 1.2 pu |
| $R_v$ | `R_virt` | 0 |
| $X_v$ | `X_virt` | 0 |

$\boldsymbol\gamma_V$ integrates pu voltage error over seconds; $\boldsymbol\gamma_I$ integrates pu current error over seconds. Thus the integral gains multiply these unscaled integral states; no implicit division by $\omega_0$ is applied to the PI equations. All signs and gains above follow [gfm_dynamics.jl](../models/gfm_dynamics.jl).

## 6. States and implementation

### 6.1 State vector

Each GFM has the following 13 real states, with blocks ordered by buses $(1,2,3,7)$:

| Offset within block | State |
|---|---|
| 1, 2 | $\gamma_{I,q},\gamma_{I,d}$ |
| 3, 4 | $\operatorname{Im}I_g,\operatorname{Re}I_g$ |
| 5, 6 | $\operatorname{Im}V_C,\operatorname{Re}V_C$ |
| 7, 8 | $\operatorname{Im}I_f,\operatorname{Re}I_f$ |
| 9, 10 | $\gamma_{V,q},\gamma_{V,d}$ |
| 11 | $Q_f$ |
| 12 | $P_f$ (Droop) or $\nu$ (VSM) |
| 13 | $\delta$ |

Droop has **52 differential states**. VSM appends four washout states $z_{1,2,3,7}$ at indices 53–56, giving **56 differential states**. The network adds no differential states.

The CSV initial guesses retain a historical 66-entry representation that includes algebraic voltages. `legacy_to_native` selects the differential states and, for VSM, converts the old $P_f$ slot to $\nu=m_p(P^\star-P_f)$ and appends $z=0$. Conversely, the VSM legacy export uses $P^\star-\nu/m_p$ as an auxiliary slot, not an actual filtered-power state. Native equilibrium files `pre_root.csv` and `post_root.csv` use the 52/56-state ordering above.

### 6.2 Source responsibilities

| File | Responsibility |
|---|---|
| [model.jl](../models/model.jl) | Parameter loading, types, bus/state ordering; includes the equation files |
| [network_model.jl](../models/network_model.jl) | Stage admittances and algebraic voltage elimination |
| [gfm_dynamics.jl](../models/gfm_dynamics.jl) | Primary control, PI loops, limiter and filter ODEs |
| [equilibria.jl](../models/equilibria.jl) | State conversion, measurements, equilibrium and Jacobian calculations |
| [simulation.jl](../models/simulation.jl) | Shared ODE solver entry; loading it starts no simulation |
| [time_domain/run.jl](../studies/time_domain/run.jl) | Simulation initialization, switching schedule and result export |
| [basin/run.jl](../studies/basin/run.jl) | Initial-state section, trajectories and Basin-specific classification |
| [studies/io.jl](../studies/io.jl) | CSV and run-record utilities |

## 7. Initialization and numerical reproduction

### 7.1 Equilibria and initial condition

The time-domain study starts at a **pre-fault stable equilibrium**, not at a flat voltage guess. It also calculates a stable equilibrium of the post-fault topology as a reference target; the trajectory is never reset to that target.

The supplied [pre-fault](../models/prefault_equilibrium_guess.csv) and [post-fault](../models/postfault_equilibrium_guess.csv) guess files select the solution branches. They are Newton initial guesses, not model parameters or final solutions. The solver finds $F_s(y)=0$ using a central finite-difference Jacobian with perturbation $10^{-6}\max(1,|y_j|)$, at most 60 Newton iterations, and backtracking factors $2^{-k}$ for $k=0,\ldots,16$. It stops when $\|F_s\|_\infty<10^{-9}$.

The study requires both equilibrium residuals to be below $10^{-8}$ and all eigenvalues of the reduced ODE Jacobian to have negative real part. It also checks that pre-fault $|U_5|\ge0.98$ pu. The computed roots and residual/stability summaries are saved in each simulation's `data/` directory. Post-fault equilibrium existence does not imply that the fault-cleared trajectory lies in its basin of attraction.

### 7.2 Integration settings

Integration uses `Rodas5P` from OrdinaryDiffEq, separately for each network stage, carrying the final state into the next stage.

| Setting | Default | `--strict` |
|---|---|---|
| Relative tolerance | $10^{-9}$ | $10^{-10}$ |
| Absolute tolerance | $10^{-11}$ | $10^{-12}$ |
| Maximum internal step / s | 0.005 | 0.0025 |
| Maximum iterations per stage | 100000000 | 100000000 |

Saved output intervals are 0.01 s before the fault, 0.0005 s during it, and 0.02 s afterward. These are output intervals, not fixed integration steps. Stage endpoints are always included. The reference simulation table specifies a 1000 s **post-clearing** horizon; `--horizon` can shorten it for exploration without changing model equations or the fault duration.

For environment installation and commands, see the [root README](../README.md), the [time-domain guide](../studies/time_domain/README.md) and the [Basin guide](../studies/basin/README.md). Basin sampling, recovery/running classifications and data availability are described in the Basin guide; they are analysis choices, not additional physical-model equations.

## 8. Equation origin and drawing

### 8.1 PowerDynamics-derived components

The LCL filter, dq transformations, PI-controller equations and DroopOuter-derived parts originate from PowerDynamics.jl **4.4.0**, registered source tree `b2c2d56c664c475b4dbb19280b8420c5b0d68f30`, with a recorded 60 Hz adaptation. The current shared electrical/PI path and the distinct Droop/VSM outer branches are explicitly specified above; this statement does not claim that the complete model is identical to a single publication.

The complete upstream copyright/license notices remain in [licenses/PowerDynamics.txt](licenses/PowerDynamics.txt), and the derived source retains its notice. That license notice does not assign a license to the repository as a whole. Earlier migration audits remain in Git history at tag `before-study-cleanup-2026-12-01`.

### 8.2 System drawing

The network-only [PDF](figures/network.pdf), [SVG](figures/network.svg) and [PNG](figures/network.png) are used in Section 2. Redraw from the repository root with:

```bash
python docs/figures/system.py --network-only
```

This replaces the three network-only drawing formats without running a simulation. The combined network/control drawing in the root README is generated by the same command without `--network-only`. Use `--output DIR` for a separate preview. The script checks the drawn branch topology against `models/parameters.toml`; the equations and parameter tables above specify the numerical model beyond that schematic.
