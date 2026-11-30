# Figure 1: system and GFM model

![Pre-fault network and common GFM model](figures/system.png)

[Vector PDF](figures/system.pdf) · [Editable vector SVG](figures/system.svg) · [Drawing code](figures/system.py).

## Network view

The diagram shows the pre-fault network: all eleven lines, including L7, are connected. Each of the four GFMs is represented by a rectangular DC/AC converter icon. This icon identifies an inverter-based resource; it does not introduce DC-source or PWM dynamics into the averaged simulation model. Bus 6 remains the fixed infinite-bus/slack boundary.

The lightning marker is drawn on L7 immediately next to Bus 4, indicating a fault at its Bus 4 terminal. The present numerical implementation applies the consuming shunt at the Bus 4 node: this is a terminal (zero-distance) fault representation, with no added line segment or interior fault node. It is a location annotation, rather than a drawn circuit branch or a claim of lightning as the physical fault cause. There is no grounded fault branch or line-switch symbol. The actual contingency remains unchanged: the fault is applied at 1.00 s and removed at 1.15 s, when L7 (4–5) opens. The capacitor's ground symbol remains part of the pre-fault circuit.

Lightning fault annotations and rectangular DC/AC converter icons appear in [EPRI's GFM tutorial](https://restservice.epri.com/publicdownload/000000003002021722/0/Product) and [NERC-hosted inverter presentations](https://www.nerc.com/globalassets/who-we-are/standing-committees/rstc/irps/20260226_irps_presentations.pdf). The present drawing is generated from this repository's own layout and model.

## GFM callout

The dashed callout expands the lower GFM at Bus 2 into the common model used by all four units:

- Primary control uses Droop or VSM and the shared Q–V path to provide voltage and internal-angle references.
- Voltage control generates a dq current command; the circular limiter acts on that command before the current controller.
- The current controller's voltage command `v*_dq` drives the LCL filter. The averaged converter applies this command directly as the inverter-side filter voltage (no converter states, PWM or DC side), so it has no block of its own.
- The LCL filter injects its grid-side current `Ig` into the network, and the algebraic network solution returns the terminal-bus voltage `VT` (`voltage()` in [network_model.jl](../models/network_model.jl)): current out, voltage in.
- The internal angle defines the local dq frame. Measured signals are those used in `machine()` of [gfm_dynamics.jl](../models/gfm_dynamics.jl): the current controller uses `If` (error) and `VC` (feedforward); the voltage controller uses `VC` (error) and `Ig` (feedforward and virtual impedance, currently zero). Power calculation is the algebraic `P + jQ = VC conj(Ig)`; the power filters belong to the primary control.

The view groups PI integrators, feedforward terms, and coordinate transformations into functional blocks; it adds no simulated states. Measured quantities are uppercase, as in the manuscript; lowercase dq signals are commands in the local control frame. Exact equations are in [gfm_dynamics.jl](../models/gfm_dynamics.jl), with conventions and scope in the [model guide](model.md).

## Redraw

After installing the Python environment, run from the repository root:

```bash
python docs/figures/system.py
```

This explicitly updates `docs/figures/system.pdf`, `system.svg`, and `system.png`, without running Julia or modifying numerical reference data. Use `--output <dir>` for a separate preview. The figure is designed at approximately one IEEE column in width, with vector text in the PDF.

The manuscript uses a copy of the PDF as `figures/system.pdf`; keep that copy and its caption in sync when adopting a revised drawing.
