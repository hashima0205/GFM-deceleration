# Reproduction

Start with [Environment setup](../README.md#environment-setup). The two study guides contain their settings, entry points, numerical data, figures and limitations:

- [Time-domain study](../studies/time_domain/README.md): A/B/C and the paper's power-flow pair.
- [Basin study](../studies/basin/README.md): VSM section, two fault durations, and the currently missing 376-point archive.

Run `julia +1.12.5 --project=. models/check.jl` to check representative RHS/network-voltage fixtures and per-machine classifications over all saved 1000 s A/B/C observations. Tolerances allow floating-point roundoff across platforms. The numerical circuit and controller equations are retained during study reorganization; study output records retain the calculation parameters and numerical options.
