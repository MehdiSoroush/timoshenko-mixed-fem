# Timoshenko Mixed FEM v0.4.1 — Numerical robustness and reproducibility

**Mehdi Soroush**

Version 0.4.1 strengthens the existing static and transient mixed Timoshenko beam research implementation without changing its element matrices or time-integration equations.

## Changes

- Finite physical inputs, consistent integer mesh and mode counts, validated time grids and stress-recovery data.
- Deterministically normalized mixed modal eigenvectors and explicit mixed, conventional and continuum first-frequency comparisons.
- Repository-relative output paths and clarified residual and dynamic shear-recovery metadata.
- Complete numerical output regeneration against the original published inventory and an original-source control.
- Formal academic documentation and a synchronized PDF technical report.

## Verification

The integrated numerical qualification executed 120 regression cases and reproduced all 21 committed output files byte-for-byte in [run 47792938732](https://github.com/MehdiSoroush/timoshenko-mixed-fem/actions/runs/47792938732). The comparison rules and preceding qualification runs are documented in the [integrated verification record](INTEGRATED_VERIFICATION.md).

## Scope

Verification addresses the specified static, first-mode and selected short-time transient benchmarks. Historical Abaqus numerical datasets, full original MATLAB reproduction, broadband dynamic accuracy and dynamic physical shear recovery including rotary inertia remain outside the established verification scope. No experimental data or strength qualification are introduced.
