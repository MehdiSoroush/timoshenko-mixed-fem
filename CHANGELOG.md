# Changelog

## 0.4.1 — December 2026 (Numerical robustness and reproducibility)

- Validated finite beam properties, element lengths, node counts, loads, time grids, frequency inputs and stress data.
- Added deterministic modal normalization and explicit 41-node mixed/continuum/reference frequency exports.
- Qualified all 21 result files through original-source control and integrated regeneration; added field-specific comparison tests and a pinned environment.
- Revised scientific documentation, stress and residual interpretation, and the synchronized technical report.
- Retained the original element matrices and time-integration formulas. Historical Abaqus data and full broadband dynamic verification remain outstanding.

## 0.4.0 — November 2026 (Technical documentation and reproducibility)

- Added a technical research report (Markdown and PDF), with mathematical methods, verification tables and figures, and provenance.
- Standardized public-facing descriptions of the 2017 coursework and November 2026 Python reconstruction.
- Added CITATION.cff, MIT license, and reproducibility documentation.
- Re-ran all 30 numerical tests; no numerical solver changes in this release.



## 0.3.0 — November 2026 (Independent verification)

- Added a physically independent, selectively integrated displacement–rotation
  Timoshenko finite element static and dynamic reference solver.
- Added an exact simply supported Timoshenko first-frequency benchmark with
  rotary inertia.
- Added static and dynamic independent comparisons and reproducible CSV/plots.
- Added stress recovery with clearly differentiated outer-fiber, historical,
  section-average, maximum rectangular, and effective Timoshenko definitions.
- Audited the contradictory printed static `-a` and dynamic `+a` coefficients.
- Expanded source transparency, mathematical formulation, and numerical verification documentation.
- Expanded automated numerical tests from 22 to 30.

## 0.2.0 — November 2026 (Dynamic implementation)

- Source-derived mixed mass matrix and historical three-level time integrator.
- Newmark comparison; dynamic load profiles; modal numerical checks.

## 0.1.0 — November 2026 (Static implementation)

- Reconstructed static mixed FEM and analytical beam benchmarks.
