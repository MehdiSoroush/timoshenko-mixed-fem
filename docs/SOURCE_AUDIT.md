# Historical model correspondence and numerical reconstruction

**Historical reference:** A 2017 graduate-level FEM coursework report (64 PDF pages). The page references identify locations in the historical report.

## Archival source correspondence

| Feature | Source location (PDF page, 1-indexed) | Status |
| --- | --- | --- |
| Mechanical problem: 2 m beam, left-half distributed load, central point load, support schematic | 9-10 | Configuration adopted |
| Material data and cross-section | 10, 32, 38 | Data adopted |
| Mixed beam formulation (`w` + bending moment `M`) | 17-27 | Formulation reviewed; not independently audited in full |
| Local 4x4 static stiffness matrix | 38 | **Corrected:** printed static listing has `-a` in final diagonal, inconsistent with PDF p.33 dynamic `+a`. The corrected `+a` converges and agrees with independent FEM; see independent verification |
| Static force assembly, constraints, linear solve | 39-40 | Sparse assembly, consistent loads and boundary elimination implemented |
| Dynamic mass and time integrator | 33-37 | Implemented; checked against a continuum bending frequency and an independent FE transient response; historical Abaqus datasets unavailable |
| Abaqus comparisons and convergence figures | 42-63 | Historical reported results only; original numeric data unavailable |

## Numerical implementation choices

1. The section width and element coefficient use distinct identifiers. The historical listing (p. 38) defines `B=0.03`, uses `b` in the section properties, and later defines `b` as a stiffness coefficient.
2. Sparse assembly and solution replace the explicit matrix inverse in the historical listing (p. 40).
3. The fixed–pinned mixed constraints are `w(0)=0`, `w(L)=0`, and `M(L)=0`.
4. Off-node concentrated forces are distributed by linear shape functions, extending the historical odd-node midpoint configuration.
5. Distributed forces are integrated over the loaded subsegments of elements.
6. The nonsymmetric mixed formulation is retained. The final static stiffness diagonal uses `+a`, consistent with the dynamic listing and the independent static comparison. The `-a` variant exhibits mesh-dependent predictions over the investigated sequence. The displacement–rotation formulation serves as a separate reference (see [independent verification](INDEPENDENT_VERIFICATION.md)).

## Analytical and numerical benchmarks

- **Analytical, independent:** Standard simply supported Timoshenko beam under
  a *full-length* uniform distributed load. The exact midspan deflection is
  `5 q L^4 / (384 EI) + q L^2/(8 k_s G A)`.
- **Analytical, independent:** Standard simply supported Timoshenko beam
  under a *central concentrated force*. Exact midspan deflection is
  `Q L^3/(48 EI) + Q L/(4 k_s G A)`.
- **Source study, numeric only:** Mesh refinement of the fixed-pinned beam
  subject to uniform `q=4800 N/m` on the left half and `Q=3000 N` at midspan.

These closed-form benchmarks verify the static implementation in special cases. Additional frequency and transient comparisons with an independently formulated physical FEM model are reported in [independent verification](INDEPENDENT_VERIFICATION.md). The historical Abaqus datasets are unavailable, and their exact reproduction has not been established.

## Archived static-deflection comparison

The original plot (PDF p. 42, printed figure 4-1) appears to have a peak
near 0.019 m, while the parameters and static matrix/BCs as transcribed
from PDF pp. 38-40 give a peak near 0.00966 m at 101 nodes.
The documented computational parameters do not reproduce the archived peak. Possible explanations include unrecorded runtime settings, a different load specification, or an error in the plotted data or description.

## Verification scope

The mixed dynamic mass matrix and historical time-integration recurrence have been implemented. The static and selected dynamic responses have been compared with analytical or independent FEM references. Stress recovery has been audited with separate definitions of outer-fiber and historical quarter-thickness normal stress.

The available numerical evidence covers the specified static, first-mode, and selected transient benchmarks. It does not establish equivalence with the unavailable archival Abaqus data or encompass all vibration modes and loading histories.

## Research provenance

The 2026 Python implementation reconstructs the documented 2017 MATLAB model. The numerical tests, datasets and figures originate from the Python implementation; no experimental measurements are included.

