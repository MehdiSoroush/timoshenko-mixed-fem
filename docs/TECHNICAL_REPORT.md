---
title: 'Mixed Finite Element Analysis of Timoshenko Beams'
subtitle: 'Static and transient response, numerical implementation, and independent verification'
author: 'Mehdi Soroush'
date: 'Research study: 2017 | Python reconstruction: November 2026 | Revision 0.4.1: December 2026'
lang: en
---

# Abstract

This technical report presents a reproducible mixed finite element (FEM) implementation for the static and transient analysis of Timoshenko beams. The starting point was a graduate computational-mechanics project completed in **2017**, based on transverse deflection and bending moment as independent field variables. In **2026**, the computational model was reconstructed in Python and assessed against analytical benchmarks and an independently formulated numerical reference. The study addresses a 2 m fixed–pinned beam with a 3000 N midpoint concentrated load and a 4800 N/m distributed load over its left half, with three temporal distributed-loading profiles. The reconstructed solver contains the source-derived, non-symmetric mixed stiffness and mass matrices, consistent force assembly, two transient integration schemes, and stress recovery. A separate displacement–rotation Timoshenko finite element solver was implemented as an independent comparator. In a static fixed–pinned benchmark with 129 nodes, the mixed and independent models predict midpoint deflections of **9.561999 mm** and **9.560391 mm**, respectively (a **0.0168%** difference). For a simply supported beam, the continuum first bending frequency is **24.7214 Hz** and the 41-node mixed-FEM frequency is **24.7341 Hz**. The verification also identifies a sign inconsistency in the historical printed stiffness matrix and an unresolved discrepancy in an archived static-deflection figure. Results are explicitly distinguished from recovered historical Abaqus outputs or experimental measurements.

**Keywords:** Timoshenko beam; mixed finite elements; transient dynamics; Python; numerical verification; structural mechanics; scientific programming.

# 1. Scope and computational contribution

Finite element analysis of beams can be developed in displacement-based or mixed form. A mixed method can use the transverse displacement and bending moment as primary unknowns, allowing direct moment recovery and a different numerical structure from the conventional displacement–rotation approximation [1, 2]. The present work implements this class of model and tests its predictions using analytical benchmarks and an independently constructed numerical reference.

The 2017 investigation established the beam configuration, mixed formulation and MATLAB solution procedure. The 2026 implementation extends that work with sparse numerical solvers, documented matrix conventions, automated tests, an independent displacement–rotation reference formulation and reproducible verification datasets. The original executable MATLAB program and historical Abaqus input/output datasets are unavailable; the present verification therefore concerns the reconstructed model rather than exact reproduction of the historical curves.

The goals are to (i) formulate and assemble the mixed finite element system; (ii) reproduce the documented static and distributed temporal loading scenarios; (iii) establish error and convergence behavior; (iv) independently check selected responses; and (v) make the analysis reproducible without proprietary software.

# 2. Model definition

![Reference beam configuration, support conditions and transverse loading.](assets/beam_configuration.png)

The beam is fixed at its left end and pinned at its right end, with total length $L=2$ m. A concentrated force $Q=3000$ N acts at $x=L/2$, and a distributed load of magnitude $q_0=4800$ N/m acts on $0\leq x\leq L/2$. The distributed load varies in time during the first second of the dynamic study, while the concentrated force is held constant in that study. All reported results are based on the source parameter set below unless stated otherwise.

| Quantity | Symbol | Value |
|:--|:--:|--:|
| Beam length | $L$ | 2 m |
| Rectangular width | $b$ | 0.030 m |
| Rectangular height | $h$ | 0.0431 m |
| Young's modulus | $E$ | 200 GPa |
| Poisson ratio | $\nu$ | 0.30 |
| Mass density | $\rho$ | 7800 kg/m³ |
| Shear correction factor | $k_s$ | 5/6 |
| Left-half distributed load | $q_0$ | 4800 N/m |
| Midpoint force | $Q$ | 3000 N |

The area, second moment, and isotropic shear modulus are

$$A=bh,\qquad I=\frac{bh^3}{12},\qquad G=\frac{E}{2(1+\nu)}.$$

Three historical distributed-load histories were implemented as distinct profiles. A constant profile equals $q_0$ during the active interval; a sinusoidal profile follows $q_0\sin(t)$ as written in the archived model; and the historical triangular/ramp profile peaks at **$0.5q_0$**, not $q_0$. A separate unit-height triangular pulse provides an additional comparison. Since the sine argument is written simply as $t$, its dimensional interpretation requires a consistent choice of time scale (the reconstruction treats the supplied seconds numerically as a 1 rad/s argument).

# 3. Timoshenko beam theory and mixed unknowns

Timoshenko beam theory accounts for both bending and transverse shear deformation, while the independent displacement–rotation dynamic reference explicitly includes rotary inertia. In the independent conventional formulation, the displacement $w(x,t)$ and rotation $\phi(x,t)$ describe the beam's kinematics. With a consistent sign convention,

$$\gamma=w_{,x}-\phi,\qquad \kappa=\phi_{,x},$$

$$V=k_sGA(w_{,x}-\phi),\qquad M_{\mathrm{phys}}=EI\phi_{,x}.$$

The source-aligned mixed method instead interpolates $w$ and a bending-moment unknown $M_{\mathrm{mix}}$. In the implemented convention, the mixed moment has the opposite sign from the physical moment $EI\phi_{,x}$ of the independent model. This distinction is essential when comparing signed moment diagrams and face-dependent bending stresses. The global mixed vector is ordered

$$\mathbf{u}=[w_0,M_0,w_1,M_1,\ldots,w_{n-1},M_{n-1}]^T.$$

For the fixed–pinned condition, the explicitly constrained mixed degrees of freedom are $w(0)=0$, $w(L)=0$, and $M_{\mathrm{mix}}(L)=0$. The left-end zero rotation is embedded as a natural boundary condition of the mixed weak formulation. In the conventional displacement–rotation reference formulation, fixed–pinned constraints are enforced as $w(0)=\phi(0)=w(L)=0$.

# 4. Source-aligned mixed finite element discretization

## 4.1 Two-node stiffness matrix

For a two-node element of length $\ell_e$ and local ordering $[w_i,M_i,w_j,M_j]$, define

$$a=\frac{\ell_e^2}{3EI}+\frac{1}{k_sGA},\qquad
\beta=\frac{\ell_e^2}{6EI}-\frac{1}{k_sGA}.$$

The reconstructed element stiffness is

$$\mathbf K_e=\frac{1}{\ell_e}
\begin{bmatrix}
0&1&0&-1\\
-1&a&1&\beta\\
0&-1&0&1\\
1&\beta&-1&a
\end{bmatrix}.$$

The matrix is non-symmetric by construction. The printed 2017 **static** code gives $-a$ in the bottom-right position, but the **dynamic** formulation contains $+a$. Direct implementation of $-a$ produces strongly mesh-dependent static displacements over the investigated sequence; the $+a$ variant converges and agrees with the independent FE reference. The historical stiffness variants are compared in Section 6.

Element contributions are assembled into sparse global arrays. The uniformly distributed load is integrated against the linear displacement shape functions, including partially loaded elements, and the concentrated load is distributed consistently between adjacent displacement nodes if its location does not coincide with a mesh node. Free degrees of freedom are solved by sparse linear algebra instead of explicitly computing an inverse.

## 4.2 Mixed mass matrix and dynamics

For the historical mixed dynamic formulation, let $c=\rho A$, $d=\rho/E$, and $g=\rho/(k_sGEA)$. The element mass matrix is

$$\mathbf M_e=\ell_e
\begin{bmatrix}
c/3&d/3&c/6&d/6\\
0&g/3&0&g/6\\
c/6&d/6&c/3&d/3\\
0&g/6&0&g/3
\end{bmatrix}.$$

After assembly and boundary-condition elimination, the mixed dynamic system is

$$\mathbf M\ddot{\mathbf u}(t)+\mathbf K\mathbf u(t)=\mathbf f(t).$$

Both mixed matrices can be non-symmetric. The historical transient procedure uses a trapezoidal/Crank–Nicolson-style first step and then a weighted three-level recurrence. For initial displacement $\mathbf u_0$ and velocity $\mathbf v_0$, its startup is written

$\begin{aligned}
(\mathbf M+\tfrac14\Delta t^2\mathbf K)\mathbf u_1
&=(\mathbf M-\tfrac14\Delta t^2\mathbf K)\mathbf u_0\\
&\quad+\Delta t\mathbf M\mathbf v_0
+\tfrac14\Delta t^2(\mathbf f_0+\mathbf f_1).
\end{aligned}$

For subsequent steps, using $\gamma=1.5$, $\lambda=0.8$, $\alpha=\tfrac12-2\lambda+\gamma$, and $\beta_t=\tfrac12+\lambda-\gamma$,

$\begin{aligned}
(\mathbf M+\lambda\Delta t^2\mathbf K)\mathbf u_{j+1}
&=(2\mathbf M-\alpha\Delta t^2\mathbf K)\mathbf u_j\\
&\quad+(-\mathbf M-\beta_t\Delta t^2\mathbf K)\mathbf u_{j-1}\\
&\quad+\Delta t^2(\beta_t\mathbf f_{j-1}+\alpha\mathbf f_j+\lambda\mathbf f_{j+1}).
\end{aligned}$

The 2026 implementation also provides Newmark average acceleration for temporal comparison and for comparison of the two spatial discretizations with a common time integrator. The historical recurrence shows pronounced algorithmic damping in the selected numerical tests.

## 4.3 Independent physical Timoshenko finite elements

The reference model adopts conventional nodal degrees of freedom $[w_i,\phi_i,w_j,\phi_j]$ and uses independently formed stiffness and mass matrices. For a linear element,

$$\mathbf B_s=[-1/\ell_e,-1/2,1/\ell_e,-1/2],\qquad
\mathbf B_b=[0,-1/\ell_e,0,1/\ell_e],$$

$$\mathbf K_e^{\mathrm{ref}}=k_sGA\ell_e\mathbf B_s^T\mathbf B_s+EI\ell_e\mathbf B_b^T\mathbf B_b.$$

The shear contribution is selectively integrated to avoid shear locking, and the physical mass includes the consistent translational $\rho A$ and rotary $\rho I$ contributions. This provides a substantially independent spatial, mass, and boundary-treatment reference, rather than a second integration method applied to the same mixed matrices.

# 5. Verification and numerical results

The numerical figures and CSV datasets originate from the 2026 Python implementation. The December 2026 revision includes qualified regeneration of all 21 tracked output files; the comparison procedure and run evidence are recorded in [Integrated numerical verification](https://github.com/MehdiSoroush/timoshenko-mixed-fem/blob/main/docs/INTEGRATED_VERIFICATION.md). These are computational outputs, distinct from experimental measurements and historical Abaqus data.

## 5.1 Closed-form simply supported displacement benchmark

The midspan displacement of a simply supported Timoshenko beam under a uniform full-length transverse load $q$ and that under a central force $Q$ are respectively

$$w_q(L/2)=\frac{5qL^4}{384EI}+\frac{qL^2}{8k_sGA},$$

$$w_Q(L/2)=\frac{QL^3}{48EI}+\frac{QL}{4k_sGA}.$$

In the uniform-load benchmark with the baseline material and geometry, the analytical displacement is **25.009287 mm**. A 65-node mixed mesh gives **25.004408 mm**, corresponding to **0.0195%** relative error. At 129 nodes the computed value is **25.008067 mm**, with **0.00488%** relative error. These simply supported benchmarks assess the static mixed stiffness and support/load treatment separately from the fixed–pinned configuration.

![Analytical simply supported verification: numerical convergence toward a closed-form midspan displacement.](../results/figures/analytical_validation_convergence.png)

## 5.2 Fixed–pinned static convergence

The original engineering configuration includes both the central concentrated force and the left-half distributed load. Its reconstructed mixed response converges toward a **9.562 mm** midpoint deflection. The maximum sampled nodal displacement lies slightly away from midspan, near **9.658 mm** for the refined 101-node solution.

![Mesh-refinement curves for the fixed–pinned beam under the documented static loading.](../results/figures/original_case_mesh_convergence.png)

## 5.3 Independently formulated static comparison

| Nodes | Mixed $w(L/2)$, mm | Independent FEM, mm | Difference, % |
|---:|---:|---:|---:|
| 9 | 9.581376 | 9.170208 | 4.4837 |
| 17 | 9.566786 | 9.463910 | 1.0870 |
| 33 | 9.563139 | 9.537415 | 0.2697 |
| 65 | 9.562227 | 9.555796 | 0.0673 |
| 129 | **9.561999** | **9.560391** | **0.0168** |

The diminishing difference indicates that the two FE formulations approach the same static midspan response. It does **not** establish that the historical Abaqus geometry and loading were identical, because their underlying input datasets are not available.

![Independent conventional Timoshenko FEM comparison: static response, convergence, and short-time transient.](../results/figures/independent_fem_validation.png)

## 5.4 Continuum natural-frequency benchmark

For a simply supported beam with $k=n\pi/L$, the lower Timoshenko bending branch, including rotary inertia, satisfies

$$(k_sGAk^2-\rho A\omega^2)(EIk^2+k_sGA-\rho I\omega^2)-(k_sGAk)^2=0.$$

The analytical first bending frequency is **24.721390 Hz**. At 41 nodes, the mixed model gives **24.734090 Hz** (0.0514% above the analytical value); the conventional physical FEM gives **24.740443 Hz** (0.0771% above the analytical value). These are selected first-mode accuracy tests and are not complete verification of all dynamic modes.

![First-mode continuum and finite element frequency comparison.](../results/figures/independent_frequency_verification.png)

The extended mixed mesh sequence also includes 65 nodes, for which the first bending frequency is approximately 24.72635 Hz (0.0201% above the continuum value). The Euler–Bernoulli approximation is included for comparison, rather than as the exact Timoshenko reference.

![Mixed FEM frequency convergence against the analytical Timoshenko and Euler–Bernoulli references.](../results/figures/first_frequency_mesh_convergence.png)

## 5.5 Dynamic loading and independent transient comparison

The reconstructed source-based three-level method gives the following sampled peak midpoint deflections at 21 nodes and $\Delta t=0.002$ s:

| Distributed loading | Three-level peak, mm |
|:--|--:|
| Constant | 13.8845 |
| Sinusoidal $\sin(t)$ | 8.9183 |
| Historical ramp/triangle, peak $0.5q_0$ | 8.0213 |

For the constant case, Newmark average acceleration gives **19.0928 mm** sampled maximum midspan displacement over the same configured simulation. This difference highlights substantial time-integration sensitivity: peaks from different numerical integrators are **not interchangeable reference solutions** without a convergence and damping study.

In a separate short-time validation using identical Newmark integration, a 41-node mixed solver and an independent conventional FE solver produce a midpoint time-history RMS difference of **0.132761 mm**, equivalent to **0.699%** of the independent response's peak over $0\le t\le0.2$ s. This comparison characterizes the specified transient interval and parameter set; historical Abaqus time histories are unavailable.

![Dynamic midpoint deflection histories for the three documented load shapes.](../results/figures/dynamic_three_loading_cases.png)

![Comparison of the weighted three-level method and Newmark average acceleration for the constant-load case.](../results/figures/time_integrator_comparison.png)

For an unforced semidiscrete eigenmode, the exact modal displacement is proportional to the cosine of its angular frequency times time, with zero initial velocity. The normalized first mode provides an independent temporal benchmark for the assembled mixed equations. It demonstrates algorithmic damping in the historical recurrence; it does not establish higher-mode continuum accuracy.

![Exact semidiscrete first-mode history and numerical time-integration responses.](../results/figures/modal_time_integration_verification.png)

## 5.6 Stress recovery and interpretation

With element-averaged mixed moment $M_{\mathrm{mid}}$ and static transverse shear approximation $V=(M_j-M_i)/\ell_e$, the outer-fiber bending stress magnitude is $|M_{\mathrm{mid}}|h/(2I)$. The 2017 code's published expression $|M_{\mathrm{mid}}|h/(4I)$ corresponds instead to a quarter-thickness evaluation point and is half the outer-fiber value. For a rectangular section, the section-average transverse shear is $V/A$ and the classical parabolic maximum is $3V/(2A)$; the Timoshenko effective stress $V/(k_s A)$ is a distinct energy-equivalent measure.

For the refined source loading case at 101 nodes, the maximum sampled linear-elastic outer-fiber normal stress is **259.585 MPa**, versus **129.792 MPa** under the literal historical quarter-thickness expression. The maximum sampled absolute section-average transverse shear is **4.864 MPa**. The values are evaluated at element midpoints. In transient analyses the moment-gradient shear measure is not independently verified as the full physical dynamic shear force accounting for rotary inertia.

![Stress recovery with explicit source-measure, surface-stress, and shear conventions.](../results/figures/verified_stress_recovery.png)

The material is specified through elastic constants but **not** through a particular steel grade or yield stress. Therefore no conclusion about structural safety, plastic deformation, or fatigue life can be drawn from these linear-elastic stresses alone.

# 6. Historical-source audit and limitations

Four limitations materially affect interpretation:

1. **Printed static stiffness sign.** The static code listing contains $-a$ in one position, whereas the documented dynamic form uses $+a$. The literal static variant does not exhibit acceptable convergence under mesh refinement, while the corrected variant agrees with the independent formulation. The selected coefficient is supported by the static refinement comparison.
2. **Original static deflection graph.** A historical plot appears to peak near **19 mm**. The documented parameters and two independent modern discretizations instead yield a converged maximum near **9.66 mm**. Its origin remains unresolved. The available model parameters do not reproduce the archived curve.
3. **Historical Abaqus comparisons.** Numerical Abaqus data, modeling choices, and executable input files have not been recovered. Reported historical Abaqus matches cannot be treated as independently audited benchmarks.
4. **Model and temporal scope.** Beam theory assumes small displacement gradients and linear elastic behavior. The short-time independent dynamic comparison, first-mode frequency benchmark, and exact semidiscrete modal checks do not establish broadband dynamic accuracy or material validity under any proposed service application.

![Mesh dependence of the printed negative diagonal coefficient and convergence of the corrected mixed and independent reference formulations.](../results/figures/static_matrix_sign_audit.png)

The results establish numerical verification for the specified benchmarks, rather than experimental calibration or full historical reproduction.

# 7. Software organization and reproducibility

The Python package contains the mixed solver (`model.py`, `dynamic.py`), independently formulated reference solver (`reference.py`), continuum benchmarks (`analytical.py`), modal verification (`modal.py`) and stress recovery (`stress.py`). Seven numerical examples generate 11 CSV datasets and 10 figures. The December 2026 integrated qualification includes 120 passing regression cases. Windows and Linux numerical CI and a pinned-environment regeneration workflow support reproducibility.

A clean installation requires Python **3.11 or newer**:

```bash
python -m venv .venv
# Activate the virtual environment for the operating system.
python -m pip install -e '.[dev]'
python -m pytest -q
python examples/reproduce_original_static.py
python examples/verify_simply_supported.py
python examples/reproduce_dynamic_cases.py
python examples/verify_free_vibration.py
python examples/validate_independent_reference.py
python examples/recover_stresses.py
python examples/audit_historical_static.py
```

No commercial FE license is required to run the provided scripts. The regeneration environment is specified in `requirements-reproducibility.txt`; the complete output inventory, formula consistency checks and numerical comparison rules are described in the integrated verification record. The repository's verification documentation contains detailed provenance, numerical conventions, source-code inconsistencies, and unresolved work. Software citations identify the version of the 2026 implementation using `CITATION.cff`.

# 8. Conclusions

The reconstructed mixed Timoshenko beam implementation provides documented static and dynamic numerical methods. Closed-form midspan deflection benchmarks establish static accuracy; a separately formulated physical reference FE implementation agrees closely as the beam mesh is refined; and a continuum Timoshenko frequency equation provides an independent check of the first bending frequency. Explicit dynamic-integrator comparisons reveal that the historical three-level method can introduce substantial numerical damping at selected time steps. Stress recovery distinguishes through-thickness evaluation locations and section shear measures.

The verification scope is limited to the specified linear-elastic beam benchmarks. Industrial design qualification and reproduction of the 2017 Abaqus comparisons require additional evidence. Future work should focus on recovering historical numerical data if possible, performing broader temporal-convergence and higher-mode studies, and extending validation to appropriately specified material behavior.

# References

1. Ergüven, M. E., and Gedikli, A. (2003). “A mixed finite element formulation for Timoshenko beam on Winkler foundation.” *Computational Mechanics*, 31(3–4), 229–237. https://doi.org/10.1007/s00466-003-0420-9
2. Reddy, J. N. (2002). *Energy Principles and Variational Methods in Applied Mechanics*, 2nd edition. John Wiley & Sons.
3. Ferreira, A. J. M. (2009). *MATLAB Codes for Finite Element Analysis: Solids and Structures*. Springer. https://doi.org/10.1007/978-1-4020-9200-8

# Provenance note

The original computational study dates to 2017. The Python implementation, independent reference solver, verification datasets and technical report originated in November 2026 and were revised in December 2026. The numerical results are distinct from the unavailable historical Abaqus datasets and do not include experimental measurements.
