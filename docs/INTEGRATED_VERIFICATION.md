# Integrated numerical verification and reproducibility

## Qualification scope

The original source baseline is commit `bbeef0b835c843439e96cf793bc2e2273b5a74c4`. Pull requests #3 (input validation), #4 (modal benchmarks and example reproducibility) and #5 (scientific documentation) were integrated by exact Git file blobs into `e9832ca80ee6c9e206d2f10ceefff8ee5ad2e021`. The 22 changed paths were disjoint. The integrated comparison candidate was `3371cbb627adfed89915267885758caa89d5f353`, tree `1c435888da7e5cd97a7ea36b67d20403d5935eaa`.

The [branch numerical CI](https://github.com/MehdiSoroush/timoshenko-mixed-fem/actions/runs/47790928720), [pull-request numerical CI](https://github.com/MehdiSoroush/timoshenko-mixed-fem/actions/runs/47790940997) and [full regeneration workflow](https://github.com/MehdiSoroush/timoshenko-mixed-fem/actions/runs/47790941228) completed successfully. The regeneration job executed 117 tests and all seven examples on both the original and integrated implementations. The checked-out PR merge commit was `bd5667074d4dd349d4d2bc70a363ac30d0e21435`, with the same tree as the integrated candidate.

## Comparison methodology

The original tracked outputs, original solver regenerated in the CI environment, and integrated solver regenerated in the same environment form three distinct inventories. Each contains 11 CSV datasets and 10 PNG figures. Python 3.12.16, NumPy 2.5.5, SciPy 1.18.1 and Matplotlib 3.11.2 were used with single-thread numerical-library settings; the full dependency constraints are recorded in `requirements-reproducibility.txt`.

Common numeric fields were compared using the symmetric criterion `abs(a-b) <= 1e-12 + 1e-8*max(abs(a),abs(b))`. The static residual norm and dynamic equation residuals were assessed separately against the existing regression bounds of 1e-6 and 1e-5, respectively. Raw residual magnitudes from differently scaled equations are not comparable measures of physical accuracy. PNG files were compared by hash, dimensions and RGBA pixels, followed by visual inspection of nonidentical figures.

| Classification | Published vs regenerated baseline | Regenerated baseline vs integrated |
| --- | ---: | ---: |
| Byte-identical | 0 | 11 |
| Numerical fields within criteria | 11 | 0 |
| Qualified CSV extensions | 0 | 4 |
| PNGs requiring visual review | 10 | 6 |
| Numerical review flags | 0 | 0 |
| Missing or unexpected files | 0 | 0 |

All existing numeric fields passed the comparison criteria. The four schema extensions comprise the Timoshenko continuum and mixed frequency comparisons (including the 41-node case), time-integration residual definitions and the dynamic moment-gradient shear recovery qualification.

## Frequency benchmark

| Method | First bending frequency, Hz (41-node mesh for FE models) |
| --- | ---: |
| Timoshenko continuum | 24.7213897161 |
| Mixed FEM | 24.7340902354 |
| Displacement–rotation FEM | 24.7404430681 |

## Graphical qualification

The published and regenerated original figures exhibit environment-dependent rendering differences, including one-pixel width differences in the static mesh-convergence and stress plots. Side-by-side inspection of all ten figure triplets showed consistent plotted trends. Relative to the regenerated baseline, four PNGs are byte-identical and six have intentional changes:

- First-frequency convergence: extended mesh sequence and analytical Timoshenko reference.
- Independent frequency comparison: additional mixed-FEM series and 41-node mesh.
- Modal time integration: consistent positive initial displacement sign; unchanged modal frequency and damping interpretation.
- Independent FEM comparison: more precise static-midspan convergence title.
- Static matrix-sign audit: revised historical-variant legend.
- Time-integrator comparison: revised Newmark legend.

The complete 21-file integrated inventory was archived in artifact 16047115876 of the regeneration workflow. The comparison manifests have SHA-256 hashes `570a1543a4aaa1ba7f3654ef0677d60206cdeb35d330878fa7f5d89e7ca199f1` (published/control) and `de7cb640d97e7816f83ea38da69b53e16791ed4cd114c80b80d6a3b98bd0d9b1` (control/integrated). The [guarded staging workflow](https://github.com/MehdiSoroush/timoshenko-mixed-fem/actions/runs/47791586214) verified every output and baseline hash and committed only the 21 reviewed result files to an isolated branch at `a5bec4630c974a132f9ed4ee8f805ac182089916`. The resulting Git blob hashes were independently compared with those computed directly from the downloaded archive before incorporation.

## Repeat regeneration and field-specific criteria

The [first strict repeat run](https://github.com/MehdiSoroush/timoshenko-mixed-fem/actions/runs/47791971679) regenerated all 21 files and passed 117 tests, but its final comparison failed: seven files were byte-identical, eight satisfied the original numerical criterion, three had numerical flags and three had pixel differences. The dependency inventories matched, apart from the editable project commit. The largest mixed frequency change was 6.27e-7 Hz (about 2.53e-8 relative); the largest conventional frequency change was 9.18e-9 Hz. The largest static reference displacement difference was 1.68e-13 m. Derived relative errors amplified these roundoff differences when assessed as independent quantities. The three PNGs had identical shapes, with 118, 143 and 891 changed pixels, and maximum per-channel changes of one, one and two levels on the 8-bit scale.

The general numeric criterion remains unchanged. The two mixed eigenfrequency columns use a relative tolerance of 1e-7, one order of magnitude stricter than the existing 41-node frequency regression tolerance of 1e-6. This is less than 2.5e-6 Hz at the benchmark frequency and well below the reported four-decimal frequency resolution. The three frequency-error fields and the static relative-difference field are checked algebraically against their own operands in each inventory (absolute formula tolerance 1e-10, accommodating CSV rounding); the operands retain their independent comparison criteria. This avoids assigning an additional relative tolerance to a subtraction-derived near-zero quantity. Raster quantization is classified separately only when dimensions match, at most 0.1% of pixels differ, and no channel changes by more than two levels. Larger changes remain review flags. These limits characterize reproducibility, not continuum accuracy or experimental validation. Regression tests exercise both acceptance and rejection of the scoped criteria.

No solver formulas or reviewed result files were changed in response to the strict repeat failure. The [subsequent complete regeneration](https://github.com/MehdiSoroush/timoshenko-mixed-fem/actions/runs/47792938732) passed 120 tests and reproduced all 21 tracked files byte-for-byte, with no numerical, structural or graphical review flags.

## Synchronized technical report

The December 2026 report was typeset from the tracked Markdown, ten qualified result figures and the reference configuration schematic using Pandoc and XeLaTeX. The report's build inputs are pinned to commit `66b0fc6a1234d1ef2d13eb71be7ee993ee10131a`, tree `522fbb5b65826c4ebc7cef9d3fb1211318c7225b`. The [final report build](https://github.com/MehdiSoroush/timoshenko-mixed-fem/actions/runs/47794711780) verified the benchmark text and complete image bounds on all 13 pages. The output was archived as artifact 16049005723 and visually inspected before integration. The PDF has SHA-256 `fa8fc6e71d32d1c1a18ffdee091afcc674e9625c7e38b9f6255520624f5b33f5` and Git blob `d97d4c3f1f4832ebd7d869cb29acae3e906bd1e9`. It is synchronized with the December 2026 Markdown and qualified numerical results. The build script and layout files are tracked; the isolated staging workflow is excluded from the integration branch.

## Scientific limitations

Verification covers the documented linear-elastic static benchmarks, selected first-mode frequency comparisons and short-time transient cases. Independent external Abaqus verification, full historical MATLAB reproduction, broadband dynamic convergence and dynamic physical shear recovery including rotary inertia remain outside the established verification scope. The historical static-deflection figure discrepancy remains unresolved.
