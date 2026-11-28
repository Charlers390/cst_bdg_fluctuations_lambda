# Independent Verification of Confirmatory Large-Sample Archive

This audit does not import the confirmatory runner or any project estimator module; it independently recomputes point estimates, seed trees, bootstrap/BCa confidence intervals, and precision/positivity criteria directly from the per-realization CSV archive.

- Per-realization / aggregated / algorithm-comparison row counts: `3600 / 48 / 36`.
- SHA-256 hash match across manifest, source code, preregistration, and all three data files: `True`.
- Verification of 3 batches $\times$ 100 realizations per grid cell and all 3,600 `SeedSequence` realization seeds: `True`.
- All 36 matched-realization algorithm cross-checks passed: `True`.
- Independent recomputation matches all 48 aggregated rows and all BCa intervals: `True`.
- Precision-gate failures across the 36 batch–grid cells: `2`; one-sided 99% lower-bound gate failures: `0`.
- Cells failing the precision gate: `batch_02 diamond_4d Nbar=2000` (relative error $= 0.5203\%$) and `batch_03 diamond_2d Nbar=1000` (relative error $= 0.9618\%$).
- Per-batch $J^1$ 95% interval coverage count: `33/36`.
- Data and computation integrity audit: **PASS**; preregistered confirmatory empirical gate: **FAIL** (due to the 2 finite-sample precision exceedances above).

These results support only the preregistered observation grid and finite-sample ensembles (`[diagnostic]`); they do not constitute an analytic proof of continuous-parameter positivity, 4D non-nested asymptotic classification, or FLRW quadrature convergence.
