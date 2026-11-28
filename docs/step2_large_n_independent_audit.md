# Independent Verification Record for Exploratory Large-Sample Archive

This audit recomputes summary statistics directly from the per-realization CSV without importing the project's MYZ estimator module. It independently recalculates sample means, unbiased sample variances, $\hat{J}^1$, and variance ratios $1 + \hat{r}$, and replays $1,000$ NumPy bootstrap resamples using the exact bootstrap seed recorded in the manifest.

- Aggregated grid points: `12`; per-realization records: `570`.
- SHA-256 consistency across generator script, aggregated CSV, per-realization CSV, and manifest: `True`.
- Grid, sample-count, seed-derivation, and finite-value checks: `True`.
- Independent recomputation matches archived aggregated fields: `True`; mismatch count $= 0$.
- Exact six-class MYZ variance decomposition identity holds at every grid cell: `True`.
- Overall data-provenance and arithmetic chain audit: **PASS**.

This record verifies only the archived realizations, estimator aggregation, and data-provenance chain (`[diagnostic]`); it does not prove asymptotic theorems or population positivity, nor does it promote exploratory batches to confirmatory evidence.
