# Step 2 Independent Review Report (Multi-Scale Numerical Verification)

**Reviewer role**: independent verifier (Referee). All commands below were actually executed on the project machine on 2026-11-26; no result in this report is transcribed without a corresponding run log. Raw logs, reviewer-written check scripts, and pre-run backups of the two audit documents are archived in `docs/step2_review_logs/`.

**Execution environment**: `D:\Program Files (x86)\python-3.9.7\python.exe` (Python 3.9.7, NumPy 1.26.4, SciPy 1.13.1, mpmath 1.3.0, matplotlib 3.9.4, pytest 8.4.2) — identical to the interpreter recorded in `data/step2_ultra_large_n_manifest.json`. The default `python` on PATH (3.13, no SciPy) cannot run the project; all commands below use the 3.9.7 interpreter from the repository root `D:\cst_bdg_fluctuations_lambda`.

**Side effects of this review** (disclosed for reproducibility):
- `scripts/step2_mecke_mpmath_audit.py` regenerated `data/step2_flrw_quadrature_convergence.csv` and `data/step2_mecke_mpmath_audit.json` (numerical values identical to the archived claims; only `elapsed_s` fields differ).
- The two archive audit scripts regenerated their JSON reports (identical verdicts) and **overwrote the two English audit Markdown files with hard-coded Chinese text**; the English versions were restored from byte-for-byte backups after the runs (see Finding F3).
- No production data, source module, figure, or runner script was modified.

---

## Item 1 — Numerical quadrature and convergence verification

**Verdict: PASS** (all precision gates met; one literal CSV-cleanliness deviation, Finding F1).

### 1a. Code inspection of `src/mecke_integrator.py`

- The FLRW past-light-cone evaluator `_eval_flrw_cone_j1_and_f` splits the integration domain at the exact clipping transition $Z_\star$ and $T_\star(Z)$ (54 bisection steps), removing the $\min(\cdot, U_{\mathrm{cut}})$ kink; a two-segment $Q=\sqrt{1-S}$ split resolves the $U\sim O(1)$ peak and the exponential tail. This is a genuine kink-free piecewise Gauss–Legendre construction, consistent with the documented claim.
- The 1D Minkowski path uses $x=\epsilon\mu=t^4$ with a two-segment split and $t_{\max}\le 3.1$ ($e^{-92.35}<10^{-40}$ tail).
- Outputs are honestly flagged: `quadrature_status = "CONVERGED_KINK_FREE_DIAGNOSTIC"`, `mean_fields_certified = False`, `j1_certified = False`.
- Minor code hygiene: `Tuple` is used in an annotation without import (harmless under `from __future__ import annotations`); stale `.bak` copies exist in `src/`.

### 1b. Executed audit

```powershell
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B scripts\step2_mecke_mpmath_audit.py
# exit code 0; log: docs/step2_review_logs/step2_mecke_mpmath_audit.log
```

| Check | Measured | Script threshold | Verdict |
|---|---:|---:|---|
| 2D/4D Minkowski diamond vs 35-digit `mpmath.quad`, 24 points, $\bar N\le 10^8$: $\max\|\Delta J^1/J^1\|$ | $1.50\times10^{-14}$ | $<10^{-12}$ | PASS |
| Same, $\max\|\Delta F/F\|$ | $1.46\times10^{-10}$ | $<10^{-9}$ | PASS |
| 4D cone two-algorithm cross-check (1D Mellin vs 3D kink-free $\alpha=0$), 12 points: $\max\|\Delta J^1/J^1\|$ | $1.19\times10^{-7}$ | $<10^{-6}$ | PASS |
| Same, $\max\|\Delta F/F\|$ | $2.46\times10^{-4}$ | $<5\times10^{-4}$ | PASS |
| FLRW $\alpha\in\{1,2\}$, $n=32$ vs $n=40$, 18 points up to $\bar N=10^8$: $\max\|\Delta J^1/J^1\|$ | $8.29\times10^{-9}$ | $<10^{-8}$ | PASS |
| Same, $\max\|\Delta S/S\|$ | $2.99\times10^{-6}$ | $<10^{-5}$ | PASS |

At $\bar N=10^8,\epsilon=1$ the refinement differences are $8.80\times10^{-15}$ ($\alpha=1$) and $8.66\times10^{-16}$ ($\alpha=2$). All values match `docs/step2_results.md` and `docs/step2_error_budget.md` exactly. Note: the worst $J^1$ refinement case ($\alpha=2,\bar N=10^4,\epsilon=0.05$, $8.29\times10^{-9}$) sits within $\sim 17\%$ of the $10^{-8}$ gate; the worst $F$ cross-check ($2.46\times10^{-4}$) uses $\sim 49\%$ of its $5\times10^{-4}$ gate. Both pass, but the margins are not large; the $F$ discrepancy is dominated by the near-cancellation of $F$ at small $\epsilon$, as documented.

### 1c. CSV cleanliness

- `data/step2_flrw_quadrature_convergence.csv` (72 rows): **0 NaN/Inf**, all rows `CONVERGED_KINK_FREE_DIAGNOSTIC`. PASS.
- `data/step2_exact_j1_scaling.csv` (625 rows): **4 NaN cells**, all in the derived column `J1_ratio_to_asymp` (rows 0, 385, 480, 485; 2D diamond, $\bar N\in\{10, 17.78\}$, $\epsilon\in\{1,0.1,0.05\}$). Root cause: the finite-constant asymptotic formula returns $J^1_{\mathrm{asymp}}<0$ outside its validity range at small $\bar N$, and the code deliberately guards the ratio with `np.nan`. All primary observables ($F, S, \mathrm{Cov}, J^1, p_{\mathrm{eff}}$) are finite in every row; statuses are `NUMERICAL_MECKE_REFERENCE_NOT_RIGOROUSLY_CERTIFIED` / `CONVERGED_KINK_FREE_DIAGNOSTIC` (no unconverged marker). **Literal verdict on "no NaN": FAIL (minor, by design)** — see Finding F1.

---

## Item 2 — Sparse sprinkling and archive integrity audit

**Verdict: PASS** (all hashes match; zero mismatches everywhere; one documentation-accuracy finding F2).

### 2a. Code inspection

- `src/sparse_bdg.py`: 2D engine is an exact null-band running Top-3 minima algorithm ($O(N^{3/2})$ time, $O(N)$ memory, zero proper-time cutoff); 4D engine uses a Lorentz-invariant proper-time window $\rho c_4\tau_{\max}^4=\mu_{\mathrm{cut}}$ with `uint64` bitset intersections and early stopping at $n_{\mathrm{acc}}\ge 4$. The interior count is the full interval cardinality (the cutoff restricts only which pairs contribute), which is the correct MYZ semantics.
- `scripts/run_ultra_large_n_sparse.py` pre-run self-checks: (i) $N=2000$ dense SGEMM vs sparse ($\mu_{\mathrm{cut}}=28$), assert $<10^{-8}$ on $F,S_1,S_2,S_3,S_4$; (ii) $N=20000$, $\mu_{\mathrm{cut}}=28$ vs $36$, assert exact count difference $=0$. Seeds are derived from `SeedSequence([20261126, geom, grid, rep])`.

### 2b. Executed audits

```powershell
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B scripts\audit_confirmatory_archive_independent.py
# exit code 0 -> audit_complete True  empirical_gate False  mismatches 0  J1_coverage 33 36
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B scripts\audit_large_n_archive_independent.py
# exit code 0 -> independent_audit_pass=True  counts=12 570  mismatches=0  hashes=True True True  max_rel=1.11e-16
```

- Confirmatory archive (3,600 realizations / 48 aggregates / 36 algorithm checks): SHA-256 of manifest, runner source, preregistration protocol, and all three CSVs **match**; all 3,600 `SeedSequence` seeds re-derived; all 48 aggregate rows and all BCa intervals independently replayed with **0 mismatches**. Precision gate: 34/36 (failures: `batch_02 diamond_4d` $\bar N=2000$, rel. err. $0.5203\%$; `batch_03 diamond_2d` $\bar N=1000$, rel. err. $0.9618\%$); one-sided 99% positivity gate 36/36; $J^1$ 95% coverage 33/36. The preregistered empirical gate is therefore **FAIL**, and both audit documents state this honestly — this is a disclosed finite-sample limitation, not an audit defect.
- Exploratory large-$N$ archive (570 / 12): all checks True, **0 mismatches**, max relative recalculation difference $1.11\times10^{-16}$.

### 2c. Reviewer-added independent checks (not covered by the two scripts)

```powershell
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B docs\step2_review_logs\reviewer_ultra_archive_check.py   # exit 0
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B docs\step2_review_logs\reviewer_sparse_selfcheck_rerun.py # exit 0
```

- Ultra-large-$N$ archive (`step2_ultra_large_n_*`, 90 realizations / 8 cells): aggregate and raw SHA-256 **match the manifest**; all 90 seeds re-derived with **0 mismatches**; per-realization $F^2=S_1+S_2+S_3+2S_4+S_6$ identity holds to max relative residual $1.04\times10^{-11}$; all 8 aggregate rows recomputed from raw with **max relative difference 0**.
- Self-check rerun with the archived seeds: $N=2000$ dense vs sparse runner-scope max abs diff $7.4506\times10^{-9}$ (identical to manifest); $\mu_{\mathrm{cut}}=28$ vs $36$ at $N=20000$: count diff $=0$, $|F_{36}-F_{28}|=0$ exactly. Reviewer extra: 2D dense vs sparse Top-3 at $N=3000$ agrees **bit-for-bit (diff 0)** on all fields.
- Ultra-large-$N$ results (2D $\bar N\le 10^6$, 4D $\bar N\le 10^5$): $\hat J^1/J^1_{\mathrm{Mecke}}\in[0.99780, 1.00721]$, $|z|\le 2.62$, $\Delta S^{(4)}$ reaching $1.43\times10^5$ at $\bar N=10^5$ along the $\bar N^{3/4}$ trajectory. Every number in `docs/step2_results.md` Table 3 matches the archive exactly.

---

## Item 3 — Report specification and epistemic rigor

**Verdict: PASS with findings** (current documents conform; reproducibility defect F3; wording accuracy F2; disclosure gap F1).

### 3a. Language and LaTeX (measured after restoring the English audit docs)

| Document | cn_chars | LaTeX spans | `[exact]` | `[bound]` | `[diagnostic]` | `[open]` |
|---|---:|---:|---:|---:|---:|---:|
| `step2_results.md` | 0 | 162 | 3 | 2 | 8 | 0 |
| `step2_error_budget.md` | 0 | 100 | 0 | 2 | 8 | 2 |
| `step2_confirmatory_independent_audit.md` | 0 | 4 | 0 | 0 | 1 | 0 |
| `step2_large_n_independent_audit.md` | 0 | 8 | 0 | 0 | 1 | 0 |

(cn_chars counts CJK ideographs plus CJK/fullwidth punctuation.)

### 3b. Annotation and overclaim audit

- Global tagging rule stated in `step2_results.md`: all numerical quadrature/MC results are `[diagnostic]` unless marked `[exact]`/`[bound]`. Spot checks confirm correct usage: per-realization $F^2$ identity `[exact]` (algebraic identity, machine-verified); analytic tail envelopes `[bound]` with the explicit caveat that formal machine-checked interval arithmetic is **not** yet applied; FLRW convergence and all MC ensembles `[diagnostic]`; figure titles state "not a proof of asymptotic limits", "not proof of strict positivity", "not a plateau claim".
- Uncertified items honestly retained as `[open]`: formal interval certification of Gauss–Legendre remainders, and the analytic 4-point covariance tail bound for `mu_cut = 28`; `max_n = 1104` cutoff flagged uncertified for $\epsilon\ll 1$ tail covariances. The confirmatory empirical-gate FAIL (2/36 precision exceedances) is stated explicitly in the audit document.
- Cross-checked cited numbers against regenerated data: $\max|\Delta S/S|=1.87\times10^{-5}$ (2D, $\bar N=10^8$, cancellation-dominated) reproduced as $1.8656\times10^{-5}$; tail-bound maxima $2.248\times10^{-25}$ / $7.438\times10^{-21}$ / $1.343\times10^{-21}$ reproduced exactly from the 435-row grid. No instance was found of finite-order quadrature or small-$M$ MC being promoted to an analytic proof.

---

## Item 4 — Regression gates and figures

**Verdict: PASS.**

```powershell
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B scripts\verify_bdg_identities.py   # exit code 0
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -m pytest -q                          # exit code 0
```

- `verify_bdg_identities.py`: exit 0, "ALL STEP 1 VERIFICATION GATES PASSED"; updated `data/step1_verification_summary.json`. Log retains honest flags (`Phi2_TL_is_certified: False`, `J6c elementary_closed_form_found=False`).
- `pytest -q`: **42 passed** in 181.04 s, exit 0, no failures/skips/errors.
- Figures (all regenerated 2026-11-26 11:50 local, i.e. after the ultra-large-$N$ archive at 11:49:58; all four PDFs have valid `%PDF-1.4` headers and `%%EOF`):
  - `fig_step2_exact_j1_scaling.{pdf,png}`: panel (a) contains the converged FLRW radiation ($\alpha=1$) and matter ($\alpha=2$) curves through $\bar N=10^8$, plus ultra-large-$N$ MC markers (2D squares to $10^6$, 4D circles to $10^5$, 4D cone triangles); panel (b) shows $p_{\mathrm{eff}}\to 3/4$ (4D) and the logarithmic 2D asymptote, explicitly labeled as finite-range diagnostics.
  - `fig_step2_large_n_scaling.{pdf,png}` (and legacy alias `fig_large_n_scaling.*`): ultra-large-$N$ $\Delta S$ points with error bars to $\bar N=10^6$ (2D) / $10^5$ (4D); the 4D reference line is honestly labeled "Illustrative Reference ($1+r=1.25$)".
  - `fig_step2_myz_decomposition.{pdf,png}`: 6-term partition and finite-sample $1+\hat r(\epsilon)$ with CIs, labeled "not proof of strict positivity".

---

## Findings

- **F1 (minor, disclosure gap)**: `data/step2_exact_j1_scaling.csv` contains 4 intentional `NaN` guards in the derived `J1_ratio_to_asymp` column at small $\bar N$ where the finite-constant asymptotic formula is negative (out of validity range). Primary observables are all finite. The literal "no NaN" criterion fails on this column; neither `step2_results.md` nor the error budget documents the guard. Recommend documenting it (or emitting an explicit out-of-range sentinel) — no numerical result is affected.
- **F2 (minor, wording accuracy)**: `docs/step2_results.md` §3 claims the $N=2000$ dense-vs-sparse self-check covers "all MYZ observables (`F, S, S1, S2, S3, S4, S6`)" at $7.451\times10^{-9}$. The runner actually asserts on $F,S_1,S_2,S_3,S_4$ only; including $S_6$ gives absolute diff $7.45\times10^{-8}$ (relative $7.4\times10^{-15}$, machine precision from $F^2$ cancellation). The claim should be scoped to the checked fields or restated in relative terms.
- **F3 (moderate, reproducibility/spec defect)**: both `audit_*_independent.py` scripts hard-code **Chinese** Markdown output and overwrite the English audit documents on every run (measured cn_chars 199 / 179 after execution). The English-only invariant of the audited corpus is therefore broken by the documented reproduction commands. English versions were restored from backups during this review; the scripts should be patched to emit English text.
- **F4 (known, honestly disclosed)**: the preregistered confirmatory empirical gate is FAIL (2/36 precision exceedances at small $\bar N$; $J^1$ coverage 33/36), and the `mu_cut = 28` analytic covariance tail bound remains `[open]`. These are disclosed limitations, not concealments; they cap the strength of any confirmatory claim.

## Overall assessment

**PASS (with findings F1–F4).** All four requested verification tracks pass their executed gates: 35-digit mpmath and two-algorithm cross-checks, FLRW grid refinement, SHA-256/recomputation audits with zero mismatches (including reviewer-added ultra-archive and self-check reruns), English+LaTeX document conformance with honest epistemic tagging, and both regression gates (exit 0; 42/42 tests). The findings are documentation-specification and disclosure issues plus already-disclosed statistical limitations; none invalidates a numerical conclusion. Recommended follow-ups: patch the two audit scripts to English output (F3), scope the self-check wording (F2), document the small-$\bar N$ ratio guard (F1), and keep the `[open]` tail-bound items on the certification roadmap (F4).

*All run logs: `docs/step2_review_logs/` (audit logs, pytest log, identities log, reviewer check scripts and their logs, English-document backups).*
