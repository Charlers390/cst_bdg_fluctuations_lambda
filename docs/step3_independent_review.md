# Step 3 Independent Referee Review — Smearing Scale $\ell_k$, Cosmological Phase Diagram, and the Dual-Crisis No-Go Theorem

**Role**: Independent Referee (adversarial verification, no production code/data modified).
**Date**: 2026-11-26.
**Interpreter**: `D:\Program Files (x86)\python-3.9.7\python.exe` (Python 3.9.7; numpy 1.26.4, scipy 1.13.1, mpmath 1.3.0, matplotlib 3.9.4, pytest 8.4.2) — identical to the environment recorded in the project manifest. The PATH-default Python 3.13 lacks `scipy` and was NOT used.
**Scope**: `src/lambda_phase_diagram.py`, `scripts/run_nested_cones_correlation.py`, `scripts/generate_step3_figures.py`, `tests/test_step3_lambda_nogo.py`, the four `data/step3_*` files, `docs/step3_lambda_nogo_theorem.md`, and `figures/fig_phase_diagram_lk.*`, `figures/fig_lambda_evolution.*`.
**Method**: every command below was really executed from the project root; exit codes are the true `$LASTEXITCODE`. Reviewer-authored verification scripts live in `docs/step3_review_logs/` and re-derive results from first principles (adaptive `scipy.integrate.quad`, independent binning, independent OLS estimator, fresh seeds) rather than trusting the project's own evaluation path.

**Overall verdict: PASS with findings.** All four review items pass their quantitative gates. Three genuine documentation/labeling issues were found (Findings A–C); none overturns the `[conditional]` no-go conclusion, which is robust to the $O(1)$ factors involved. Two initial reviewer-script FAILs were traced to bugs in the reviewer's own checks (not the project) and were corrected; they are disclosed in §5 for auditability.

---

## 1. Analytic scaling, phase-diagram logic, and cosmological background — **PASS**

**Commands**
```
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B docs\step3_review_logs\reviewer_step3_analytic_check.py
```
Final exit code **1** — the single remaining FAIL is the genuine documentation claim quantified in Finding C (the script asserts the doc's "$\Omega_{\Lambda,\mathrm{BDG}}<10^{-5}$ by $z\approx1100$" and the data refute it). Every physics/numerics gate passes.

**Normalization dictionary (independent CODATA recomputation)**

| Quantity | Referee value | Project / doc | Status |
|---|---:|---:|---|
| $\ell_{\mathrm{Pl}}=\sqrt{\hbar G/c^3}$ | $1.616255024\times10^{-35}$ m | $1.616255\times10^{-35}$ m | PASS |
| $\ell_p=\sqrt{8\pi\hbar G/c^3}$ | $8.102701084\times10^{-35}$ m | $8.102631\times10^{-35}$ m (doc) | PASS ($\Delta\sim10^{-5}$ rel, doc rounding) |
| $\ell_p/\ell_{\mathrm{Pl}}$ | $5.013256549262=\sqrt{8\pi}$ | $\sqrt{8\pi}$ | PASS ($<10^{-12}$) |
| $\Omega_{r,0}$ vs photons+3$\nu$ | $9.1520\times10^{-5}$ pred | $9.15\times10^{-5}$ | PASS |
| $\Lambda_{\mathrm{obs}}=3\Omega_{\Lambda,0}(H_0/c)^2$ | $1.090765\times10^{-52}$ m$^{-2}$ | $1.091\times10^{-52}$ | PASS |

**Past-lightcone 4-volume $V(z)$ (independent adaptive quad vs archived trapezoid)**

| $z$ | Referee quad $V$ (m$^4$) | Archived CSV | rel. dev |
|---|---:|---:|---:|
| $0$ | $4.364306780\times10^{103}$ | $4.364298150\times10^{103}$ | $1.98\times10^{-6}$ |
| $10^4$ | $4.083098517\times10^{78}$ | $4.083141830\times10^{78}$ | $1.06\times10^{-5}$ |

$\bar N_0=V_0/\ell_p^4=1.0125\times10^{240}$ ($\log_{10}=240.005$); unreduced $\bar N_{0,\mathrm{Pl}}=6.3955\times10^{242}$ ($\log_{10}=242.806$); ratio $(8\pi)^2$ confirmed to $10^{-12}$. The trapezoid-vs-quad agreement at the $10^{-5}$ level certifies the `[diagnostic]` integration.

**Lock-step identity and boundary scaling (independent algebra, 60 grid points over $1+r\in\{0.1,1.25,10\}$, $\bar N\in[10^{10},10^{240}]$, $\ell_k/\ell_p\in[1,10^{16}]$)**
- $(\delta\Lambda/\Lambda_{\mathrm{EP}})/(\Delta S/\langle S\rangle)=c_R=6$: max deviation $1.48\times10^{-16}$. **PASS** (identically independent of $\bar N,\ell_k$).
- $\ell_k^*/\ell_p=[2\sqrt{(1+r)g_{\mathrm{geom}}C_4}]^{1/5}\bar N^{1/20}$ reproduced for all three $1+r$ to $<10^{-12}$; $C_4=105\sqrt{2\pi}/64=4.112437013$ confirmed.
- $\bar N\times10^{20}\Rightarrow\ell_k^*\times10$ exactly ($N^{1/20}$). **PASS**.
- $1+r\in[0.1,10]$ band: $\ell_k^*/\ell_p\in[1.031,1.634]\times10^{12}$ about $1.327\times10^{12}$, i.e. $-22.3\%/+23.1\%$ ($<\pm25\%$, consistent with $(1+r)^{1/10}$). **PASS**.
- Coarse-grained $N_{\mathrm{eff}}=\epsilon\bar N$ suppression $(\ell_p/\ell_k)^2$: at $\ell_k^*$, $5.678\times10^{-25}$; tuned $\Delta S/\langle S\rangle=1/c_R=0.1667$. **PASS**.

**Effective equation of state (independent $V(z)$ derivative)**
- Matter era $z=10$: $w_{\mathrm{BDG}}=-0.4994$, $w_{\mathrm{EP}}=+0.0012$; $z=50$: $-0.4959$, $+0.0082$. Confirms $w_{\mathrm{BDG}}\to-\tfrac12$, $w_{\mathrm{EP}}\to0$. **PASS**.
- At $z=1000$ the radiation component is $\sim29\%$ of matter, so $w$ departs from the pure matter-era limits ($w_{\mathrm{BDG}}=-0.448$, $w_{\mathrm{EP}}=+0.104$); this is physical, not a defect.

**Data integrity**: `step3_lambda_nogo_summary.json`, `step3_lcdm_evolution.csv` (161 rows), `step3_nested_cones_correlation.csv` (126 rows), `step3_nested_cones_fits.csv` (6 rows) all contain **zero NaN/Inf**. Full evolution recompute on the archived grid reproduces every column to $\le2.7\times10^{-8}$ (8-sig-digit CSV rounding); $w_{\mathrm{eff}}$ columns agree to $\le5\times10^{-7}$ absolute (they cross zero, so relative error is not the right metric there).

---

## 2. 4D nested past-lightcone temporal autocorrelation — **PASS**

**Command**
```
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B docs\step3_review_logs\reviewer_step3_nested_recompute.py
```
Final exit code **0** (ALL PASS), elapsed 220 s.

**Slice geometry and stem invariance**
- $\eta_m=f^{1/(4\alpha+4)}$ reproduces the target volume fractions $\{0.10,0.20,0.35,0.50,0.70,0.85,1.00\}$ for $\alpha=0$ and $\alpha=2$ to $\le5.6\times10^{-16}$, using the exact conformal-time cone volume $V(\eta)=\frac{4\pi}{3}\int_0^\eta \eta'^{4\alpha}(\eta-\eta')^3\,d\eta'\propto\eta^{4\alpha+4}$. **PASS**. (The exponent is $4\alpha+4$ because $\sqrt{-g}\,d^4x=a^4\,d\eta\,d^3x$ in conformal time; see §5.)
- Stem invariance $n_{\mathrm{sub}}(y,x)=n_{\mathrm{full}}(y,x)$ re-verified with **fresh seeds** (987654, 314159) at $\alpha=0,2$: full-cone and sub-cone interval maps identical (632 / 2566 pairs). Arrival-time monotonicity $\tau_{\mathrm{arr}}[y]\le\tau_{\mathrm{arr}}[x]$ on every causal pair confirmed, justifying future-endpoint binning. **PASS**.

**Full seed re-derivation (all $M=120$ realizations per geometry, master seed 20261126)**
- Re-derived all 240 sprinkles and recomputed $\tilde S_\epsilon(\eta_m)$ with an **independent boolean-mask binning** (no `searchsorted`). Variance/correlation entries match `step3_nested_cones_correlation.csv` to $\le1.1\times10^{-12}$ across all $2\times3\times21=126$ pairs. **PASS**.

**Memory exponents and bootstrap CIs (independent reproduction + independent OLS cross-check)**

| Geometry | $\epsilon$ | $\hat\beta$ archive | reviewer repro | OLS | 95% CI (archive = repro) | $\hat\gamma_V$ |
|---|---:|---:|---:|---:|---|---:|
| cone_4d | 1.0 | 0.588274 | 0.588274 | 0.5328 | [0.4080, 0.8558] | 0.576396 |
| cone_4d | 0.5 | 0.671243 | 0.671243 | 0.6326 | [0.4765, 0.9468] | 0.649883 |
| cone_4d | 0.2 | 0.699623 | 0.699623 | 0.6846 | [0.5472, 0.8890] | 0.671597 |
| flrw $\alpha=2$ | 1.0 | 1.160690 | 1.160690 | 1.1778 | [0.8851, 1.5630] | 0.998306 |
| flrw $\alpha=2$ | 0.5 | 0.658663 | 0.658663 | 0.6825 | [0.5140, 0.8390] | 0.622019 |
| flrw $\alpha=2$ | 0.2 | 0.563775 | 0.563775 | 0.5847 | [0.4204, 0.7339] | 0.526956 |

- $\hat\beta,\hat\gamma_V$, standard errors and 1000-resample bootstrap 95% CIs reproduce the archive to $\le8.1\times10^{-10}$ (float summation-order; the reviewer sums smeared weights in a different order than the project's `bincount`/`cumsum`). **PASS**.
- A structurally different estimator (log-space OLS through the origin) agrees with the nonlinear least-squares $\hat\beta,\hat\gamma_V$ within $1.5\,\mathrm{se}$ for all six configurations. **PASS**.
- All six doc-table rows match the fits CSV at the printed 3-decimal precision. **PASS**.

The qualitative claims are supported: Minkowski $\hat\beta\in[0.59,0.70]<1$ (long-range boost-shell memory); FLRW $\alpha=2$ $\hat\beta$ drops $1.161\to0.564$ as $\epsilon:1.0\to0.2$ (stronger cross-epoch memory under smearing). These are correctly tagged finite-volume `[diagnostic]` (see §3).

---

## 3. Report norm and epistemic rigor — **PASS**

**Command**
```
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B docs\step3_review_logs\reviewer_step3_doc_check.py
```
Exit code **0**.

- `docs/step3_lambda_nogo_theorem.md`: **cn_chars = 0** (regex `[\u4e00-\u9fff\u3000-\u303f\uff00-\uffef]`, includes CJK punctuation and fullwidth forms). Display + inline LaTeX present (416 `$`). **PASS**.
- Tag census: `[exact]`×4, `[conditional]`×4, `[diagnostic]`×4, `[open]`×2.
- **Theorem 3.1 is tagged `[conditional]`** and explicitly states its dependence on the 4D variance scaling $\mathrm{Var}(\tilde S_\epsilon^{(4)})=(1+r(\epsilon))g_{\mathrm{geom}}\Phi_4(\epsilon)\bar N^{3/2}$ with $1+r(\epsilon)=O(1)$ bounded in $(0,\infty)$. **PASS**.
- The nested-cone $\hat\beta(\epsilon)$ are explicitly labeled finite-volume (`N_bar_max = 4,000`) `[diagnostic]`, with extrapolation to $\bar N\to\infty$ flagged as requiring larger runs. **No finite-volume fit is promoted to an asymptotic theorem.** **PASS**.
- Open items honestly disclosed: the `mu_cut = 28` covariance tail bound and closed-form $r_\infty(\epsilon)$ remain `[open]`; the $1+r$ band is parameterized (not pinned) because Step 2 ensembles do not fix the asymptotic constant. **PASS**.

---

## 4. Figures and regression gating — **PASS**

**Commands and exit codes**
```
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -m pytest tests\test_step3_lambda_nogo.py -v   -> exit 0, 5 passed (2.10 s)
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -m pytest -q                                  -> exit 0, 47 passed (212.65 s)
```
**47/47** (42 Step-2 + 5 Step-3) confirmed. The five Step-3 tests cover lock-step algebra, three-region classification + $N^{1/20}$ boundary, $\ell_p/\ell_{\mathrm{Pl}}=\sqrt{8\pi}$, matter-era EoS, and nested-cone stem invariance.

**Figure validity and data consistency**
- `fig_phase_diagram_lk.pdf` (74540 B) and `fig_lambda_evolution.pdf` (54576 B): header `%PDF-1.4`, trailer `startxref … %%EOF` intact. **PASS**.
- Phase diagram: boundary $\ell_k^*\propto\bar N^{1/20}$ with $1+r\in[0.1,10]$ band, continuum line $\Delta S/\langle S\rangle=10^{-2}$, today marker at $\bar N_0\approx10^{240}$, $\ell_k^*\approx1.3\times10^{12}\ell_p$; panel (b) shows the lock-step pair and coarse $(\ell_p/\ell_k)^2$ suppression. Consistent with §1 numbers.
- Evolution figure: panel (a) nested-cone $\mathrm{Corr}$ vs variance ratio with fitted $\beta$ matching the CSV; panel (b) $\Omega_{\Lambda,\mathrm{eff}}(z)$ and inset $w_{\mathrm{eff}}$ with $w_{\mathrm{BDG}}\to-\tfrac12$, EP tracking. The plotted $\Omega_{\Lambda,\mathrm{BDG}}$ at $1+z\sim10^3$ is $\sim10^{-4}$, consistent with the data (and see Finding C re the doc text).
- Figure timestamps (14:17) are later than data timestamps (14:13–14:16); figures were regenerated from the archived CSV/JSON. **PASS**.

---

## Findings (genuine project issues; none overturns the no-go conclusion)

**Finding A — $O(1)$ normalization label ($\Lambda_{\mathrm{EP}}$ vs $\Lambda_{\mathrm{obs}}$).** The JSON key `local_delta_Lambda_over_Lambda_obs`, the doc tables, and the figure axes label the ratio $\delta\Lambda/\Lambda_{\mathrm{obs}}$, but the code normalizes to $\Lambda_{\mathrm{EP}}\equiv V_0^{-1/2}=1.5137\times10^{-52}\,\mathrm{m}^{-2}$, whereas $\Lambda_{\mathrm{obs}}=3\Omega_{\Lambda,0}(H_0/c)^2=1.0908\times10^{-52}\,\mathrm{m}^{-2}$. They differ by a factor $1.388$. Thus the quoted $5.54\times10^{61}$ is $\delta\Lambda/\Lambda_{\mathrm{EP}}$; the true $\delta\Lambda/\Lambda_{\mathrm{obs}}=7.68\times10^{61}$. Likewise the "fine-tuned $\delta\Lambda/\Lambda_{\mathrm{obs}}=1.0$ at $z=0$" is actually $\delta\Lambda/\Lambda_{\mathrm{EP}}=1.0$ (i.e. $\delta\Lambda/\Lambda_{\mathrm{obs}}=1.39$). This is an $O(1)$ labeling imprecision: it does not affect the 62-order catastrophe or the 12-order fine-tuning, but the label should read $\Lambda_{\mathrm{EP}}$ (or the $O(1)$ coefficient should be stated). Severity: minor.

**Finding B — doc benchmark transcription.** The doc table lists $V_0=4.362\times10^{103}\,\mathrm{m}^4$ and $\bar N_{0,\mathrm{Pl}}=6.392\times10^{242}$, while the archived JSON/CSV give $4.3643\times10^{103}$ and $6.3955\times10^{242}$ (rel. $\sim5\times10^{-4}$). The $\log_{10}$ values (240.005 / 242.806) are consistent. Minor rounding/transcription drift between doc prose and archive. Severity: minor.

**Finding C — incorrect recombination threshold claim (quantitative).** The doc (§3.2) states "$\Omega_{\Lambda,\mathrm{BDG}}$ collapses below $10^{-5}$ by recombination ($z\approx1100)$." Independent recomputation (module AND adaptive quad agree to 5 digits) gives $\Omega_{\Lambda,\mathrm{BDG}}(z=1100)=4.30\times10^{-5}$, i.e. **above** $10^{-5}$. The value crosses $10^{-5}$ only near $z\approx2700$ ($1.65\times10^{-5}$ at $z=2000$; $8.42\times10^{-6}$ at $z=3000$). The qualitative non-tracking conclusion is correct, but the specific "$<10^{-5}$ by $z\approx1100$" claim is wrong by a factor $\sim4$ in amplitude (and $\sim2.5$ in redshift). The figure itself plots the correct $\sim4\times10^{-5}$ at $z\approx1100$, so the defect is in the doc text only. Severity: moderate (a concrete numerical overstatement), easily fixed by correcting the sentence.

---

## 5. Reviewer self-corrections (disclosed for auditability; NOT project defects)

1. **Conformal-time volume element.** The reviewer's first $\eta_m$ check used $V(\eta)\propto\int\eta'^{3\alpha}(\eta-\eta')^3d\eta'$ (cosmic-time $a^3dt$), which failed for $\alpha=2$. The correct conformal-time element is $\sqrt{-g}\,d^4x=a^4\,d\eta\,d^3x$, giving $V(\eta)\propto\eta^{4\alpha+4}$ and $\eta_m=f^{1/(4\alpha+4)}$. With $a^4$ the check passes to $5.6\times10^{-16}$, confirming the **project code is correct**.
2. **Bootstrap reproduction tolerance.** The reviewer initially demanded bit-exact ($10^{-10}$) reproduction of $\hat\beta$/CI. Because the reviewer sums smeared pair weights in a different order than the project's `bincount`+`cumsum`, float rounding differs at $\sim10^{-9}$. Relaxing to $10^{-8}$ (still far below any statistical uncertainty) yields ALL PASS; the archive is genuinely reproducible from the seed.

Both corrections are in the final reviewer scripts; the initial FAILs were reviewer artifacts, not project failures.

---

## 6. Side-effect disclosure

No production source or data file was modified. All four `data/step3_*` timestamps remain at their original 14:13–14:16 values; figure timestamps remain 14:17. Reviewer activity was confined to read-only recomputation plus new files under `docs/step3_review_logs/` (verification scripts, logs, this report). The nested-cone script was NOT re-run (it would overwrite the archive); instead all 240 realizations were independently re-derived from the archived master seed.

---

## 7. Reproduction commands (all from project root)

```
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B docs\step3_review_logs\reviewer_step3_analytic_check.py
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B docs\step3_review_logs\reviewer_step3_nested_recompute.py
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -B docs\step3_review_logs\reviewer_step3_doc_check.py
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -m pytest tests\test_step3_lambda_nogo.py -v
& 'D:\Program Files (x86)\python-3.9.7\python.exe' -m pytest -q
```

**Final assessment: PASS with findings (A minor, B minor, C moderate).** The Step 3 analytic identities, nested-cone simulation, epistemic tagging, regression suite (47/47) and figures are all verified. The Dual-Crisis No-Go Theorem stands as a correctly `[conditional]` result; the three findings are documentation/labeling corrections that do not alter any order-of-magnitude conclusion.