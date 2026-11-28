# BDG Action Fluctuations & Cosmological Constant No-Go in 4D Causal Set Theory

Rigorous mathematical proofs, 45-digit outward-rounded interval-arithmetic certificates (`mpmath.iv` + `Interval64`), Monte Carlo diagnostics, and publication figures for the 4D Benincasa–Dowker–Glaser (BDG) action fluctuations on flat Minkowski causal diamonds, curved FLRW ($\Lambda$CDM + radiation, $dS_4$) past lightcones, and general 4D globally hyperbolic spacetimes.

---

## Key Certified Results

Epistemic tags used throughout this repository: `[exact]` (symbolic/rational identity), `[bound]` (rigorous inequality with outward-rounded interval certification), `[diagnostic]` (Monte Carlo / numerical quadrature), `[open]` (active research).

| Result | Status | Certified Value / Scope | Verification Script |
|---|---|---|---|
| **Total 4D Flat-Diamond Variance** | `[bound]` | $\mathrm{Var}(\tilde{S}) \ge 3.9\times 10^{-5}\,\varepsilon\Lambda^{3/2}$ for all $\Lambda > 0,\;\varepsilon \in (0,1]$ | `scripts/verify_bdg_identities.py` |
| **Small-Smearing Slope $\kappa_1(L) < 0$** | `[bound]` / `[exact]` | Certified on $(0,\; 25.0] \cup [1.500\times 10^6,\; \infty)$ ($L^3\kappa_1(L) \le -0.083265 < 0$ for all $L \ge 1.500\times 10^6$; remaining compact gap $4.78$ decades) | `scripts/task1_round14_kappa1_past_25.py`<br>`scripts/task1_round24_cert.py` |
| **Isolated Diagram Sign Structure** | `[bound]` / `[exact]` | $K(L,\varepsilon) < 0$ on $(0, 2.440936371]$; $J > \|E\|$ at high $L$; only spacelike $k=2$ carries $\Lambda^{3/2}\ln\Lambda$ ($J_2^{\mathrm{TL}}$ & $\sum_{k\ge 3} J_k$ strictly log-free); $c_2 \in [2.934\times 10^{-3},\; 2.084\times 10^3]$ | `scripts/task1_round7_k3_logfree_and_beta.py`<br>`scripts/task1_round10_c2_ultra_cert.py`<br>`scripts/task1_round11_tl_and_kappa1.py` |
| **Curved $\Lambda$CDM (+Radiation) Variance No-Go** | `[bound]` (**closed**) | Planck 2018 past lightcone: $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} \ge 4.2305\times 10^{-10}$, $\Lambda_0 \le 3.865\times 10^{12}$, $\delta\Lambda/\Lambda_{\mathrm{obs}} \ge 5.403\times 10^{55}$, $\ell_k^*/\ell_p \ge 1.4013\times 10^{11}$ | `scripts/parallel_p4_r3_cert.py` |
| **General 4D Globally Hyperbolic No-Go** | `[bound]` (**closed**) | Metric-tensor envelope $\|g-\eta\|_{\mathrm{op}}\le 0.005$ on $t_y-t_x \le \tau_0/8$: $c_{\mathrm{GH}} \ge 4.8586\times 10^{-8}$ | `scripts/parallel_p4_r3_cert.py` |
| **All-$\varepsilon$ 4D BDG Quantitative CLT** | `[bound]` / `[open]` | Flat 4D diamond Region I ($d_W \le 2.035\times 10^{-24}$) & Region III ($d_W \le 2.578\times 10^{-12}$); Curved $\Lambda$CDM Region I ($d_W \le 1.779\times 10^{-9}$); 3 audited proof gaps & curved Region III queued in Tracks 3–4 | `scripts/parallel_p4_r3_cert.py` |

---

## Repository Structure

```text
cst_bdg_fluctuations_lambda/
├── README.md                    # Project overview & reproduction guide
├── reproduce_paper.py           # One-click reproducibility runner (--mode fast / full)
├── paper/                       # LaTeX manuscript (main_paper_a.tex, main_paper_a.pdf)
├── src/                         # Core library (analytic kernels, Mecke integrators, sparse BDG, sprinkling)
├── scripts/                     # Self-contained certification, diagnostic, and figure-generation scripts
├── tests/                       # Pytest regression suite verifying core identities & certificates
├── docs/                        # Authoritative proofs, master report, and active parallel task briefs
│   ├── task1_final_report.md    # Master synthesis of all proven results, open work, and reproduction commands
│   ├── round24_pure_math_proofs.md   # Latest Task 1 proof (L_1 = 1.500e6)
│   ├── parallel_p4_r3_proofs.md      # Latest Track B proof (Curved No-Go & All-eps CLT)
│   ├── step1_analytic_derivation.md  # Step 1 analytic kernel derivations
│   ├── step2_results.md              # Step 2 large-N Monte Carlo & scaling results
│   ├── step3_lambda_nogo_theorem.md  # Step 3 cosmological constant No-Go analysis
│   └── tasks/                   # Active 4-track parallel pure-mathematics task briefs
├── data/                        # Reproducible CSV/JSON audit logs & Monte Carlo datasets
├── results/                     # Cached exact rational moments & JSON certificate summaries
├── figures/                     # Publication-ready PDF/PNG figures
└── archive/                     # Historical transitional rounds (R19–R23), old task briefs, & review logs
```

---

## Quick Start & Reproduction

Requires Python 3.9+ with `numpy`, `scipy`, `sympy`, `mpmath`, `matplotlib`, and `pytest`.

```bash
# 1. Run the full pytest regression suite
python -m pytest -q

# 2. Fast reproducibility gate (English-only doc audit, Step 1-3 diagnostics, figures, pytest; ~3 min)
python reproduce_paper.py --mode fast

# 3. Standalone 45-digit interval certificates (latest milestones)
python -u -B scripts/task1_round24_cert.py      # Semi-infinite tail L_1 = 1.500e6 (~90s)
python -u -B scripts/parallel_p4_r3_cert.py     # Curved LambdaCDM / GH No-Go & All-eps CLT (~120s)
```

---

## Active Research Roadmap (`docs/tasks/`)

Four independent, zero-conflict parallel tracks are queued for the next phase:
1. **Track 1 (`docs/tasks/task_track1_r25a_joint_cancellation.md`)**: Joint cancellation bounds for $\mathcal{E}_{00} + \mathcal{E}_{10}$ and $I_{01} - I_{11}$ targeting $L_1 \le 1.00\times 10^5$.
2. **Track 2 (`docs/tasks/task_track2_r25b_compact_bridge.md`)**: Bidirectional outward-rounded compact-slab bridge ($[25.0, 250.0+]$ upward and $[2.5\times 10^5, 1.5\times 10^6]$ downward).
3. **Track 3 (`docs/tasks/task_track3_p4_r4a_rigorous_clt_gaps.md`)**: Closure of the 3 audited CLT proof gaps (B-1 signed $\mathbb{E}[S_2]$ cancellation, B-2 $r^{-j/2}$ FLRW shell sum + distant-shell floor, B-3 Lemma P4-5 interior regime).
4. **Track 4 (`docs/tasks/task_track4_p4_r4b_curved_region3_and_p3.md`)**: 32–48 slab sharpening of $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}}$, closing curved $\Lambda$CDM Region III `g1_var < 1e-2`, and launching Task P3 (spacelike $k=2$ prefactor $c_2 \approx 0.530$).
