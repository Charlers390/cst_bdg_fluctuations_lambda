# Track 4 (Task B2) — Sharpening Curved $c_{\mathrm{cone}}$, Closing Curved Region III $d_W < 1$, & Task P3 Kickoff (Task P4-R4B)

## 0. Verified Baseline & Strategic Goal

This track is **100% independent of Track 3 (Task P4-R4A)** and has two high-impact pure-mathematics goals:
1. **Close the final `[open]` cell of Task P4**: In Round 3, Curved Planck 2018 $\Lambda$CDM Region III ($\ell_k^* \in [1.401\times 10^{11}, 1.47\times 10^{12}]\,\ell_p$) missed explicit $d_W < 1$ in the variance term `g1_var` by ONLY a factor of `231.2 – 2253.0` (`c_cone >= 4.230e-10`, `B_lab_4_cone` using a loose `64 * 225 * (2 * A_lab)^8` bound). Tightening `c_cone` by $\ge 20\times$ AND sharpening `B_lab_4` / `A_12_lab` by $\ge 150\times$ pushes `g1_var < 1e-2` across ALL of Region III!
2. **Launch Independent Task P3 (Spacelike $k=2$ Exact Prefactor $c_2 \approx 0.530$)**: Begin the next major open pure-math problem of the paper — pinning the exact integral representation and certified strict positive lower bound for the spacelike $k=2$ asymptotic prefactor $c_2$.

---

## 1. Detailed Work Packages (Strict Priority Order)

### Work Package 1 (Sharpening Theorem P4-1a & P4-1b): $\ge 20\times$ Compression of $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}}$ & $c_{\mathrm{GH}}$

1. Upgrade the 12-slab Planck 2018 $\Lambda$CDM (+radiation $\Omega_{r,0} = 9.15\times 10^{-5}$) variance lower bound ($c_{\mathrm{cone}} \ge 4.23049598115\times 10^{-10}$) using:
   - An adaptive **32–48 slab** disjoint union partition in conformal time $\eta$;
   - Optimal slab-dependent $(\lambda_a, \lambda_b)$ windows (instead of a single fixed $(7.5, 11.5)$);
   - Tighter 45-digit `mpmath.iv` enclosures of $a(\eta)$ and $V_{\mathrm{tot}}$.
   - **Target**: Certify **$c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} \ge 1.0\times 10^{-8}$** ($\ge 23\times$ tighter than Round 3!), and report the resulting tightened $\Lambda_0$ and $\ell_k^*/\ell_p$ bounds.
2. Similarly optimize Theorem P4-1b ($c_{\mathrm{GH}}$ on general 4D globally hyperbolic spacetimes) by optimizing $(\lambda_a, \lambda_b)$ and the metric envelope parameters, aiming for $c_{\mathrm{GH}} \ge 5\times 10^{-7}$ ($\ge 10\times$ tighter than `4.859e-8`).

### Work Package 2 (Sharpening $I_{12}$ & $B_{\mathrm{lab},4}$): $\ge 150\times$ Reduction in `g1_var`

In Round 3, `g1_var` scales as `(B_lab_4_cone)^{1/2} / c_cone`, and `B_lab_4` was dominated by `64 * 225 * Mt2^4 * A_12_lab^4` where `A_12_lab = (2 * A_lab)^2 / 2`!
1. **Direct coupled $(u, v)$ bound for $I_{12}(x, z; \beta)$**: Instead of bounding $I_{12}$ by squaring `2 * A_lab(beta)` (which wastes a factor of $4\times$ in `A_12_lab` $\implies 256\times$ in `A_12_lab^4` $\implies 16\times$ in `g1_var`!), derive a tighter direct bound on $I_{12}(x, z; \beta)$ (preserving the optimal decay exponent $\beta$ without halving it to $\beta/2$ on both factors, or optimizing the split $\beta = \alpha \beta + (1-\alpha)\beta$).
2. **Optimize the decay parameter $c_0 \in (0, 1)$**: Round 3 fixed $c_0 = 1/2$ arbitrarily. Optimize $c_0$ to minimize `Mt2(c_0)^2 * A_12_lab(c_0)^2` (since $\tilde{M}_2(c_0)$ decreases rapidly as $c_0 \to 1^-$ while $\tilde{c}(c_0) = 1 - e^{-c_0}$ increases!).
3. **Exact $m=4$ cluster-count sharpening**: Refine the `64 * 225` prefactor in $B_{\mathrm{lab},4}$ by tightening the Minkowski/triangle inequality $(a+b+c+d)^4$ weights (using Hölder with optimal weights $w_i$ instead of uniform $4^3 = 64$, since the `Mt2 * A_12_lab` term dominates by $10^6\times$ over the `Mt1 * A_lab` term — weighted Hölder alone cuts `64` down to `~1.01`, a **$64\times$** reduction in `B_lab_4` $\implies$ **$8\times$** reduction in `g1_var` for free!!).
4. **Target**: Combine Work Packages 1 & 2 to certify **`g1_var < 1.0e-2`** (and explicit $d_W < 10^{-2}, d_K < 10^{-1}$ assuming the $O(\epsilon^{1/2})$ mean bound from Track 3, clearly tagged!) across **ALL of Region III** ($\ell_k^* \in [1.401\times 10^{11}, 1.47\times 10^{12}]\,\ell_p$) on the **curved Planck 2018 $\Lambda$CDM past lightcone**!

### Work Package 3 (Independent Kickoff of Task P3): Spacelike $k=2$ Exact Prefactor $c_2 \approx 0.530$

Begin the next independent pure-mathematics theorem of the project:
1. Write down the exact integral representation (`[exact]`) of the 4D spacelike $k=2$ asymptotic variance prefactor $c_2$ (from the 4D BDG action covariance at spacelike separation).
2. Compute $c_2$ to **12+ verified decimal digits** (`[diagnostic]`) using high-precision `mpmath` / Gauss–Legendre quadrature, verifying agreement with the literature value $\approx 0.530$.
3. Prove a first **45-digit `mpmath.iv` certified strict positive lower bound** $c_2 \ge c_{2,\mathrm{lb}} > 0$ (`[bound]`) by restricting to a clean positive-integrand subdomain (or exact sign-definite decomposition), setting up Task P3 for full tight bracketing in the next round.

---

## 2. Hard Invariants & File Isolation

- **Zero unproved steps**: All certified inequalities in 45-digit `mpmath.iv`, zero hardcoded fudge tolerances.
- **Strict file isolation** (do NOT modify any `round25*`, `task1_*`, or `parallel_p4_r4a_*` files):
  - Proofs & report: `docs/parallel_p4_r4b_curved_region3_proofs.md` (**strictly English + LaTeX, `cn_chars = 0`**).
  - Certification script: `scripts/parallel_p4_r4b_curved_region3_cert.py` (deterministic, runtime $\le 3$ minutes).
- **Epistemic discipline**: Tag every result with `[exact]`, `[bound]`, `[diagnostic]`, or `[open]`.
