# Parallel Pure-Mathematics Task Brief (Track B, Round 3 — Task P4-R3): Curved-Cone CLT Numerator Proof, Exact Bipartite Forest Constants, and All-$\epsilon$ Quantitative CLT Across Region III ($\ell_k = \ell_k^*$)

**Repository**: `D:\cst_bdg_fluctuations_lambda`  
**Environment**: Windows PowerShell 5 (use `;`, NOT `&&`); Python interpreter: `& 'D:\Program Files (x86)\python-3.9.7\python.exe'` (`numpy`, `scipy`, `sympy`, `mpmath`, `pytest`, 16 CPU cores).  
**Parallel Isolation Contract**: Remain **100% decoupled from Task 1 Rounds 23–24**. Do **NOT** touch any `round23_*`, `round24_*`, `task1_round23_*`, or `task1_round24_*` files. Write deliverables **exclusively** to:
- `docs/parallel_p4_curved_and_clt_proofs.md` (strictly English + LaTeX, `cn_chars = 0`), and
- `scripts/parallel_p4_curved_and_clt_cert.py` (in `scripts/`, zero `.py` files in `docs/`).

---

## 1. Independent Audit Verdict on Track B Round 2

Track B Round 2 (`parallel_p4_curved_and_clt_proofs (1).md` & `parallel_p4_curved_and_clt_cert (1).py`) executed cleanly in `5.77s` with `cn_chars = 0`:

1. **Part 1 (Lemma P4-0, Lemma P4-1, Multi-Slab Theorem P4-1a, and Fixed Theorem P4-1b) — 100% PASSED & CLOSED (`[exact]` / `[bound]`)**:
   - The double-chord convex combination and 12-slab disjoint union on Planck 2018 $\Lambda$CDM (+radiation $\Omega_{r,0} = 9.15\times 10^{-5}$) rigorously certify $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}} \ge 4.23049598115\times 10^{-10}$ ($2.62\times 10^6\times$ stronger than R1), $\Lambda_0 \le 3.8650245\times 10^{12}$, and $\ell_k^*/\ell_p \ge 1.40128\times 10^{11}$ (within $3.14\times$ of flat-diamond Theorem 3.2!).
   - Bugs B1 ($t_y - t_x \le \tau_0/8$) and B2 ($\|g-\eta\|_{\mathrm{op}} \le \varepsilon_g$ + exact shift $e^{+\Delta\lambda_{\mathrm{shift}}}$) in Theorem P4-1b are completely closed ($c_{\mathrm{GH}} \ge 4.858565\times 10^{-8}$).
2. **Part 2 (Theorem P4-2 & Corollary P4-2a) — Core Lab-Separation Proof Architecture & Adversarial MC PASSED, 4 Surgical Gaps Identified in Explicit Constants**:
   - **Gap G1 (Curved $\Lambda$CDM CLT Numerators — Lines 741–745 of Script)**: The script computed `C_g1_num`, `C_g2_num`, `C_g3_num` for the **flat 4D Minkowski diamond** ($a(\eta)\equiv 1, H=1, V=2\pi/3$) and divided those flat-diamond numerators directly by $c_{\mathrm{cone}}^{\Lambda\mathrm{CDM}}$ without proving the curved conformal $a(\eta)^4$-weighted numerator constants on the Planck 2018 $\Lambda$CDM past lightcone ($H_0\eta_0 \approx 3.18$, $a(0) = 0$)!
   - **Gap G2 (Unproved Hardcoded `M_mean = 200` — Line 727 of Script)**: Line 727 plugged `iv.mpf(200)**4` into `K_Dx4` for $|\mathbb{E}[D_x F]| \le M_{\mathrm{mean}}\Lambda^{1/4}$ without deriving or certifying `M_mean` in `mpmath.iv`!
   - **Gap G3 (Bipartite Partition Count `105` vs `225` & Spanning-Forest Pruning for $|\Sigma_{+-}|^4$)**: Independent partitions of $(u_1,u_2,u_3,u_4) \in \Phi_-^4$ and $(v_1,v_2,v_3,v_4) \in \Phi_+^4$ have $B_4 \times B_4 = 15 \times 15 = 225$ incidence patterns (not `105`), and shared-vertex connected components require a 4-line bipartite spanning-forest leaf-pruning lemma showing every component on $(j_u, j_v)$ vertices bounds by $I_{12} \cdot B_{I_1}^{j_u + j_v - 2}$ (total exponent $\sum_C (|V(C)| - 1) \le 4$).
   - **Gap G4 (Explicit Derivation of $I_{12}(x,z;\beta)$ & Spacelike $x \parallel z$ Lab Bound)**: Line 345 stated the bounds on $I_{12}(x,z;\beta)$ and spacelike $x \parallel z$ in one sentence without writing out the explicit $(\delta_1, \delta_2, \vec{\theta}_1, \vec{\theta}_2)$ integral proof.

---

## 2. Priority 1 (Mandatory Rigor Closure): Close Gaps G1–G4 in Theorem P4-2 (`[bound]`)

1. **Close Gap G3 & Gap G4 (Exact Combinatorics & Explicit $I_{12}$ / Spacelike Proofs)**:
   - Replace `105` by `225` ($= 15^2$; for $m=2$, $2^2 = 4 \le 7$) and write out the 4-line bipartite spanning-forest leaf-pruning lemma (using $\sup_{u_1 \prec x} I_1(u_1, z; \beta) \le B_{I_1}(x, z; \beta)$ since $t_z - t_{u_1} > \Delta t$ and $\lambda(u_1, z) > \lambda(x, z)$).
   - Write out the explicit integral proof bounding $I_{12}(x, z; \beta)$ on $\{x \prec z\}$ and $\{x \parallel z\}$ (note: in $(r_1, \delta_1, \vec{\theta}_1, r_2, \delta_2, \vec{\theta}_2)$ coordinates around a null ray, $(\Delta t + r_1 + r_2)(r_1\theta_1^2 + r_2\theta_2^2) - |r_1\vec{\theta}_1 + r_2\vec{\theta}_2|^2 = \Delta t(r_1\theta_1^2 + r_2\theta_2^2) + r_1 r_2|\vec{\theta}_1 - \vec{\theta}_2|^2 \ge \Delta t(r_1\theta_1^2 + r_2\theta_2^2)$, or prove your exact closed-form upper bound step by step and verify it numerically against direct quadrature of $I_{12}$!).
2. **Close Gap G2 (Certify `M_mean` Explicitly in `mpmath.iv` — Zero Hardcoded Numbers!)**:
   - Prove an explicit upper bound $|\mathbb{E}[D_x F]| \le M_{\mathrm{mean}}(\epsilon)\,\Lambda^{1/4}$ (or $O(\epsilon^{1/2})$ on the flat 4D diamond, where $\mathbb{E}[S_1^\pm(x)]$ and $\mathbb{E}[S_2(x)]$ can be bounded explicitly!) and compute `M_mean` strictly in 45-digit `mpmath.iv`.
3. **Close Gap G1 (Dedicated Curved-Cone CLT Numerators on Planck 2018 $\Lambda$CDM Past Lightcone)**:
   - On the conformally flat past lightcone $\mathcal{M} = J^-(p_0) \cap \{\eta \ge 0\}$ with $\mathrm{d}\mu_g(z) = \rho\,a(\eta_z)^4\,\mathrm{d}^4 z$ and $0 \le a(\eta) \le 1$, **do NOT copy the flat-diamond numerators blindly**!
   - Instead, prove dedicated upper bounds $C_{g_1,\mathrm{cone}}, C_{g_2,\mathrm{cone}}, C_{g_3,\mathrm{cone}}$ on $\mathcal{M}$:
     - **Key hint for taming $a(\eta) \to 0$ and curved $|\mathbb{E}[D_x F]|$**:
       Notice that Last–Peccati–Schulte Theorem 1.1 integrates over $x, y, z$ with respect to $\mathrm{d}\mu_g = \rho\,a(\eta)^4\,\mathrm{d}^4 x$ (it does **NOT** require $\sup_{x \in \mathcal{M}}$!). Even simpler: split $\mathcal{M}$ at an early conformal cutoff $\eta_{\mathrm{cut}}$ (or redshift $z_{\mathrm{cut}}$) or bound $\lambda_g(p, q)$ below on $[\eta_{\mathrm{cut}}, \eta_0]$ by $a(\eta_{\mathrm{cut}})^4 \lambda_\eta(p, q)$ while bounding the tiny early-universe region $\{\eta < \eta_{\mathrm{cut}}\}$ using its tiny $\mu_g$-measure $\int_0^{\eta_{\mathrm{cut}}} a(\eta)^4\,\mathrm{d}\eta$!
     - Also check $|\mathbb{E}[D_x F]|$ on the curved cone carefully: unlike the flat diamond, on a curved cone $a(\eta)$ varies with $\eta$, so $\mathbb{E}[S_1^\pm(x)]$ and $\mathbb{E}[S_2(x)]$ only cancel the leading flat-space $\Lambda^{1/2}$ term if expanded around $a(\eta_x)$! Prove explicitly that expanding $a(\eta_v)^4 = a(\eta_x)^4 + (a(\eta_v)^4 - a(\eta_x)^4)$ (using $|a(\eta_v)^4 - a(\eta_x)^4| \le L_{a^4}|\eta_v - \eta_x|$, where $|\eta_v - \eta_x|\tau^3 \cdot \tau^{-2} = \tau^2$ reduces the $\Lambda^{1/2}$ divergence to $O(\Lambda^{1/4})$!) keeps $|\mathbb{E}[D_x F]| = O(\Lambda^{1/4}\ln\Lambda)$ on the curved cone, and certify the exact curved-cone constant in 45-digit `mpmath.iv`!

---

## 3. Priority 2 (Flagship Extension): All-$\epsilon$ Quantitative CLT Across the Entire Phase Diagram — Including Region III ($\ell_k = \ell_k^*$) (`[bound]`)

In Step 3 (`docs/step3_lambda_nogo_theorem.md` §2 & §4.5), the fine-tuned boundary line (**Region III**) sits at $\ell_k^* \approx 1.2\times 10^{12}\,\ell_p$, where the smearing parameter is **$\epsilon_* = (\ell_p / \ell_k^*)^4 \approx 4.8\times 10^{-49} \ll 1$** (while $\Lambda_* = \epsilon_* \bar{N}_0 \approx 4.9\times 10^{191} \gg \Lambda_0$!).
Round 2 certified explicit $C_{\mathrm{CLT}}$ only at $\epsilon = 1$.

**Deliver Theorem P4-3 (`[bound]` — Explicit All-$\epsilon$ Quantitative 4D BDG CLT & Region III Gaussianity)**:
1. Prove explicit formulas for $M_0(\epsilon), M_1(\epsilon), M_2(\epsilon)$ valid for **all** $\epsilon \in (0, 1]$:
   - Using $\binom{n}{k}\big(\frac{\epsilon}{1-\epsilon}\big)^k (1-\epsilon)^n \le \frac{(\epsilon n)^k}{k!} e^{-\epsilon n}$, show that for all $\epsilon \in (0, 1]$ and $n \ge 0$:
     $$|\Delta^k f_\epsilon^{(4)}(n)| \le \widetilde{M}_k\,\epsilon^{3/2+k}\,e^{-\frac{1}{2}\epsilon n} \qquad (k = 0, 1, 2)$$
     with **universal $\epsilon$-independent constants $\widetilde{M}_0, \widetilde{M}_1, \widetilde{M}_2$** certified in 45-digit `mpmath.iv`!
   - Also prove for all $\epsilon \in (0, 1]$ that $\frac{1 - e^{-\frac{1}{2}\epsilon}}{\epsilon} \ge 1 - e^{-1/2} = \tilde{c}_0$ by concavity of $1 - e^{-x}$!
2. Track every power of $\epsilon$ through Steps 1–5 of Theorem P4-2 (with $\sigma^2 \ge c\,\epsilon^{5/2}\bar{N}^{3/2} = c\,\epsilon\,\Lambda^{3/2}$):
   - Determine the **exact exponent $q_i$ of $\epsilon$** in $C_i(\epsilon) = \overline{C}_i\,\epsilon^{q_i}$ ($i = 1, 2, 3$) on both the flat 4D diamond and curved Planck 2018 $\Lambda$CDM past lightcone!
   - Evaluate the certified upper bounds on $d_W(\widehat{S}_{\epsilon_*}^{(4)}, \mathcal{N}(0, 1))$ and $d_K(\widehat{S}_{\epsilon_*}^{(4)}, \mathcal{N}(0, 1))$ **right on the Region III boundary scale $\ell_k^* / \ell_p \in [1.40\times 10^{11},\; 1.47\times 10^{12}]$ at $\bar{N}_0 = 1.0125\times 10^{240}$**!
   - Verify whether $d_W \ll 10^{-10}$ holds even at $\epsilon_* \sim 10^{-49}$ (e.g., if $\gamma_1 \propto \epsilon^0 \Lambda_*^{-1/4}(\ln\Lambda_*)^{7/2}$ or $\epsilon^{-1/2}\Lambda_*^{-1/4}(\ln\Lambda_*)^{7/2} = (\epsilon_*^3\bar{N}_0)^{-1/4}(\ln\Lambda_*)^{7/2} \sim (10^{93})^{-1/4} \sim 10^{-23} \ll 1$!), thereby proving **unconditional Gaussianity & Loophole 2 No-Go across BOTH Region I ($\epsilon=1$) AND Region III ($\ell_k = \ell_k^*$) simultaneously**!

---

## 4. Priority 3: Manuscript Drop-In Summary Table (`[exact]` / `[bound]`)

Add a concise final section (§4 of `docs/parallel_p4_curved_and_clt_proofs.md`) containing a drop-in replacement table mapping every upgraded Step 2 / Step 3 claim (`Theorem 3.1`, `Theorem 3.3`, `Theorem 3.5`, and Step 2 CLT) from its prior `[conditional]`/`[diagnostic]` status to its new `[bound]` theorem number and certified 45-digit constant, ready for direct integration into the main manuscript once Task 1 Round 24 completes.

---

## 5. Deliverables Checklist

- Updated `docs/parallel_p4_curved_and_clt_proofs.md` (`cn_chars = 0`) with complete proofs of Gaps G1–G4 closure, all-$\epsilon$ Theorem P4-3, Region III evaluation, and §4 drop-in table.
- Self-contained `scripts/parallel_p4_curved_and_clt_cert.py` (in `scripts/`, zero `.py` files in `docs/`) certifying all constants in 45-digit `mpmath.iv` + numerical quadrature cross-check of the $I_{12}$ bound + multi-$\epsilon$ (`eps in {0.1, 0.5, 1.0}`) adversarial checks.
