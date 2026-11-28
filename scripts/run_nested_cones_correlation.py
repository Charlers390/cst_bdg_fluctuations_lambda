"""
Step 3 (Tasks 3.1 & 3.2):
  1. Compute exact Step 3 cosmic phase-diagram benchmarks and flat Lambda-CDM
     past-lightcone 4-volume evolution -> data/step3_lambda_nogo_summary.json,
     data/step3_lcdm_evolution.csv.
  2. Measure temporal autocorrelation of the 4D BDG action tilde{S}_eps(eta_m)
     across nested past lightcones J^-(eta_1) subset ... subset J^-(eta_K) along
     the same observer worldline for Minkowski (alpha=0) and FLRW matter-dominated
     (alpha=2) cones at eps in {1.0, 0.5, 0.2} -> data/step3_nested_cones_correlation.csv,
     data/step3_nested_cones_fits.csv.
"""

from __future__ import annotations

import csv
import json
import math
import pathlib
import sys
import time
from typing import Dict, List

import numpy as np
from scipy import optimize

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.analytic_kernels import f_smeared, get_bdg_coefficients
from src.lambda_phase_diagram import (
    compute_lcdm_past_cone_evolution,
    summarize_cosmic_benchmark,
)
from src.sprinkling_engine import (
    build_causal_matrix,
    count_intervals_sgemm,
    sprinkle_4d_cone,
)


def compute_nested_cone_actions(
    n_bar_max: float,
    alpha: float,
    vol_fracs: np.ndarray,
    eps_list: List[float],
    M: int,
    master_seed: int,
) -> Dict[float, np.ndarray]:
    """
    Sprinkle M realizations into a 4D past lightcone J^-(L=1, 0) with scale factor
    a(eta) = eta^alpha and evaluate tilde{S}_eps(eta_m) on all nested sub-cones
    J^-(eta_m, 0) where V(eta_m) / V(1) = vol_fracs[m] (so eta_m = vol_fracs[m]^{1/(4*alpha+4)}).

    Stem invariance: every Alexandrov interval I(y, x) with y, x in J^-(eta_m, 0)
    lies entirely inside J^-(eta_m, 0), so n_sub(y, x) == n_full(y, x) identically.
    """
    eta_cuts = vol_fracs ** (1.0 / (4.0 * alpha + 4.0))
    K = len(vol_fracs)
    # Precompute smeared BDG weight lookup tables up to n_max = 12000
    n_lut_max = int(n_bar_max * 2.5) + 100
    a_n_map: Dict[float, float] = {}
    w_lut_map: Dict[float, np.ndarray] = {}
    n_idx = np.arange(n_lut_max, dtype=int)
    for eps in eps_list:
        a_n, _ = get_bdg_coefficients(4, eps)
        a_n_map[eps] = a_n
        # f_smeared(n, 4, eps) returns f_eps^{(4)}(n)
        w_lut_map[eps] = np.asarray(f_smeared(n_idx, 4, eps), dtype=float)

    actions: Dict[float, np.ndarray] = {eps: np.zeros((M, K), dtype=np.float64) for eps in eps_list}
    counts_N = np.zeros((M, K), dtype=np.int64)

    alpha_id = int(round(alpha * 10))
    for rep in range(M):
        seed = int(np.random.SeedSequence([master_seed, alpha_id, rep]).generate_state(1, dtype=np.uint32)[0])
        rng = np.random.default_rng(seed)
        sample = sprinkle_4d_cone(n_bar=n_bar_max, L=1.0, alpha=alpha, rng=rng, fixed_n=False)
        coords = sample.coords
        N = sample.N
        if N == 0:
            continue

        # Lightcone arrival time tau_arr = eta + r: point is inside J^-(eta_m, 0) iff eta + r <= eta_m
        r = np.sqrt(coords[:, 1] ** 2 + coords[:, 2] ** 2 + coords[:, 3] ** 2)
        tau_arr = coords[:, 0] + r

        C = build_causal_matrix(coords)
        rows, cols, n_vals = count_intervals_sgemm(C)
        # Pair (i, j) with i < j lies inside J^-(eta_m, 0) iff its future endpoint j does,
        # because J^-(eta_m, 0) is a past set (stem): tau_arr[i] <= tau_arr[j] automatically!
        pair_tau = tau_arr[cols]

        # Assign each point and each causal pair to its earliest containing sub-cone bin
        pt_bin = np.searchsorted(eta_cuts, tau_arr, side="left")
        pair_bin = np.searchsorted(eta_cuts, pair_tau, side="left")

        # Point counts per sub-cone (cumulative sum over bins 0..K-1)
        pt_hist = np.bincount(np.clip(pt_bin, 0, K), minlength=K + 1)[:K]
        N_cum = np.cumsum(pt_hist)
        counts_N[rep, :] = N_cum

        valid_pairs = pair_bin < K
        pb = pair_bin[valid_pairs]
        nv = n_vals[valid_pairs]

        for eps in eps_list:
            w_lut = w_lut_map[eps]
            if nv.size > 0 and int(np.max(nv)) >= len(w_lut):
                w_pair = np.asarray(f_smeared(nv, 4, eps), dtype=float)
            else:
                w_pair = w_lut[nv] if nv.size > 0 else np.empty(0, dtype=float)
            f_hist = np.bincount(pb, weights=w_pair, minlength=K)[:K]
            F_cum = np.cumsum(f_hist)
            actions[eps][rep, :] = a_n_map[eps] * N_cum + F_cum

    return actions


def fit_memory_exponent(
    S_mat: np.ndarray,
    vol_fracs: np.ndarray,
    n_boot: int = 1000,
    boot_seed: int = 20261126,
) -> Dict[str, object]:
    """
    Fit Corr(S_i, S_j) = (Var(S_i) / Var(S_j))^{beta / 2} for all i < j,
    plus Corr(S_i, S_j) = (V_i / V_j)^gamma, with bootstrap 95% confidence intervals.
    """
    M, K = S_mat.shape

    def _fit_once(mat: np.ndarray):
        vars_k = np.var(mat, axis=0, ddof=1)
        corr = np.corrcoef(mat, rowvar=False)
        vr_list, vf_list, c_list = [], [], []
        for i in range(K):
            for j in range(i + 1, K):
                if vars_k[i] > 0 and vars_k[j] > 0:
                    vr_list.append(vars_k[i] / vars_k[j])
                    vf_list.append(vol_fracs[i] / vol_fracs[j])
                    c_list.append(corr[i, j])
        vr = np.asarray(vr_list)
        vf = np.asarray(vf_list)
        cc = np.asarray(c_list)
        # Nonlinear least squares for beta in corr = vr^{beta/2}
        res_b = optimize.least_squares(lambda b: (vr ** (0.5 * b[0])) - cc, x0=[1.0], bounds=(0.0, 4.0))
        res_g = optimize.least_squares(lambda g: (vf ** g[0]) - cc, x0=[0.75], bounds=(0.0, 4.0))
        return float(res_b.x[0]), float(res_g.x[0]), vars_k, corr

    beta_hat, gamma_hat, vars_hat, corr_hat = _fit_once(S_mat)
    rng = np.random.default_rng(boot_seed)
    betas = np.empty(n_boot)
    gammas = np.empty(n_boot)
    for b in range(n_boot):
        idx = rng.integers(0, M, size=M)
        betas[b], gammas[b], _, _ = _fit_once(S_mat[idx, :])

    return {
        "beta": beta_hat,
        "beta_se": float(np.std(betas, ddof=1)),
        "beta_ci95_low": float(np.quantile(betas, 0.025)),
        "beta_ci95_high": float(np.quantile(betas, 0.975)),
        "gamma_vol": gamma_hat,
        "gamma_se": float(np.std(gammas, ddof=1)),
        "gamma_ci95_low": float(np.quantile(gammas, 0.025)),
        "gamma_ci95_high": float(np.quantile(gammas, 0.975)),
        "vars": vars_hat,
        "corr": corr_hat,
    }


def main() -> None:
    t0 = time.perf_counter()
    data_dir = ROOT / "data"
    data_dir.mkdir(parents=True, exist_ok=True)

    # ------------------------------------------------------------------
    # 1. Cosmic Phase-Diagram Benchmark & Exact Flat Lambda-CDM Evolution
    # ------------------------------------------------------------------
    print("=== 1. Computing Step 3 Cosmic Benchmarks & Flat Lambda-CDM Evolution ===")
    bench = summarize_cosmic_benchmark(one_plus_r=1.25)
    evo = compute_lcdm_past_cone_evolution(one_plus_r=1.25)

    evo_csv = data_dir / "step3_lcdm_evolution.csv"
    with evo_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow([
            "z", "E_z", "H_inv_m", "V_m4", "N_bar",
            "Omega_L_EP", "Omega_L_BDG", "w_eff_EP", "w_eff_BDG",
            "delta_Lambda_BDG_m2", "lk_over_l_tuned",
        ])
        for i in range(len(evo["z"])):
            w.writerow([
                f"{evo['z'][i]:.8e}", f"{evo['E_z'][i]:.8e}", f"{evo['H_inv_m'][i]:.8e}",
                f"{evo['V_m4'][i]:.8e}", f"{evo['N_bar'][i]:.8e}",
                f"{evo['Omega_L_EP'][i]:.8e}", f"{evo['Omega_L_BDG'][i]:.8e}",
                f"{evo['w_eff_EP'][i]:.6f}", f"{evo['w_eff_BDG'][i]:.6f}",
                f"{evo['delta_Lambda_BDG_m2'][i]:.8e}", f"{evo['lk_over_l_tuned'][i]:.8e}",
            ])
    print(f"  log10(N0_reduced) = {bench['log10_N0_reduced_lp']:.3f}, log10(N0_unreduced) = {bench['log10_N0_unreduced_lPl']:.3f}")
    print(f"  Local (l_k=l): delta_Lambda / Lambda_obs = {bench['local_delta_Lambda_over_Lambda_obs']:.3e} (10^{bench['log10_local_delta_Lambda_over_Lambda_obs']:.2f})")
    print(f"  Fine-tuned l_k^* / l_p = {bench['lk_crit_over_lp']:.3e} [{bench['lk_crit_over_lp_band_low']:.3e}, {bench['lk_crit_over_lp_band_high']:.3e}] ({bench['lk_crit_m']:.3e} m)")
    print(f"  At fine-tuned l_k^*: Delta S / <S> = {bench['tuned_delta_S_over_S_mean']:.4f}, coarse delta_Lambda / Lambda_obs = {bench['tuned_coarse_delta_Lambda_over_Lambda_obs']:.3e}")
    print(f"  Matter-era (z=10) w_eff: BDG = {bench['w_eff_BDG_z10']:.4f}, EP = {bench['w_eff_EP_z10']:.4f}")

    # ------------------------------------------------------------------
    # 2. Nested Past-Lightcone Temporal Autocorrelation (alpha=0, 2)
    # ------------------------------------------------------------------
    print("\n=== 2. Running 4D Nested Past-Lightcone Temporal Autocorrelation (M=120, N_bar_max=4000) ===")
    vol_fracs = np.array([0.10, 0.20, 0.35, 0.50, 0.70, 0.85, 1.00], dtype=float)
    eps_list = [1.0, 0.5, 0.2]
    n_bar_max = 4000.0
    M = 120

    pair_rows = []
    fit_rows = []
    fit_summary: Dict[str, Dict[str, object]] = {}

    for geom_name, alpha in [("cone_4d", 0.0), ("flrw_cone_4d_alpha2", 2.0)]:
        tg = time.perf_counter()
        actions = compute_nested_cone_actions(
            n_bar_max=n_bar_max,
            alpha=alpha,
            vol_fracs=vol_fracs,
            eps_list=eps_list,
            M=M,
            master_seed=20261126,
        )
        elapsed_g = time.perf_counter() - tg
        fit_summary[geom_name] = {}
        for eps in eps_list:
            res = fit_memory_exponent(actions[eps], vol_fracs, n_boot=1000, boot_seed=20261126 + int(round(eps * 100)) + int(round(alpha * 10)))
            fit_summary[geom_name][f"eps_{eps:g}"] = {
                "beta": res["beta"],
                "beta_se": res["beta_se"],
                "beta_ci95": [res["beta_ci95_low"], res["beta_ci95_high"]],
                "gamma_vol": res["gamma_vol"],
                "gamma_se": res["gamma_se"],
                "gamma_ci95": [res["gamma_ci95_low"], res["gamma_ci95_high"]],
            }
            fit_rows.append({
                "geometry": geom_name,
                "alpha": alpha,
                "eps": eps,
                "n_bar_max": n_bar_max,
                "M": M,
                "beta": res["beta"],
                "beta_se": res["beta_se"],
                "beta_ci95_low": res["beta_ci95_low"],
                "beta_ci95_high": res["beta_ci95_high"],
                "gamma_vol": res["gamma_vol"],
                "gamma_se": res["gamma_se"],
                "gamma_ci95_low": res["gamma_ci95_low"],
                "gamma_ci95_high": res["gamma_ci95_high"],
            })
            print(
                f"  [{geom_name:20s} eps={eps:3.1f} {elapsed_g:5.1f}s] "
                f"beta = {res['beta']:.3f} +/- {res['beta_se']:.3f} "
                f"(95% CI [{res['beta_ci95_low']:.3f}, {res['beta_ci95_high']:.3f}]) | "
                f"gamma_V = {res['gamma_vol']:.3f}"
            )
            vars_k = res["vars"]
            corr_k = res["corr"]
            K = len(vol_fracs)
            for i in range(K):
                for j in range(i + 1, K):
                    pair_rows.append({
                        "geometry": geom_name,
                        "alpha": alpha,
                        "eps": eps,
                        "i": i,
                        "j": j,
                        "vol_frac_i": vol_fracs[i],
                        "vol_frac_j": vol_fracs[j],
                        "vol_ratio": vol_fracs[i] / vol_fracs[j],
                        "var_i": vars_k[i],
                        "var_j": vars_k[j],
                        "var_ratio": vars_k[i] / vars_k[j],
                        "corr_ij": corr_k[i, j],
                    })

    pair_csv = data_dir / "step3_nested_cones_correlation.csv"
    with pair_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(pair_rows[0].keys()))
        w.writeheader()
        w.writerows(pair_rows)

    fit_csv = data_dir / "step3_nested_cones_fits.csv"
    with fit_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(fit_rows[0].keys()))
        w.writeheader()
        w.writerows(fit_rows)

    summary_json = data_dir / "step3_lambda_nogo_summary.json"
    summary_payload = {
        "cosmic_benchmark": bench,
        "nested_cones_fits": fit_summary,
        "elapsed_s": time.perf_counter() - t0,
    }
    summary_json.write_text(json.dumps(summary_payload, indent=2) + "\n", encoding="utf-8")
    print(f"\nCompleted Step 3 computation in {time.perf_counter() - t0:.1f}s -> {summary_json}")


if __name__ == "__main__":
    main()
