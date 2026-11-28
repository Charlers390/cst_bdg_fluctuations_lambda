"""Step 2 Referee-Proofing Diagnostics (100% grounded in archived Step 2 datasets).

Computes and saves to data/step2_referee_diagnostics.json:
1. Bulk vs. curvature vs. null-boundary fractional shifts across all 5 geometries up to N_bar = 10^8.
2. MYZ 6-term cancellation ratio and 2,000-resample bootstrap 95% CIs + skewness/kurtosis Gaussianity
   diagnostics on the 3,600-realization confirmatory archive.
3. Weighted least-squares model selection (chi^2/dof) on combined confirmatory + Milestone M3
   ultra-large-N scaling (up to N_bar = 10^6 in 2D, 10^5 in 4D), testing p = 3/4 vs. p in {1/2, 2/3, 5/6}
   and log-corrected fits.
"""

from __future__ import annotations

import json
import math
import pathlib

import numpy as np
import pandas as pd
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"


def analyze_curvature_and_boundary() -> dict:
    df = pd.read_csv(DATA / "step2_exact_j1_scaling.csv")
    out = {}
    for eps in [1.0, 0.2, 0.05]:
        sub = df[(np.isclose(df["eps"], eps)) & (df["n_bar"] == 1e8)].set_index("geometry")
        c0 = sub.loc["cone_4d"]
        c1 = sub.loc["flrw_cone_4d_alpha1"]
        c2 = sub.loc["flrw_cone_4d_alpha2"]
        d4 = sub.loc["diamond_4d"]
        d2 = sub.loc["diamond_2d"]
        out[f"eps_{eps}"] = {
            "J1_cone_4d": float(c0["J1"]),
            "J1_flrw_rad_alpha1": float(c1["J1"]),
            "J1_flrw_mat_alpha2": float(c2["J1"]),
            "J1_diamond_4d": float(d4["J1"]),
            "J1_diamond_2d": float(d2["J1"]),
            "frac_shift_rad_vs_cone": float((c1["J1"] - c0["J1"]) / c0["J1"]),
            "frac_shift_mat_vs_cone": float((c2["J1"] - c0["J1"]) / c0["J1"]),
            "p_eff_cone_4d": float(c0["p_eff"]),
            "p_eff_flrw_rad": float(c1["p_eff"]),
            "p_eff_flrw_mat": float(c2["p_eff"]),
            "p_eff_diamond_4d": float(d4["p_eff"]),
            "p_eff_diamond_2d": float(d2["p_eff"]),
            "S_mean_cone_4d": float(c0["S_mean"]),
            "S_mean_flrw_rad": float(c1["S_mean"]),
            "S_mean_flrw_mat": float(c2["S_mean"]),
            "S_mean_diamond_4d": float(d4["S_mean"]),
        }
    return out


def analyze_myz_cancellation_and_gaussianity() -> dict:
    df_myz = pd.read_csv(DATA / "step2_myz_decomposition.csv")
    cancel_rows = []
    for geom in ["diamond_2d", "diamond_4d", "cone_4d"]:
        sub = df_myz[df_myz["geometry"] == geom]
        max_n = sub["n_bar"].max()
        sub_max = sub[sub["n_bar"] == max_n].sort_values("eps", ascending=False)
        for _, r in sub_max.iterrows():
            pos_part = float(r["J1_mc"] + r["J2_mc"] + r["J3_mc"])
            neg_part = float(2.0 * r["J4_mc"] + r["J6_c_mc"])
            var_f = float(r["var_F"])
            cancel_rows.append({
                "geometry": geom,
                "n_bar": float(r["n_bar"]),
                "eps": float(r["eps"]),
                "J1_mc": float(r["J1_mc"]),
                "J2_plus_J3": float(r["J2_mc"] + r["J3_mc"]),
                "two_J4_plus_J6c": neg_part,
                "var_F": var_f,
                "pos_over_abs_neg": float(pos_part / max(abs(neg_part), 1e-30)),
                "gross_over_net": float((abs(pos_part) + abs(neg_part)) / max(abs(var_f), 1e-30)),
                "one_plus_r": float(r["one_plus_r"]),
                "one_plus_r_se": float(r["one_plus_r_se"]),
            })

    # Confirmatory 3,600-realization ensemble: bootstrap 95% CIs + skewness/kurtosis + cancellation
    df_conf = pd.read_csv(DATA / "step2_confirmatory_realizations.csv")
    rng = np.random.default_rng(20261127)
    n_boot = 2000
    ens_rows = []
    for (geom, nb), g in df_conf.groupby(["geometry", "n_bar"]):
        S_vals = g["S_val"].to_numpy(dtype=float)
        F_vals = g["F_val"].to_numpy(dtype=float)
        S1 = g["S1"].to_numpy(dtype=float)
        S2 = g["S2"].to_numpy(dtype=float)
        S3 = g["S3"].to_numpy(dtype=float)
        S4 = g["S4"].to_numpy(dtype=float)
        S6 = g["S6"].to_numpy(dtype=float)
        M = len(S_vals)

        # Point estimates
        var_F = float(np.var(F_vals, ddof=1))
        var_S = float(np.var(S_vals, ddof=1))
        J1 = float(np.mean(S1))
        one_plus_r = var_F / J1
        pos_mean = float(np.mean(S1 + S2 + S3))
        neg_mean = float(np.mean(2.0 * S4 + S6))
        # Connected cancellation ratio in variance space:
        # Var(F) = E[S1+S2+S3] + E[2*S4+S6] - E[F]^2
        F_mean_sq = float(np.mean(F_vals) ** 2)
        gross_S_cancel = (abs(pos_mean) + abs(neg_mean)) / max(var_F, 1e-30)

        # Bootstrap 95% CIs for var_S, J1, and 1+r
        idx = rng.integers(0, M, size=(n_boot, M))
        b_var_F = np.var(F_vals[idx], axis=1, ddof=1)
        b_var_S = np.var(S_vals[idx], axis=1, ddof=1)
        b_J1 = np.mean(S1[idx], axis=1)
        b_1pr = b_var_F / b_J1

        skew_S = float(stats.skew(S_vals, bias=False))
        kurt_S = float(stats.kurtosis(S_vals, fisher=True, bias=False))  # excess kurtosis
        jb_stat, jb_p = stats.jarque_bera(S_vals)
        sw_stat, sw_p = stats.shapiro(S_vals)

        ens_rows.append({
            "geometry": str(geom),
            "n_bar": float(nb),
            "M": int(M),
            "std_S": math.sqrt(var_S),
            "std_S_ci95": [float(np.sqrt(np.percentile(b_var_S, 2.5))), float(np.sqrt(np.percentile(b_var_S, 97.5)))],
            "J1": J1,
            "J1_ci95": [float(np.percentile(b_J1, 2.5)), float(np.percentile(b_J1, 97.5))],
            "one_plus_r": float(one_plus_r),
            "one_plus_r_ci95": [float(np.percentile(b_1pr, 2.5)), float(np.percentile(b_1pr, 97.5))],
            "skew_S": skew_S,
            "excess_kurt_S": kurt_S,
            "jarque_bera_p": float(jb_p),
            "shapiro_p": float(sw_p),
            "S_identity_max_rel_err": float(np.max(np.abs(F_vals**2 - (S1 + S2 + S3 + 2*S4 + S6)) / np.maximum(F_vals**2, 1.0))),
            "gross_over_varF_F2space": float(gross_S_cancel),
            "E_F_sq_over_varF": float(F_mean_sq / max(var_F, 1e-30)),
        })

    return {"myz_sweep_max_n": cancel_rows, "confirmatory_ensembles": ens_rows}


def analyze_scaling_fits() -> dict:
    df_real = pd.read_csv(DATA / "step2_confirmatory_realizations.csv")
    df_u = pd.read_csv(DATA / "step2_ultra_large_n_scaling.csv")

    # Compute exact sample var_S and bootstrap SE directly from the 3,600 confirmatory realizations
    rng = np.random.default_rng(20261128)
    c_rows = []
    for (geom, nb), g in df_real.groupby(["geometry", "n_bar"]):
        s = g["S_val"].to_numpy(dtype=float)
        M = len(s)
        vs = float(np.var(s, ddof=1))
        idx = rng.integers(0, M, size=(2000, M))
        b_vs = np.var(s[idx], axis=1, ddof=1)
        vs_se = float(np.std(b_vs, ddof=1))
        c_rows.append({
            "geometry": str(geom),
            "n_bar": float(nb),
            "var_S": vs,
            "var_S_se": vs_se,
            "M": int(M),
            "std_S": math.sqrt(vs),
            "sigma_ln_std": 0.5 * vs_se / vs,
        })
    df_c_agg = pd.DataFrame(c_rows)

    df_u_sub = df_u[["geometry", "n_bar", "var_S", "var_S_se", "M", "std_S"]].copy()
    df_u_sub["sigma_ln_std"] = 0.5 * df_u_sub["var_S_se"] / df_u_sub["var_S"]

    out = {}
    for geom, target_p, alts in [
        ("diamond_4d", 0.75, [0.5, 2.0 / 3.0, 5.0 / 6.0]),
        ("diamond_2d", 0.50, [0.75, 2.0 / 3.0]),
    ]:
        # Combine non-overlapping N_bar (prefer confirmatory at overlap because M=300 vs M=16)
        c_g = df_c_agg[df_c_agg["geometry"] == geom]
        u_g = df_u_sub[(df_u_sub["geometry"] == geom) & (~df_u_sub["n_bar"].isin(c_g["n_bar"]))]
        comb = pd.concat([c_g, u_g], ignore_index=True).sort_values("n_bar")

        x = np.log(comb["n_bar"].to_numpy(dtype=float))
        y = np.log(comb["std_S"].to_numpy(dtype=float))
        sig = comb["sigma_ln_std"].to_numpy(dtype=float)
        w = 1.0 / (sig ** 2)
        n_pts = len(x)

        # Model 1: Free power law y = a + p * x
        X1 = np.column_stack([np.ones(n_pts), x])
        cov1 = np.linalg.inv(X1.T @ (w[:, None] * X1))
        beta1 = cov1 @ (X1.T @ (w * y))
        res1 = y - X1 @ beta1
        chi2_1 = float(np.sum(w * res1**2))
        p_hat = float(beta1[1])
        p_se = float(math.sqrt(cov1[1, 1]))

        # Model 2: Fixed target_p (pure power law)
        a_fix = float(np.sum(w * (y - target_p * x)) / np.sum(w))
        chi2_fix = float(np.sum(w * (y - (a_fix + target_p * x))**2))

        # Model 3: Log-corrected y = a + target_p * x + gamma * ln(x)
        X3 = np.column_stack([np.ones(n_pts), np.log(x)])
        y3 = y - target_p * x
        cov3 = np.linalg.inv(X3.T @ (w[:, None] * X3))
        beta3 = cov3 @ (X3.T @ (w * y3))
        res3 = y3 - X3 @ beta3
        chi2_3 = float(np.sum(w * res3**2))

        rejections = {}
        for p_alt in alts:
            z_rej = abs(p_hat - p_alt) / p_se
            rejections[f"p_{p_alt:.4f}"] = {"z_sigma": float(z_rej), "rejected_gt_5sigma": bool(z_rej > 5.0)}

        out[geom] = {
            "n_points": int(n_pts),
            "n_bar_range": [float(comb["n_bar"].min()), float(comb["n_bar"].max())],
            "free_power_law": {
                "p_hat": p_hat,
                "p_se": p_se,
                "ln_A": float(beta1[0]),
                "chi2": chi2_1,
                "dof": int(n_pts - 2),
                "chi2_per_dof": float(chi2_1 / max(n_pts - 2, 1)),
            },
            "fixed_target_p": {
                "p_fixed": target_p,
                "chi2": chi2_fix,
                "dof": int(n_pts - 1),
                "chi2_per_dof": float(chi2_fix / max(n_pts - 1, 1)),
                "z_from_free": float((p_hat - target_p) / p_se),
            },
            "log_corrected_at_target_p": {
                "p_fixed": target_p,
                "gamma_hat": float(beta3[1]),
                "gamma_se": float(math.sqrt(cov3[1, 1])),
                "chi2": chi2_3,
                "dof": int(n_pts - 2),
                "chi2_per_dof": float(chi2_3 / max(n_pts - 2, 1)),
            },
            "alternative_exponent_rejections": rejections,
        }
    return out


def main() -> None:
    res = {
        "curvature_and_boundary": analyze_curvature_and_boundary(),
        "myz_cancellation_and_gaussianity": analyze_myz_cancellation_and_gaussianity(),
        "scaling_model_selection": analyze_scaling_fits(),
    }
    out_path = DATA / "step2_referee_diagnostics.json"
    out_path.write_text(json.dumps(res, indent=2), encoding="utf-8")

    print("=== Step 2 Referee-Proofing Diagnostics ===")
    cb1 = res["curvature_and_boundary"]["eps_1.0"]
    print(f"  [2.1] N_bar=1e8 eps=1: FLRW rad shift={cb1['frac_shift_rad_vs_cone']:+.4f}, mat shift={cb1['frac_shift_mat_vs_cone']:+.4f}")
    print(f"        p_eff: cone={cb1['p_eff_cone_4d']:.5f}, rad={cb1['p_eff_flrw_rad']:.5f}, mat={cb1['p_eff_flrw_mat']:.5f}, diam4D={cb1['p_eff_diamond_4d']:.5f}, diam2D={cb1['p_eff_diamond_2d']:.5f}")
    for row in res["myz_cancellation_and_gaussianity"]["confirmatory_ensembles"]:
        print(
            f"  [2.2] {row['geometry']:10s} N={row['n_bar']:7.0f} (M={row['M']}): "
            f"1+r={row['one_plus_r']:.3f} CI95=[{row['one_plus_r_ci95'][0]:.3f},{row['one_plus_r_ci95'][1]:.3f}], "
            f"skew={row['skew_S']:+.3f}, ex_kurt={row['excess_kurt_S']:+.3f}, JB_p={row['jarque_bera_p']:.3f}"
        )
    for geom, fit in res["scaling_model_selection"].items():
        fp = fit["free_power_law"]
        lc = fit["log_corrected_at_target_p"]
        print(
            f"  [2.3] {geom} (N={fit['n_bar_range'][0]:.0f}..{fit['n_bar_range'][1]:.0f}): "
            f"p_hat={fp['p_hat']:.5f} +/- {fp['p_se']:.5f} (chi2/dof={fp['chi2_per_dof']:.2f}), "
            f"log-corr gamma={lc['gamma_hat']:+.4f} +/- {lc['gamma_se']:.4f} (chi2/dof={lc['chi2_per_dof']:.2f})"
        )
        for k, v in fit["alternative_exponent_rejections"].items():
            print(f"        reject {k}: {v['z_sigma']:.2f} sigma (>5sigma={v['rejected_gt_5sigma']})")
    print(f"Saved -> {out_path}")


if __name__ == "__main__":
    main()
