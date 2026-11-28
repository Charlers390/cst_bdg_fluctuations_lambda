"""
Step 2 (Task 2.2 & Task 2.3): Multi-Scale Poisson Sprinkling & Unbiased MYZ
6-Term Variance Decomposition (J^1, J^2, J^3, J^4, J^6_c) across
N_bar in [50, 6400] and eps in {1.0, 0.5, 0.2, 0.1, 0.05} in 2D and 4D.

Uses native 16-core BLAS SGEMM (`count_intervals_sgemm(C, max_n=1104)`)
and evaluates all 5 smearing parameters simultaneously per sprinkling.

Outputs:
  - `data/step2_myz_decomposition.csv`
  - `data/step2_myz_slope_fits.csv`
"""

from __future__ import annotations

import csv
import pathlib
import sys
import time
from typing import Dict, List
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.sprinkling_engine import (
    sprinkle_2d_diamond,
    sprinkle_4d_diamond,
    sprinkle_4d_cone,
    build_causal_matrix,
    count_intervals_sgemm,
)
from src.myz_estimators import (
    SingleSprinklingMYZ,
    decompose_single_sprinkling_multi_eps,
    compute_ensemble_myz_statistics,
    fit_power_law_slope_delta,
)
from src.mecke_integrator import (
    exact_mecke_2d_diamond,
    exact_mecke_4d_diamond,
    exact_mecke_4d_cone,
)

EPS_LIST = [1.0, 0.5, 0.2, 0.1, 0.05]


def run_ensemble(geometry: str, n_bar: float, M_tot: int, seed: int) -> Dict[float, List[SingleSprinklingMYZ]]:
    rng = np.random.default_rng(seed)
    acc: Dict[float, List[SingleSprinklingMYZ]] = {eps: [] for eps in EPS_LIST}
    for _ in range(M_tot):
        if geometry == "diamond_2d":
            sample = sprinkle_2d_diamond(n_bar, rng=rng, fixed_n=False)
        elif geometry == "diamond_4d":
            sample = sprinkle_4d_diamond(n_bar, rng=rng, fixed_n=False)
        elif geometry == "cone_4d":
            sample = sprinkle_4d_cone(n_bar, alpha=0.0, rng=rng, fixed_n=False)
        else:
            raise ValueError(f"Unknown geometry: {geometry}")
        C = build_causal_matrix(sample.coords)
        rows, cols, n_vals = count_intervals_sgemm(C, max_n=1104)
        res_multi = decompose_single_sprinkling_multi_eps(
            sample.N, rows, cols, n_vals, d=sample.d, eps_list=EPS_LIST
        )
        for eps in EPS_LIST:
            acc[eps].append(res_multi[eps])
    return acc


def main() -> None:
    t0 = time.time()
    print("Running Step 2 MYZ Decomposition using native 16-core BLAS SGEMM...")

    configs = [
        ("diamond_2d", 2, [
            (50, 320), (100, 320), (200, 240), (400, 200),
            (800, 100), (1600, 40), (3200, 16), (6400, 8),
        ]),
        ("diamond_4d", 4, [
            (50, 320), (100, 320), (200, 240), (400, 200),
            (800, 100), (1600, 40), (3200, 16), (6400, 8),
        ]),
        ("cone_4d", 4, [
            (100, 240), (200, 200), (400, 150),
            (800, 80), (1600, 32), (3200, 12), (6400, 8),
        ]),
    ]

    all_rows = []
    base_seed = 20261027

    for geometry, d, schedule in configs:
        for n_bar, M_tot in schedule:
            t_step = time.time()
            merged = run_ensemble(
                geometry, float(n_bar), M_tot,
                seed=base_seed + int(n_bar) * 31 + len(geometry) * 101
            )

            for eps in EPS_LIST:
                stats = compute_ensemble_myz_statistics(
                    merged[eps], n_boot=1000, seed=base_seed + int(n_bar) + int(eps * 1000)
                )
                if geometry == "diamond_2d":
                    mecke = exact_mecke_2d_diamond(n_bar, eps=eps)
                    r_asymp_theory = ((2.0 - eps) ** 4) / 12.0
                elif geometry == "diamond_4d":
                    mecke = exact_mecke_4d_diamond(n_bar, eps=eps)
                    r_asymp_theory = np.nan
                else:
                    mecke = exact_mecke_4d_cone(n_bar, eps=eps)
                    r_asymp_theory = np.nan

                j1_zscore = (stats["J1"] - mecke["J1"]) / max(stats["J1_se"], 1e-12)
                row = {
                    "geometry": geometry,
                    "d": d,
                    "n_bar": float(n_bar),
                    "eps": float(eps),
                    "M": stats["M"],
                    "N_mean": stats["N_mean"],
                    "F_mean_mc": stats["F_mean"],
                    "F_mean_se": stats["F_se"],
                    "F_mean_exact": mecke["F_mean"],
                    "S_mean_mc": stats["S_mean"],
                    "S_mean_se": stats["S_se"],
                    "S_mean_exact": mecke["S_mean"],
                    "cov_NF_mc": stats["cov_NF"],
                    "cov_NF_exact": mecke["cov_NF"],
                    "var_F": stats["var_F"],
                    "var_F_se": stats["var_F_se"],
                    "var_S": stats["var_S"],
                    "var_S_se": stats["var_S_se"],
                    "J1_mc": stats["J1"],
                    "J1_se": stats["J1_se"],
                    "J1_exact": mecke["J1"],
                    "J1_zscore": float(j1_zscore),
                    "J2_mc": stats["J2"],
                    "J2_se": stats["J2_se"],
                    "J3_mc": stats["J3"],
                    "J3_se": stats["J3_se"],
                    "J4_mc": stats["J4"],
                    "J4_se": stats["J4_se"],
                    "J6_c_mc": stats["J6_c"],
                    "J6_c_se": stats["J6_c_se"],
                    "r_ratio": stats["r_ratio"],
                    "r_ratio_se": stats["r_ratio_se"],
                    "r_ratio_ci95_low": stats["r_ratio_ci95_low"],
                    "r_ratio_ci95_high": stats["r_ratio_ci95_high"],
                    "r_asymp_theory": float(r_asymp_theory),
                    "one_plus_r": stats["one_plus_r"],
                    "one_plus_r_se": stats["one_plus_r_se"],
                    "one_plus_r_ci95_low": stats["one_plus_r_ci95_low"],
                    "one_plus_r_ci95_high": stats["one_plus_r_ci95_high"],
                    "one_plus_r_S": stats["one_plus_r_S"],
                    "partition_residual": stats["partition_residual"],
                }
                all_rows.append(row)

            r1 = [r for r in all_rows if r["geometry"] == geometry and r["n_bar"] == n_bar and r["eps"] == 1.0][0]
            print(
                f"[{geometry:10s} N_bar={n_bar:4d} M={M_tot:3d} ({time.time()-t_step:.2f}s)] "
                f"eps=1.0: J1_mc/J1_ex={r1['J1_mc']/r1['J1_exact']:.4f} (z={r1['J1_zscore']:+.2f}), "
                f"1+r={r1['one_plus_r']:.4f}+/-{r1['one_plus_r_se']:.4f}",
                flush=True,
            )

    out_csv = ROOT / "data" / "step2_myz_decomposition.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        writer.writeheader()
        writer.writerows(all_rows)

    slope_rows = []
    for geometry, d, _ in configs:
        for eps in EPS_LIST:
            sub = [
                r for r in all_rows
                if r["geometry"] == geometry and np.isclose(r["eps"], eps) and r["n_bar"] >= 400
            ]
            nb_arr = [r["n_bar"] for r in sub]
            opr_arr = [r["one_plus_r"] for r in sub]
            opr_se = [r["one_plus_r_se"] for r in sub]
            fit = fit_power_law_slope_delta(nb_arr, opr_arr, opr_se)
            sub_hi = [r for r in sub if r["n_bar"] >= 800]
            w_hi = np.array([1.0 / max(r["one_plus_r_se"] ** 2, 1e-6) for r in sub_hi])
            opr_hi = np.array([r["one_plus_r"] for r in sub_hi])
            opr_wmean = float(np.sum(w_hi * opr_hi) / np.sum(w_hi))
            opr_wse = float(1.0 / np.sqrt(np.sum(w_hi)))
            last = sub[-1]
            slope_rows.append({
                "geometry": geometry,
                "d": d,
                "eps": eps,
                "n_bar_min_fit": float(min(nb_arr)),
                "n_bar_max_fit": float(max(nb_arr)),
                "delta_one_plus_r": fit["delta"],
                "delta_se": fit["delta_se"],
                "abs_delta": fit["abs_delta"],
                "one_plus_r_weighted_mean": opr_wmean,
                "one_plus_r_weighted_se": opr_wse,
                "one_plus_r_at_max_n": last["one_plus_r"],
                "one_plus_r_se_at_max_n": last["one_plus_r_se"],
                "one_plus_r_ci95_low_at_max_n": last["one_plus_r_ci95_low"],
                "r_ratio_at_max_n": last["r_ratio"],
                "r_ratio_se_at_max_n": last["r_ratio_se"],
            })

    slope_csv = ROOT / "data" / "step2_myz_slope_fits.csv"
    with slope_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(slope_rows[0].keys()))
        writer.writeheader()
        writer.writerows(slope_rows)

    print(f"\nSaved {len(all_rows)} rows to {out_csv} and {len(slope_rows)} slope fits to {slope_csv} in {time.time()-t0:.2f}s")
    print("\n=== Residual Slope Fits (N_bar in [400, 6400]) & Weighted Plateau 1 + r(eps) ===")
    for sr in slope_rows:
        print(
            f"{sr['geometry']:10s} eps={sr['eps']:4.2f} | 1+r_plateau={sr['one_plus_r_weighted_mean']:.4f}+/-{sr['one_plus_r_weighted_se']:.4f} "
            f"| 1+r(6400)={sr['one_plus_r_at_max_n']:.4f}+/-{sr['one_plus_r_se_at_max_n']:.4f} "
            f"| delta={sr['delta_one_plus_r']:+.4f}+/-{sr['delta_se']:.4f}"
        )


if __name__ == "__main__":
    main()
