"""
Step 2 (Task 2.1 / 2.2): Exact Finite-Density Mecke Quadrature Scaling
across N_bar = rho * V in [10^1, 10^8] and eps in {1.0, 0.5, 0.2, 0.1, 0.05}
for 5 spacetime geometries:
  - 2D Minkowski causal diamond (`diamond_2d`)
  - 4D Minkowski causal diamond (`diamond_4d`)
  - 4D Minkowski truncated past light cone (`cone_4d`)
  - 4D radiation-dominated flat FLRW past light cone (`flrw_cone_4d_alpha1`, alpha=1)
  - 4D matter-dominated flat FLRW past light cone (`flrw_cone_4d_alpha2`, alpha=2)

Outputs:
  - `data/step2_exact_j1_scaling.csv`
"""

from __future__ import annotations

import csv
import pathlib
import sys
import time
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.mecke_integrator import (
    exact_mecke_2d_diamond,
    exact_mecke_4d_diamond,
    exact_mecke_4d_cone,
    exact_mecke_4d_flrw_cone,
)


def main() -> None:
    t0 = time.time()
    n_bar_grid = np.logspace(1.0, 8.0, 29)  # 10^1, 10^1.25, ..., 10^8
    eps_list = [1.0, 0.5, 0.2, 0.1, 0.05]

    rows = []
    for eps in eps_list:
        for nb in n_bar_grid:
            r_2d = exact_mecke_2d_diamond(nb, eps=eps)
            r_4d_dia = exact_mecke_4d_diamond(nb, eps=eps)
            r_4d_cone = exact_mecke_4d_cone(nb, eps=eps)
            for r in (r_2d, r_4d_dia, r_4d_cone):
                rows.append({
                    "geometry": r["geometry"],
                    "d": r["d"],
                    "alpha": 0,
                    "eps": r["eps"],
                    "n_bar": r["n_bar"],
                    "F_mean": r["F_mean"],
                    "S_mean": r["S_mean"],
                    "cov_NF": r["cov_NF"],
                    "J1": r["J1"],
                    "J1_asymp": r["J1_asymp"],
                    "J1_ratio_to_asymp": r["J1_ratio_to_asymp"],
                    "p_eff": r["p_eff"],
                    "quadrature_status": "NUMERICAL_MECKE_REFERENCE_NOT_RIGOROUSLY_CERTIFIED",
                })
            # Evaluate cosmological FLRW cones with kink-free domain-split quadrature
            if eps in (1.0, 0.2, 0.05) or np.isclose(np.log10(nb) % 2.0, 0.0):
                for alpha in (1, 2):
                    r_flrw = exact_mecke_4d_flrw_cone(nb, alpha=alpha, eps=eps)
                    rows.append({
                        "geometry": r_flrw["geometry"],
                        "d": r_flrw["d"],
                        "alpha": r_flrw["alpha"],
                        "eps": r_flrw["eps"],
                        "n_bar": r_flrw["n_bar"],
                        "F_mean": r_flrw["F_mean"],
                        "S_mean": r_flrw["S_mean"],
                        "cov_NF": r_flrw["cov_NF"],
                        "J1": r_flrw["J1"],
                        "J1_asymp": r_flrw["J1_asymp"],
                        "J1_ratio_to_asymp": r_flrw["J1_ratio_to_asymp"],
                        "p_eff": r_flrw["p_eff"],
                        "quadrature_status": r_flrw["quadrature_status"],
                    })

    out_csv = ROOT / "data" / "step2_exact_j1_scaling.csv"
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "geometry", "d", "alpha", "eps", "n_bar",
        "F_mean", "S_mean", "cov_NF", "J1", "J1_asymp", "J1_ratio_to_asymp", "p_eff", "quadrature_status"
    ]
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    elapsed = time.time() - t0
    print(f"Wrote {len(rows)} rows to {out_csv} in {elapsed:.2f}s")
    print("\n=== Summary at N_bar = 10^8, eps = 1.0 ===")
    for r in rows:
        if np.isclose(r["eps"], 1.0) and np.isclose(r["n_bar"], 1e8) and r.get("J1") not in ("", None):
            print(
                f"{r['geometry']:22s} | J1={r['J1']:.5e} | J1/asymp={r['J1_ratio_to_asymp']:.5f} "
                f"| p_eff={r['p_eff']:.5f} | S_mean={r['S_mean']:.4f}"
            )


if __name__ == "__main__":
    main()
