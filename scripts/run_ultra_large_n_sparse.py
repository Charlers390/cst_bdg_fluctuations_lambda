"""Step 2 (Task 2.3 / Milestone M3): Ultra-Large-N Sparse BDG Sprinkling Breakthrough
using 16-core Numba-accelerated exact 2D Top-3 and 4D proper-time early-stopping engines.

Reaches:
  - 2D Minkowski causal diamond (eps=1, 100% exact): N_bar up to 1,000,000
  - 4D Minkowski causal diamond (eps=1, mu_cut=28.0): N_bar up to 100,000

Also runs exactness & cutoff-invariance checks (4D dense vs sparse at N=2000; mu_cut=28 vs 36 at N=20000).
Writes:
  - `data/step2_ultra_large_n_scaling.csv`
  - `data/step2_ultra_large_n_realizations.csv`
  - `data/step2_ultra_large_n_manifest.json`
"""
from __future__ import annotations

import csv
import hashlib
import json
import os
import pathlib
import platform
import sys
import time
import numpy as np
import scipy

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.sprinkling_engine import (
    sprinkle_2d_diamond,
    sprinkle_4d_diamond,
    build_causal_matrix,
    count_intervals_sgemm,
)
from src.sparse_bdg import sparse_bdg_2d_diamond_top3, sparse_bdg_4d_proper_time
from src.myz_estimators import decompose_single_sprinkling_myz, compute_ensemble_myz_statistics
from src.mecke_integrator import exact_mecke_2d_diamond, exact_mecke_4d_diamond

MASTER_SEED = 20261126
MU_CUT_4D = 28.0
SCHEDULE_2D = [(100000, 16), (250000, 12), (500000, 10), (1000000, 8)]
SCHEDULE_4D = [(12800, 16), (25000, 12), (50000, 10), (100000, 6)]


def _sha256(path: pathlib.Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _derive_seed(geom_id: int, grid_id: int, r_idx: int) -> int:
    ss = np.random.SeedSequence([MASTER_SEED, geom_id, grid_id, r_idx])
    return int(ss.generate_state(1, dtype=np.uint64)[0])


def main() -> None:
    t_start = time.time()

    print("=== 1. Exactness & Cutoff-Invariance Self-Checks ===", flush=True)
    # 1a. 4D sparse (mu_cut=28) vs exact dense SGEMM at N=2000
    s_chk = sprinkle_4d_diamond(2000, rng=np.random.default_rng(123456), fixed_n=True)
    C_chk = build_causal_matrix(s_chk.coords)
    r_d, c_d, n_d = count_intervals_sgemm(C_chk, max_n=3)
    myz_dense = decompose_single_sprinkling_myz(s_chk.N, r_d, c_d, n_d, d=4, eps=1.0)
    _, myz_sparse = sparse_bdg_4d_proper_time(s_chk, mu_cut=MU_CUT_4D)
    max_diff_2k = max(
        abs(myz_dense.F_val - myz_sparse.F_val),
        abs(myz_dense.S1 - myz_sparse.S1),
        abs(myz_dense.S2 - myz_sparse.S2),
        abs(myz_dense.S3 - myz_sparse.S3),
        abs(myz_dense.S4 - myz_sparse.S4),
    )
    print(f"  [Check 4D N=2000 dense vs sparse(mu=28)] max abs diff = {max_diff_2k:.3e}", flush=True)
    assert max_diff_2k < 1e-8

    # 1b. 4D cutoff sensitivity: mu_cut=28 vs mu_cut=36 on identical N=20000 realization
    s_20k = sprinkle_4d_diamond(20000, rng=np.random.default_rng(654321), fixed_n=True)
    cnt28, m28 = sparse_bdg_4d_proper_time(s_20k, mu_cut=28.0)
    cnt36, m36 = sparse_bdg_4d_proper_time(s_20k, mu_cut=36.0)
    cnt_diff = int(np.sum(np.abs(cnt36 - cnt28)))
    print(f"  [Check 4D N=20000 mu_cut=28 vs 36] total count diff = {cnt_diff}, |F36-F28| = {abs(m36.F_val - m28.F_val):.3e}", flush=True)
    assert cnt_diff == 0

    summary_rows = []
    raw_rows = []

    print("\n=== 2. 2D Minkowski Diamond Exact Sparse Top-3 (N_bar = 10^5 .. 10^6) ===", flush=True)
    for g_idx, (n_bar, M) in enumerate(SCHEDULE_2D):
        t0 = time.time()
        samples = []
        for r_idx in range(M):
            seed = _derive_seed(2, g_idx, r_idx)
            sample = sprinkle_2d_diamond(float(n_bar), rng=np.random.default_rng(seed), fixed_n=False)
            _, res = sparse_bdg_2d_diamond_top3(sample)
            samples.append(res)
            raw_rows.append({
                "geometry": "diamond_2d", "d": 2, "n_bar": float(n_bar),
                "realization_index": r_idx, "realization_seed": seed,
                "algorithm": "numba_null_band_top3_exact", "mu_cut": "",
                "N": res.N, "F_val": res.F_val, "S_val": res.S_val,
                "S1": res.S1, "S2": res.S2, "S3": res.S3, "S4": res.S4, "S6": res.S6,
            })
        boot_seed = _derive_seed(20, g_idx, 0)
        stats = compute_ensemble_myz_statistics(samples, n_boot=2000, seed=boot_seed)
        mecke = exact_mecke_2d_diamond(float(n_bar), eps=1.0)
        z_j1 = (stats["J1"] - mecke["J1"]) / max(stats["J1_se"], 1e-12)
        elapsed = time.time() - t0
        row = {
            "geometry": "diamond_2d", "d": 2, "n_bar": float(n_bar), "M": M,
            "N_mean": stats["N_mean"], "S_mean_mc": stats["S_mean"], "S_mean_se": stats["S_se"],
            "S_mean_exact": mecke["S_mean"], "var_F": stats["var_F"], "var_F_se": stats["var_F_se"],
            "var_S": stats["var_S"], "var_S_se": stats["var_S_se"],
            "std_S": float(np.sqrt(max(0.0, stats["var_S"]))),
            "J1_mc": stats["J1"], "J1_se": stats["J1_se"], "J1_exact": mecke["J1"],
            "J1_asymp": mecke["J1_asymp"], "J1_ratio_to_mecke": stats["J1"] / mecke["J1"],
            "J1_zscore": float(z_j1),
            "J2_mc": stats["J2"], "J3_mc": stats["J3"], "J4_mc": stats["J4"], "J6_c_mc": stats["J6_c"],
            "one_plus_r": stats["one_plus_r"], "one_plus_r_se": stats["one_plus_r_se"],
            "one_plus_r_S": stats["one_plus_r_S"], "elapsed_s": elapsed,
            "algorithm": "numba_null_band_top3_exact", "mu_cut": "",
        }
        summary_rows.append(row)
        print(
            f"  [2D Nbar={n_bar:7d} M={M:2d} {elapsed:5.1f}s] "
            f"J1/Mecke={row['J1_ratio_to_mecke']:.5f} (z={z_j1:+.2f}) | "
            f"1+r={row['one_plus_r']:.3f}+/-{row['one_plus_r_se']:.3f} | "
            f"std_S={row['std_S']:.2e}",
            flush=True,
        )

    print("\n=== 3. 4D Minkowski Diamond Sparse Proper-Time + Early-Stop (N_bar = 1.28e4 .. 10^5) ===", flush=True)
    for g_idx, (n_bar, M) in enumerate(SCHEDULE_4D):
        t0 = time.time()
        samples = []
        for r_idx in range(M):
            seed = _derive_seed(4, g_idx, r_idx)
            sample = sprinkle_4d_diamond(float(n_bar), rng=np.random.default_rng(seed), fixed_n=False)
            _, res = sparse_bdg_4d_proper_time(sample, mu_cut=MU_CUT_4D)
            samples.append(res)
            raw_rows.append({
                "geometry": "diamond_4d", "d": 4, "n_bar": float(n_bar),
                "realization_index": r_idx, "realization_seed": seed,
                "algorithm": "numba_proper_time_bitset_earlystop", "mu_cut": MU_CUT_4D,
                "N": res.N, "F_val": res.F_val, "S_val": res.S_val,
                "S1": res.S1, "S2": res.S2, "S3": res.S3, "S4": res.S4, "S6": res.S6,
            })
        boot_seed = _derive_seed(40, g_idx, 0)
        stats = compute_ensemble_myz_statistics(samples, n_boot=2000, seed=boot_seed)
        mecke = exact_mecke_4d_diamond(float(n_bar), eps=1.0)
        z_j1 = (stats["J1"] - mecke["J1"]) / max(stats["J1_se"], 1e-12)
        elapsed = time.time() - t0
        row = {
            "geometry": "diamond_4d", "d": 4, "n_bar": float(n_bar), "M": M,
            "N_mean": stats["N_mean"], "S_mean_mc": stats["S_mean"], "S_mean_se": stats["S_se"],
            "S_mean_exact": mecke["S_mean"], "var_F": stats["var_F"], "var_F_se": stats["var_F_se"],
            "var_S": stats["var_S"], "var_S_se": stats["var_S_se"],
            "std_S": float(np.sqrt(max(0.0, stats["var_S"]))),
            "J1_mc": stats["J1"], "J1_se": stats["J1_se"], "J1_exact": mecke["J1"],
            "J1_asymp": mecke["J1_asymp"], "J1_ratio_to_mecke": stats["J1"] / mecke["J1"],
            "J1_zscore": float(z_j1),
            "J2_mc": stats["J2"], "J3_mc": stats["J3"], "J4_mc": stats["J4"], "J6_c_mc": stats["J6_c"],
            "one_plus_r": stats["one_plus_r"], "one_plus_r_se": stats["one_plus_r_se"],
            "one_plus_r_S": stats["one_plus_r_S"], "elapsed_s": elapsed,
            "algorithm": "numba_proper_time_bitset_earlystop", "mu_cut": MU_CUT_4D,
        }
        summary_rows.append(row)
        print(
            f"  [4D Nbar={n_bar:7d} M={M:2d} {elapsed:5.1f}s] "
            f"J1/Mecke={row['J1_ratio_to_mecke']:.5f} (z={z_j1:+.2f}) | "
            f"1+r={row['one_plus_r']:.3f}+/-{row['one_plus_r_se']:.3f} | "
            f"std_S={row['std_S']:.2e}",
            flush=True,
        )

    data_dir = ROOT / "data"
    sum_path = data_dir / "step2_ultra_large_n_scaling.csv"
    raw_path = data_dir / "step2_ultra_large_n_realizations.csv"
    man_path = data_dir / "step2_ultra_large_n_manifest.json"

    with sum_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)
    with raw_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(raw_rows[0].keys()))
        w.writeheader()
        w.writerows(raw_rows)

    manifest = {
        "master_seed": MASTER_SEED,
        "timestamp_utc": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "schedule_2d": SCHEDULE_2D,
        "schedule_4d": SCHEDULE_4D,
        "mu_cut_4d": MU_CUT_4D,
        "check_4d_n2000_dense_vs_sparse_max_diff": max_diff_2k,
        "check_4d_n20000_mu28_vs_mu36_count_diff": cnt_diff,
        "python": sys.version,
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "aggregate_sha256": _sha256(sum_path),
        "raw_sha256": _sha256(raw_path),
        "elapsed_s": time.time() - t_start,
    }
    man_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"\nCompleted Milestone M3 ultra-large-N run in {time.time() - t_start:.1f}s -> {sum_path}", flush=True)


if __name__ == "__main__":
    main()
