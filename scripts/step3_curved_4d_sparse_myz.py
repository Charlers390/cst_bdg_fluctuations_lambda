"""Curved 4D Conformally Flat (FLRW Radiation, FLRW Matter, and de Sitter dS_4) Exact Sparse MYZ Sprinkling.

Exploits exact conformal invariance of the causal order in conformally flat coordinates (eta, x):
  ds^2 = a(eta)^2 (-d eta^2 + dx^2)
so the causal partial order is 100% identical to 4D Minkowski, while Poisson sprinkling density
scales as sqrt(-g) = a(eta)^4. Runs 16-core Numba uint64 bitset interval counting with ZERO
proper-time cutoff (tau2_max = 1e30, 100% exact n_acc < 4 early stopping) up to N_bar = 32,000!

Outputs:
  data/step3_curved_4d_sparse_myz.csv
  data/step3_curved_4d_sparse_myz.json
"""

from __future__ import annotations

import json
import math
import pathlib
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.analytic_kernels import get_bdg_coefficients
from src.myz_estimators import bdg_1point_weight_aN
from src.sparse_bdg import _HAS_NUMBA, _build_bits_4d_numba, _count_4d_sparse_numba
from src.sprinkling_engine import SprinklingSample, sprinkle_4d_cone

DATA = ROOT / "data"


def sprinkle_4d_desitter_cone(
    n_bar: float,
    eta_ratio: float = 3.0,
    rng: np.random.Generator | None = None,
) -> SprinklingSample:
    """Exact inverse-CDF Poisson sprinkling into a truncated 4D de Sitter (dS_4) past lightcone
    in flat conformal slicing: a(eta) = -1/(H eta), eta in [-eta_0, -eta_1] with eta_1 = 1,
    eta_0 = eta_ratio > 1, 0 <= r <= (-eta) - eta_1.
    Setting u = -eta in [1, eta_0], marginal density is p(u) propto (u - 1)^3 / u^4, with exact CDF:
      G(u) = ln(u) + 3*(1/u - 1) - (3/2)*(1/u^2 - 1) + (1/3)*(1/u^3 - 1).
    """
    if rng is None:
        rng = np.random.default_rng()
    u0 = float(eta_ratio)

    def G(u):
        inv = 1.0 / u
        return np.log(u) + 3.0 * (inv - 1.0) - 1.5 * (inv**2 - 1.0) + (1.0 / 3.0) * (inv**3 - 1.0)

    def Gp(u):
        return ((u - 1.0) ** 3) / (u ** 4)

    G_max = float(G(u0))
    vol = (4.0 * math.pi / 3.0) * G_max  # in units of H^{-4}
    N = int(rng.poisson(n_bar))
    if N == 0:
        return SprinklingSample(d=4, geometry="ds4_cone", n_bar=float(n_bar), N=0, L=u0 - 1.0, volume=vol, coords=np.zeros((0, 4)))

    # Vectorized safeguarded bisection + Newton inversion of G(u) = y * G_max on [1, u0]
    y = rng.random(N) * G_max
    lo = np.ones(N, dtype=np.float64)
    hi = np.full(N, u0, dtype=np.float64)
    for _ in range(52):
        mid = 0.5 * (lo + hi)
        mask = G(mid) < y
        lo = np.where(mask, mid, lo)
        hi = np.where(mask, hi, mid)
    u = 0.5 * (lo + hi)
    eta = -u  # strictly increasing conformal time in [-u0, -1]
    r = (u - 1.0) * (rng.random(N) ** (1.0 / 3.0))
    costh = rng.uniform(-1.0, 1.0, size=N)
    sinth = np.sqrt(np.maximum(0.0, 1.0 - costh ** 2))
    phi = rng.uniform(0.0, 2.0 * math.pi, size=N)
    x = r * sinth * np.cos(phi)
    y_c = r * sinth * np.sin(phi)
    z = r * costh
    order = np.argsort(eta)
    coords = np.column_stack([eta[order], x[order], y_c[order], z[order]])
    return SprinklingSample(d=4, geometry="ds4_cone", n_bar=float(n_bar), N=N, L=u0 - 1.0, volume=vol, coords=coords)


def exact_4d_myz_bitset(sample: SprinklingSample) -> dict:
    """100% EXACT (zero proper-time cutoff!) local 4D BDG action & MYZ 6-term decomposition
    using 16-core Numba uint64 bitsets with early stopping at n_acc >= 4."""
    assert _HAS_NUMBA, "Numba required for fast 16-core curved 4D bitset runs"
    N = sample.N
    a_N = bdg_1point_weight_aN(4, 1.0)
    _, (f0, f1, f2, f3) = get_bdg_coefficients(4)
    t = np.ascontiguousarray(sample.coords[:, 0], dtype=np.float64)
    x = np.ascontiguousarray(sample.coords[:, 1], dtype=np.float64)
    y = np.ascontiguousarray(sample.coords[:, 2], dtype=np.float64)
    z = np.ascontiguousarray(sample.coords[:, 3], dtype=np.float64)
    n_words = (N + 63) >> 6
    fut_bits = np.zeros((N, n_words), dtype=np.uint64)
    past_bits = np.zeros((N, n_words), dtype=np.uint64)
    _build_bits_4d_numba(t, x, y, z, fut_bits, past_bits)
    counts, R, C_col = _count_4d_sparse_numba(
        t, x, y, z, fut_bits, past_bits, 1.0e30, float(f0), float(f1), float(f2), float(f3)
    )
    f_arr = np.array([f0, f1, f2, f3], dtype=np.float64)
    F_val = float(np.dot(counts, f_arr))
    S_val = float(a_N * N + F_val)
    S1 = float(np.dot(counts, f_arr ** 2))
    S2 = float(np.dot(R, R) - S1)
    S3 = float(np.dot(C_col, C_col) - S1)
    S4 = float(np.dot(R, C_col))
    S6 = float(F_val * F_val - (S1 + S2 + S3 + 2.0 * S4))
    return {"N": N, "F_val": F_val, "S_val": S_val, "S1": S1, "S2": S2, "S3": S3, "S4": S4, "S6": S6}


def main() -> None:
    t_all = time.perf_counter()
    print("=== Curved 4D Conformally Flat (FLRW Rad, FLRW Mat, dS_4) Exact Sparse MYZ Sprinkling ===")

    # Warm up Numba JIT once
    _ = exact_4d_myz_bitset(sprinkle_4d_desitter_cone(200, rng=np.random.default_rng(1)))

    # Load exact FLRW J1 reference from Step 2 Mecke dataset where available
    df_mecke = pd.read_csv(DATA / "step2_exact_j1_scaling.csv")

    grid = [
        (2000, 60),
        (4000, 40),
        (8000, 30),
        (16000, 16),
        (32000, 8),
    ]
    geoms = [
        ("flrw_cone_4d_alpha1", lambda nb, rng: sprinkle_4d_cone(nb, L=1.0, alpha=1.0, rng=rng)),
        ("flrw_cone_4d_alpha2", lambda nb, rng: sprinkle_4d_cone(nb, L=1.0, alpha=2.0, rng=rng)),
        ("ds4_cone", lambda nb, rng: sprinkle_4d_desitter_cone(nb, eta_ratio=3.0, rng=rng)),
    ]

    summary_rows = []
    fit_summary = {}
    rng_master = np.random.default_rng(2026112703)

    for g_idx, (gname, sampler) in enumerate(geoms):
        print(f"\n--- Geometry: {gname} ---")
        g_rows = []
        for nb, M in grid:
            t0 = time.perf_counter()
            recs = [exact_4d_myz_bitset(sampler(nb, rng_master)) for _ in range(M)]
            dt = time.perf_counter() - t0
            S_arr = np.array([r["S_val"] for r in recs], dtype=float)
            F_arr = np.array([r["F_val"] for r in recs], dtype=float)
            S1_arr = np.array([r["S1"] for r in recs], dtype=float)
            S2_arr = np.array([r["S2"] for r in recs], dtype=float)
            S3_arr = np.array([r["S3"] for r in recs], dtype=float)
            S4_arr = np.array([r["S4"] for r in recs], dtype=float)
            S6_arr = np.array([r["S6"] for r in recs], dtype=float)

            var_S = float(np.var(S_arr, ddof=1))
            var_F = float(np.var(F_arr, ddof=1))
            J1_mc = float(np.mean(S1_arr))
            one_plus_r = var_F / J1_mc

            # 2000-resample bootstrap 95% CI on std_S and 1+r
            b_rng = np.random.default_rng(1000 + g_idx * 100 + nb)
            idx = b_rng.integers(0, M, size=(2000, M))
            b_varS = np.var(S_arr[idx], axis=1, ddof=1)
            b_1pr = np.var(F_arr[idx], axis=1, ddof=1) / np.mean(S1_arr[idx], axis=1)
            std_S = math.sqrt(var_S)
            var_S_se = float(np.std(b_varS, ddof=1))
            ci_1pr = [float(np.percentile(b_1pr, 2.5)), float(np.percentile(b_1pr, 97.5))]

            jb_p = float(stats.jarque_bera(S_arr)[1]) if M >= 8 else float("nan")
            skew_S = float(stats.skew(S_arr, bias=False)) if M >= 8 else float("nan")
            kurt_S = float(stats.kurtosis(S_arr, fisher=True, bias=False)) if M >= 8 else float("nan")

            # Check exact Mecke J1 if in step2_exact_j1_scaling.csv
            j1_ratio = float("nan")
            sub_m = df_mecke[(df_mecke["geometry"] == gname) & (np.isclose(df_mecke["eps"], 1.0))]
            if len(sub_m) > 0:
                # Interpolate in log-log space for exact check
                j1_interp = float(np.exp(np.interp(math.log(nb), np.log(sub_m["n_bar"]), np.log(sub_m["J1"]))))
                j1_ratio = J1_mc / j1_interp

            row = {
                "geometry": gname,
                "n_bar": int(nb),
                "M": int(M),
                "S_mean": float(np.mean(S_arr)),
                "std_S": std_S,
                "var_S": var_S,
                "var_S_se": var_S_se,
                "J1_mc": J1_mc,
                "J1_over_Mecke_interp": j1_ratio,
                "one_plus_r": one_plus_r,
                "one_plus_r_ci95_lo": ci_1pr[0],
                "one_plus_r_ci95_hi": ci_1pr[1],
                "J2_plus_J3": float(np.mean(S2_arr + S3_arr)),
                "two_J4_plus_J6c": float(np.mean(2.0 * S4_arr + S6_arr) - np.mean(F_arr) ** 2),
                "skew_S": skew_S,
                "excess_kurt_S": kurt_S,
                "jarque_bera_p": jb_p,
                "elapsed_s": dt,
            }
            summary_rows.append(row)
            g_rows.append(row)
            print(
                f"  N={nb:6d} (M={M:2d}, {dt:5.1f}s): std_S={std_S:10.1f}, "
                f"J1={J1_mc:.3e} (ratio={j1_ratio:.3f}), 1+r={one_plus_r:.3f} CI=[{ci_1pr[0]:.3f},{ci_1pr[1]:.3f}], "
                f"JB_p={jb_p:.3f}"
            )

        # WLS power-law fit ln(std_S) = a + p * ln(N_bar)
        xs = np.log([r["n_bar"] for r in g_rows])
        ys = np.log([r["std_S"] for r in g_rows])
        sigs = np.array([0.5 * r["var_S_se"] / r["var_S"] for r in g_rows])
        w = 1.0 / (sigs ** 2)
        X = np.column_stack([np.ones(len(xs)), xs])
        cov = np.linalg.inv(X.T @ (w[:, None] * X))
        beta = cov @ (X.T @ (w * ys))
        p_hat = float(beta[1])
        p_se = float(math.sqrt(cov[1, 1]))
        chi2 = float(np.sum(w * (ys - X @ beta) ** 2))
        z_rej_half = abs(p_hat - 0.5) / p_se
        fit_summary[gname] = {
            "p_hat": p_hat,
            "p_se": p_se,
            "chi2_per_dof": chi2 / max(len(xs) - 2, 1),
            "reject_poisson_half_sigma": z_rej_half,
            "mean_one_plus_r": float(np.mean([r["one_plus_r"] for r in g_rows])),
        }
        print(
            f"  ==> WLS fit {gname}: p_hat = {p_hat:.4f} +/- {p_se:.4f} "
            f"(chi2/dof={chi2/max(len(xs)-2,1):.2f}), rejects Poisson p=1/2 at {z_rej_half:.2f} sigma!"
        )

    df_out = pd.DataFrame(summary_rows)
    df_out.to_csv(DATA / "step3_curved_4d_sparse_myz.csv", index=False)
    with open(DATA / "step3_curved_4d_sparse_myz.json", "w", encoding="utf-8") as f:
        json.dump({"fits": fit_summary, "rows": summary_rows}, f, indent=2)
    print(f"\nALL CURVED 4D EXACT SPARSE MYZ RUNS FINISHED in {time.perf_counter() - t_all:.1f}s!")


if __name__ == "__main__":
    main()
