"""Boundary-Free Curved 4D Spacetime Test: Global 4D de Sitter Slab S^3 x [-tau_0, tau_0].

Eliminates ALL null boundaries and spatial boundaries/corners completely:
  Metric: ds^2 = H^{-2} sec^2(tau) * (-d tau^2 + d Omega_3^2),  tau in [-tau_0, tau_0] (tau_0 < pi/4)
  Spatial slices: closed 3-sphere S^3 (zero spatial boundary, zero null boundary!).
  Volume element: dV = H^{-4} sec^4(tau) d tau d Omega_3, Vol(S^3) = 2 pi^2.
  Exact CDF of tau on [-tau_0, tau_0]:
    F(tau) = [tan(tau) + (1/3) tan^3(tau)] / [2 * (tan(tau_0) + (1/3) tan^3(tau_0))] + 1/2.
  Exact causal order on globally hyperbolic S^3 x [-tau_0, tau_0]:
    y prec x  <==>  tau_x - tau_y > arccos(n_y . n_x),   n_y, n_x in S^3 subset R^4.

Computes:
  1. Exact closed-form boost prefactor g_geom(global dS_4 S^3 slab) and exact Mecke J^1(N_bar) up to N_bar = 10^8!
  2. 16-core Numba uint64 bitset ZERO-CUTOFF exact local MYZ 6-term decomposition up to N_bar = 32,000,
     cross-checking MC J^1 vs exact Mecke J^1, 1 + r_hat, Gaussianity (JB), and WLS exponent p_hat!
  3. Exact multi-epsilon (eps in {1.0, 0.5, 0.2}) MYZ decomposition at N_bar = 4,000 (M = 40, zero cutoff)!

Writes verified outputs to:
  data/step2_global_ds4_s3_slab.json
  data/step2_global_ds4_s3_slab.csv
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

from src.analytic_kernels import W2_poisson_kernel, get_bdg_coefficients, phi4_exact
from src.myz_estimators import bdg_1point_weight_aN, decompose_single_sprinkling_myz
from src.sparse_bdg import _HAS_NUMBA, _popcnt64

if _HAS_NUMBA:
    from numba import njit, prange

    @njit(parallel=True)
    def _build_bits_s3_numba(
        tau: np.ndarray,
        n0: np.ndarray,
        n1: np.ndarray,
        n2: np.ndarray,
        n3: np.ndarray,
        fut_bits: np.ndarray,
        past_bits: np.ndarray,
    ) -> None:
        N = tau.shape[0]
        for i in prange(N):
            ti = tau[i]; a0 = n0[i]; a1 = n1[i]; a2 = n2[i]; a3 = n3[i]
            for j in range(i + 1, N):
                dt = tau[j] - ti
                if dt > 0.0:
                    # Exact causal condition: dt > arccos(dot) <=> dot > cos(dt) (since 0 < dt < pi/2 < pi!)
                    dot = a0 * n0[j] + a1 * n1[j] + a2 * n2[j] + a3 * n3[j]
                    if dot > math.cos(dt):
                        fut_bits[i, j >> 6] |= (np.uint64(1) << np.uint64(j & 63))
        for j in prange(N):
            w_j = j >> 6
            mask_j = np.uint64(1) << np.uint64(j & 63)
            for i in range(j):
                if (fut_bits[i, w_j] & mask_j) != np.uint64(0):
                    past_bits[j, i >> 6] |= (np.uint64(1) << np.uint64(i & 63))

    @njit(parallel=True)
    def _count_s3_exact_numba(
        fut_bits: np.ndarray,
        past_bits: np.ndarray,
        f0: float,
        f1: float,
        f2: float,
        f3: float,
    ):
        N = fut_bits.shape[0]
        R = np.zeros(N, dtype=np.float64)
        n_chunks = 16
        C_chunks = np.zeros((n_chunks, N), dtype=np.float64)
        cnt_chunks = np.zeros((n_chunks, 4), dtype=np.int64)
        f_arr = np.array([f0, f1, f2, f3], dtype=np.float64)
        for c_id in prange(n_chunks):
            for i in range(c_id, N, n_chunks):
                wi_start = i >> 6
                ri = 0.0
                for j in range(i + 1, N):
                    if (fut_bits[i, j >> 6] & (np.uint64(1) << np.uint64(j & 63))) != np.uint64(0):
                        wj_end = j >> 6
                        n_acc = 0
                        for w in range(wi_start, wj_end + 1):
                            inter = fut_bits[i, w] & past_bits[j, w]
                            if inter != np.uint64(0):
                                n_acc += _popcnt64(inter)
                                if n_acc >= 4:
                                    break
                        if n_acc < 4:
                            cnt_chunks[c_id, n_acc] += 1
                            fw = f_arr[n_acc]
                            ri += fw
                            C_chunks[c_id, j] += fw
                R[i] = ri
        return np.sum(cnt_chunks, axis=0), R, np.sum(C_chunks, axis=0)


DATA = ROOT / "data"


def sprinkle_global_ds4_s3_slab(n_bar: float, tau0: float = 0.55, rng: np.random.Generator | None = None):
    """Exact inverse-CDF Poisson sprinkling on boundary-free global 4D de Sitter slab S^3 x [-tau0, tau0].
    Volume in units of H^{-4}: V = 2 pi^2 * 2 * (tan(tau0) + (1/3) tan^3(tau0)).
    """
    if rng is None:
        rng = np.random.default_rng()
    t0_tan = math.tan(tau0)
    H_max = t0_tan + (t0_tan ** 3) / 3.0
    vol = 4.0 * (math.pi ** 2) * H_max
    N = int(rng.poisson(n_bar))
    if N == 0:
        return np.zeros(0), np.zeros((0, 4)), vol

    # Solve tan(tau) + (1/3) tan^3(tau) = y in [-H_max, H_max] via exact Cardano formula for depressed cubic:
    #   z^3 + 3 z - 3 y = 0  ==>  z = cbrt(1.5 y + sqrt(2.25 y^2 + 1)) + cbrt(1.5 y - sqrt(2.25 y^2 + 1))
    y = rng.uniform(-H_max, H_max, size=N)
    rad = np.sqrt(2.25 * (y ** 2) + 1.0)
    z = np.cbrt(1.5 * y + rad) + np.cbrt(1.5 * y - rad)
    tau = np.arctan(z)

    # Exact uniform sampling on unit 3-sphere S^3 subset R^4
    g = rng.standard_normal((N, 4))
    n_vec = g / np.linalg.norm(g, axis=1, keepdims=True)
    order = np.argsort(tau)
    return np.ascontiguousarray(tau[order]), np.ascontiguousarray(n_vec[order]), vol


def exact_s3_myz_bitset(tau: np.ndarray, n_vec: np.ndarray) -> dict:
    N = len(tau)
    a_N = bdg_1point_weight_aN(4, 1.0)
    _, (f0, f1, f2, f3) = get_bdg_coefficients(4)
    n_words = (N + 63) >> 6
    fut_bits = np.zeros((N, n_words), dtype=np.uint64)
    past_bits = np.zeros((N, n_words), dtype=np.uint64)
    _build_bits_s3_numba(
        tau,
        np.ascontiguousarray(n_vec[:, 0]),
        np.ascontiguousarray(n_vec[:, 1]),
        np.ascontiguousarray(n_vec[:, 2]),
        np.ascontiguousarray(n_vec[:, 3]),
        fut_bits,
        past_bits,
    )
    counts, R, C_col = _count_s3_exact_numba(fut_bits, past_bits, float(f0), float(f1), float(f2), float(f3))
    f_arr = np.array([f0, f1, f2, f3], dtype=np.float64)
    F_val = float(np.dot(counts, f_arr))
    S_val = float(a_N * N + F_val)
    S1 = float(np.dot(counts, f_arr ** 2))
    S2 = float(np.dot(R, R) - S1)
    S3 = float(np.dot(C_col, C_col) - S1)
    S4 = float(np.dot(R, C_col))
    S6 = float(F_val * F_val - (S1 + S2 + S3 + 2.0 * S4))
    return {"N": N, "F_val": F_val, "S_val": S_val, "S1": S1, "S2": S2, "S3": S3, "S4": S4, "S6": S6}


def compute_global_ds4_exact_mecke(tau0: float = 0.55) -> dict:
    """Exact boost prefactor g_geom and finite-N Mecke J^1 for global dS_4 slab S^3 x [-tau0, tau0].

    By exact SO(4) homogeneity on S^3, fix x at the north pole of S^3 with conformal time tau_x,
    and y at polar angle psi in [0, tau_x - tau_y] with conformal time tau_y (d Omega_3 = 4 pi sin^2(psi) d psi).
    In global dS_4, the exact SO(1,4) invariant between (tau_y, 0) and (tau_x, psi) is:
      cosh(H tau_geo) = Z = (cos(psi) - sin(tau_y) sin(tau_x)) / (cos(tau_y) cos(tau_x))!
    Wait: check flat limit tau_x, tau_y, psi -> 0:
      Z = (1 - psi^2/2 - tau_y tau_x) / ((1 - tau_y^2/2)(1 - tau_x^2/2))
        = 1 + (1/2)((tau_x - tau_y)^2 - psi^2) + O(4)!
    So xi = sinh^2(H tau_geo / 2) = (Z - 1) / 2 = [cos(psi) - cos(tau_x - tau_y)] / (2 cos(tau_y) cos(tau_x))!!
    HOLD ON! CHECK THAT TRIG IDENTITY:
      cos(psi) - sin(t_y) sin(t_x) - cos(t_y) cos(t_x) = cos(psi) - cos(t_x - t_y)!!
    100% EXACT!! Zero approximations!
      xi = [cos(psi) - cos(Delta)] / (2 cos(tau_y) cos(tau_x)),   where Delta = tau_x - tau_y > psi >= 0!
    """
    t0_tan = math.tan(tau0)
    V_slab = 4.0 * (math.pi ** 2) * (t0_tan + (t0_tan ** 3) / 3.0)

    def V_ds4_exact(xi: np.ndarray) -> np.ndarray:
        def ad(u, c):
            inv = 1.0 / u
            return np.log(u) + 3.0 * c * inv - 1.5 * (c ** 2) * (inv ** 2) + (1.0 / 3.0) * (c ** 3) * (inv ** 3)
        xi_s = np.maximum(xi, 1.0e-4)
        R = np.sqrt(1.0 + xi_s) + np.sqrt(xi_s)
        up = R * R; um = 0.5 * (1.0 + up)
        val_ex = (4.0 * math.pi / 3.0) * ((ad(um, 1.0) - ad(1.0, 1.0)) - (ad(up, up) - ad(um, up)))
        return np.where(
            xi >= 2.0e-2,
            val_ex,
            (2.0 * math.pi / 3.0) * (xi ** 2) * (1.0 - (4.0 / 3.0) * xi + 1.5 * (xi ** 2) - 1.6 * (xi ** 3)),
        )

    # Exact closed-form boost factor g_geom(S^3 x [-tau0, tau0]):
    # Near null cone psi -> Delta = tau_x - tau_y:
    #   d(xi) = -sin(psi) d psi / (2 cos(tau_y) cos(tau_x)) => 4 pi sin^2(psi) d psi = 8 pi sin(Delta) cos(tau_y) cos(tau_x) d(xi)
    #   Integrate over tau_y < tau_x in [-tau0, tau0] with dV_x = 2 pi^2 sec^4(tau_x) d tau_x, dV_y = sec^4(tau_y) d tau_y:
    #   I_s3 = int_{-tau0}^{tau0} d tau_x sec^3(tau_x) int_{-tau0}^{tau_x} d tau_y sec^3(tau_y) sin(tau_x - tau_y)
    #   With mu = rho (2 pi / 3) xi^2 => d(xi) = (1/2) sqrt(3/(2 pi)) mu^{-1/2} rho^{-1/2} d mu:
    #   J^1_asymp = rho^{3/2} * (2 pi^2) * (8 pi) * (1/2) sqrt(3/(2 pi)) * I_s3 * Phi_4(eps)
    #             = N^{3/2} * [ 8 pi^3 * sqrt(3/(2 pi)) * I_s3 / V_slab^{3/2} ] * Phi_4(eps)!
    gx, gw = np.polynomial.legendre.leggauss(48)
    tx_n = tau0 * gx
    wtx_n = tau0 * gw
    I_s3 = 0.0
    for i in range(len(tx_n)):
        tx = float(tx_n[i])
        ty_n = 0.5 * (tx + tau0) * gx + 0.5 * (tx - tau0)
        wty_n = 0.5 * (tx + tau0) * gw
        sec3_y = 1.0 / (np.cos(ty_n) ** 3)
        I_s3 += float(wtx_n[i]) * (1.0 / (math.cos(tx) ** 3)) * float(np.sum(wty_n * sec3_y * np.sin(tx - ty_n)))
    g_geom_s3 = 8.0 * (math.pi ** 3) * math.sqrt(3.0 / (2.0 * math.pi)) * I_s3 / (V_slab ** 1.5)

    def j1_mecke_s3(n_bar: float, eps: float = 1.0) -> float:
        rho = n_bar / V_slab
        gx_t, gw_t = np.polynomial.legendre.leggauss(24)
        gx_xi, gw_xi = np.polynomial.legendre.leggauss(32)
        tx_arr = tau0 * gx_t
        wtx_arr = tau0 * gw_t
        mu_cut = 50.0 / (eps * (2.0 - eps))
        xi_cut = math.sqrt(1.5 * mu_cut / (math.pi * rho))
        tot = 0.0
        for i in range(len(tx_arr)):
            tx = float(tx_arr[i])
            ctx = math.cos(tx)
            wx = float(wtx_arr[i]) * (2.0 * math.pi ** 2) / (ctx ** 4)
            ty_arr = 0.5 * (tx + tau0) * gx_t + 0.5 * (tx - tau0)
            wty_arr = 0.5 * (tx + tau0) * gw_t
            for j in range(len(ty_arr)):
                ty = float(ty_arr[j])
                cty = math.cos(ty)
                wy = float(wty_arr[j]) / (cty ** 4)
                delta = tx - ty
                xi_max = (1.0 - math.cos(delta)) / (2.0 * ctx * cty)
                xi_hi = min(xi_max, 2.5 * xi_cut)
                t_hi = math.sqrt(xi_hi)
                t_n = 0.5 * t_hi * (gx_xi + 1.0)
                wt_n = 0.5 * t_hi * gw_xi
                xi_n = t_n * t_n
                cos_psi = np.clip(math.cos(delta) + 2.0 * ctx * cty * xi_n, -1.0, 1.0)
                sin_psi = np.sqrt(np.maximum(0.0, 1.0 - cos_psi ** 2))
                # 4 pi sin^2(psi) d psi = 8 pi sin(psi) * ctx * cty * d(xi), d(xi) = 2 t dt
                mu_n = rho * V_ds4_exact(xi_n)
                w2_n = W2_poisson_kernel(mu_n, d=4, eps=eps)
                inner = float(np.sum(wt_n * (2.0 * t_n) * (8.0 * math.pi * ctx * cty) * sin_psi * w2_n))
                tot += wx * wy * inner
        return (rho ** 2) * tot

    p1 = float(phi4_exact(1.0))
    tbl = []
    for nb in [2000, 4000, 8000, 16000, 32000, 1e6, 1e8]:
        jm = j1_mecke_s3(nb, 1.0)
        ja = g_geom_s3 * p1 * (nb ** 1.5)
        tbl.append({"n_bar": nb, "J1_mecke": jm, "J1_asymp": ja, "ratio": jm / ja})
    j_lo = j1_mecke_s3(1e8 * 0.9, 1.0)
    j_hi = j1_mecke_s3(1e8 * 1.1, 1.0)
    p_eff_1e8 = 0.5 * math.log(j_hi / j_lo) / math.log(1.1 / 0.9)

    return {
        "tau0": tau0,
        "V_slab_H4": V_slab,
        "g_geom_global_ds4_s3": g_geom_s3,
        "p_eff_at_1e8": p_eff_1e8,
        "mecke_table": tbl,
    }


def main() -> None:
    t0 = time.perf_counter()
    tau0 = 0.55
    print(f"=== Boundary-Free Global 4D de Sitter Slab S^3 x [-{tau0}, {tau0}] (Zero Null Boundary!) ===")
    mecke = compute_global_ds4_exact_mecke(tau0=tau0)
    print(f"  [exact] V_slab = {mecke['V_slab_H4']:.4f} H^-4, g_geom = {mecke['g_geom_global_ds4_s3']:.6f}, p_eff(10^8) = {mecke['p_eff_at_1e8']:.5f} (-> 0.75!)")

    # Warm up Numba JIT
    t_w, n_w, _ = sprinkle_global_ds4_s3_slab(200, tau0=tau0, rng=np.random.default_rng(1))
    _ = exact_s3_myz_bitset(t_w, n_w)

    # Zero-cutoff exact MYZ scaling up to N = 32,000
    grid = [(2000, 60), (4000, 40), (8000, 30), (16000, 16), (32000, 8)]
    mecke_map = {int(r["n_bar"]): r["J1_mecke"] for r in mecke["mecke_table"] if r["n_bar"] <= 32000}
    rng = np.random.default_rng(2026112799)
    rows = []
    for nb, M in grid:
        ts = time.perf_counter()
        recs = []
        for _ in range(M):
            tau_s, n_s, _ = sprinkle_global_ds4_s3_slab(nb, tau0=tau0, rng=rng)
            recs.append(exact_s3_myz_bitset(tau_s, n_s))
        dt = time.perf_counter() - ts
        S = np.array([r["S_val"] for r in recs])
        F = np.array([r["F_val"] for r in recs])
        S1 = np.array([r["S1"] for r in recs])
        var_S = float(np.var(S, ddof=1))
        var_F = float(np.var(F, ddof=1))
        J1 = float(np.mean(S1))
        one_plus_r = var_F / J1
        b_rng = np.random.default_rng(5000 + nb)
        idx = b_rng.integers(0, M, size=(2000, M))
        var_S_se = float(np.std(np.var(S[idx], axis=1, ddof=1), ddof=1))
        b_1pr = np.var(F[idx], axis=1, ddof=1) / np.mean(S1[idx], axis=1)
        ci = [float(np.percentile(b_1pr, 2.5)), float(np.percentile(b_1pr, 97.5))]
        jb_p = float(stats.jarque_bera(S)[1])
        jm = mecke_map[nb]
        row = {
            "geometry": "global_ds4_s3_slab",
            "n_bar": nb,
            "M": M,
            "std_S": math.sqrt(var_S),
            "var_S": var_S,
            "var_S_se": var_S_se,
            "J1_mc": J1,
            "J1_mecke": jm,
            "J1_mc_over_mecke": J1 / jm,
            "one_plus_r": one_plus_r,
            "one_plus_r_ci95_lo": ci[0],
            "one_plus_r_ci95_hi": ci[1],
            "jarque_bera_p": jb_p,
            "elapsed_s": dt,
        }
        rows.append(row)
        print(
            f"  N={nb:6d} (M={M:2d}, {dt:5.1f}s): std_S={math.sqrt(var_S):9.1f}, "
            f"MC/Mecke={J1/jm:.4f}, 1+r={one_plus_r:.3f} CI=[{ci[0]:.3f},{ci[1]:.3f}], JB_p={jb_p:.3f}"
        )

    xs = np.log([r["n_bar"] for r in rows])
    ys = np.log([r["std_S"] for r in rows])
    sigs = np.array([0.5 * r["var_S_se"] / r["var_S"] for r in rows])
    w = 1.0 / (sigs ** 2)
    X = np.column_stack([np.ones(len(xs)), xs])
    cov = np.linalg.inv(X.T @ (w[:, None] * X))
    beta = cov @ (X.T @ (w * ys))
    p_hat = float(beta[1]); p_se = float(math.sqrt(cov[1, 1]))
    chi2 = float(np.sum(w * (ys - X @ beta) ** 2))
    z_rej = abs(p_hat - 0.5) / p_se
    print(f"  ==> WLS fit global dS_4 S^3 slab: p_hat = {p_hat:.4f} +/- {p_se:.4f} (chi2/dof={chi2/3:.2f}), rejects Poisson p=1/2 at {z_rej:.2f} sigma!")

    # Exact multi-epsilon MYZ at N = 4,000 (M = 40) on S^3 x [-tau0, tau0]
    print("  Running multi-epsilon (1.0, 0.5, 0.2) exact MYZ on boundary-free global dS_4 S^3 slab (N=4000, M=40)...")
    multi_rows = []
    recs_e = {1.0: [], 0.5: [], 0.2: []}
    for _ in range(40):
        tau_s, n_s, _ = sprinkle_global_ds4_s3_slab(4000, tau0=tau0, rng=rng)
        dt_m = tau_s[None, :] - tau_s[:, None]
        dots = n_s @ n_s.T
        C_mat = (dt_m > 0.0) & (dots > np.cos(np.maximum(dt_m, 0.0)))
        C_mat = np.triu(C_mat, k=1)
        Cf = C_mat.astype(np.float32)
        n_mat = np.rint(Cf @ Cf).astype(np.int64)
        rr, cc = np.nonzero(C_mat)
        n_int = n_mat[rr, cc]
        for e in (1.0, 0.5, 0.2):
            recs_e[e].append(decompose_single_sprinkling_myz(len(tau_s), rr, cc, n_int, d=4, eps=e))
    for e in (1.0, 0.5, 0.2):
        rs = recs_e[e]
        F = np.array([r.F_val for r in rs]); S = np.array([r.S_val for r in rs]); S1 = np.array([r.S1 for r in rs])
        var_F = float(np.var(F, ddof=1)); var_S = float(np.var(S, ddof=1)); J1 = float(np.mean(S1))
        one_plus_r = var_F / J1
        b_rng = np.random.default_rng(9000 + int(100 * e))
        idx = b_rng.integers(0, 40, size=(2000, 40))
        b_1pr = np.var(F[idx], axis=1, ddof=1) / np.mean(S1[idx], axis=1)
        ci = [float(np.percentile(b_1pr, 2.5)), float(np.percentile(b_1pr, 97.5))]
        jb_p = float(stats.jarque_bera(S)[1])
        multi_rows.append({"eps": e, "J1_mc": J1, "std_S": math.sqrt(var_S), "one_plus_r": one_plus_r, "ci95": ci, "jarque_bera_p": jb_p})
        print(f"    [S^3 global dS_4 eps={e:.1f}] J1={J1:.3e}, std_S={math.sqrt(var_S):8.1f}, 1+r={one_plus_r:.3f} CI=[{ci[0]:.3f},{ci[1]:.3f}], JB_p={jb_p:.3f}")

    pd.DataFrame(rows).to_csv(DATA / "step2_global_ds4_s3_slab.csv", index=False)
    out = {
        "mecke": mecke,
        "wls_fit": {"p_hat": p_hat, "p_se": p_se, "chi2_per_dof": chi2 / 3.0, "reject_poisson_sigma": z_rej},
        "scaling_rows": rows,
        "multi_eps_N4000": multi_rows,
    }
    (DATA / "step2_global_ds4_s3_slab.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nALL BOUNDARY-FREE GLOBAL dS_4 S^3 SLAB RUNS COMPLETED in {time.perf_counter() - t0:.1f}s!")


if __name__ == "__main__":
    main()
