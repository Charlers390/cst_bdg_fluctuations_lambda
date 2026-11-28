"""Reviewer independent recomputation for Step 3 item 2 (nested-cone memory).

- verifies eta_m = f^{1/(4 alpha+4)} from the exact cone 4-volume integral;
- independent stem-invariance check (fresh seeds, alpha=0 and 2);
- re-derives ALL M=120 sprinkles per geometry from the archived master seed,
  recomputes S_eps(eta_m) with an independent binning implementation, and
  compares var/corr against data/step3_nested_cones_correlation.csv;
- reproduces beta/gamma_V + 1000-resample bootstrap 95% CIs (same boot seed)
  and cross-checks with an independent log-space OLS fit;
- compares the theorem-doc table (3 decimals) against the fits CSV.
"""
import csv
import math
import pathlib
import sys
import time

import numpy as np
from scipy import integrate, optimize

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

from src.analytic_kernels import f_smeared, get_bdg_coefficients  # noqa: E402
from src.sprinkling_engine import build_causal_matrix, count_intervals_sgemm, sprinkle_4d_cone  # noqa: E402

DATA = ROOT / "data"
fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}", flush=True)
    if not ok:
        fails.append(name)


VOL_FRACS = np.array([0.10, 0.20, 0.35, 0.50, 0.70, 0.85, 1.00])
EPS_LIST = [1.0, 0.5, 0.2]
M, NBAR_MAX, MASTER = 120, 4000.0, 20261126

# ----------------------------------------------------------------------
# 1. eta_m slicing formula from exact cone 4-volume V(eta) ~ eta^{4 alpha+4}
#    Conformal-time 4-volume element sqrt(-g) d^4x = a^4 deta d^3x, so
#    V(eta) = (4pi/3) int_0^eta eta'^{4 alpha} (eta-eta')^3 deta'
# ----------------------------------------------------------------------
for alpha in (0.0, 2.0):
    def V_eta(eta):
        val, _ = integrate.quad(lambda t: t ** (4 * alpha) * (eta - t) ** 3, 0.0, eta,
                                epsabs=1e-14, epsrel=1e-13)
        return val
    eta_cuts = VOL_FRACS ** (1.0 / (4.0 * alpha + 4.0))
    ratios = np.array([V_eta(e) / V_eta(1.0) for e in eta_cuts])
    dev = float(np.max(abs(ratios - VOL_FRACS)))
    check(f"eta_m=f^(1/(4a+4)) reproduces volume fractions (alpha={alpha:g})", dev < 1e-12,
          f"(max dev {dev:.2e}; eta_cuts={np.round(eta_cuts, 6).tolist()})")

# ----------------------------------------------------------------------
# 2. Independent stem-invariance check (fresh seeds)
# ----------------------------------------------------------------------
for alpha, seed in ((0.0, 987654), (2.0, 314159)):
    rng = np.random.default_rng(seed)
    s = sprinkle_4d_cone(n_bar=500.0, L=1.0, alpha=alpha, rng=rng, fixed_n=True)
    co = s.coords
    rf, cf, nf = count_intervals_sgemm(build_causal_matrix(co))
    tau = co[:, 0] + np.sqrt((co[:, 1:] ** 2).sum(axis=1))
    cut = float(VOL_FRACS[3] ** (1.0 / (4 * alpha + 4)))  # f=0.5 slice
    mask = tau <= cut
    orig = np.nonzero(mask)[0]
    rs, cs, ns = count_intervals_sgemm(build_causal_matrix(co[mask]))
    full_map = {(int(i), int(j)): int(n) for i, j, n in zip(rf, cf, nf) if mask[j]}
    sub_map = {(int(orig[i]), int(orig[j])): int(n) for i, j, n in zip(rs, cs, ns)}
    check(f"stem invariance n_sub==n_full (alpha={alpha:g}, fresh seed {seed})", full_map == sub_map,
          f"({len(full_map)} pairs)")
    # arrival-time monotonicity along causal links (justifies future-endpoint binning)
    check(f"tau_arr monotone on causal pairs (alpha={alpha:g})", bool(np.all(tau[rf] <= tau[cf] + 1e-12)))

# ----------------------------------------------------------------------
# 3. Re-derive all sprinkles and recompute actions (independent binning)
# ----------------------------------------------------------------------
def recompute_actions(alpha):
    alpha_id = int(round(alpha * 10))
    eta_cuts = VOL_FRACS ** (1.0 / (4.0 * alpha + 4.0))
    K = len(VOL_FRACS)
    a_n = {eps: get_bdg_coefficients(4, eps)[0] for eps in EPS_LIST}
    acts = {eps: np.zeros((M, K)) for eps in EPS_LIST}
    for rep in range(M):
        seed = int(np.random.SeedSequence([MASTER, alpha_id, rep]).generate_state(1, dtype=np.uint32)[0])
        rng = np.random.default_rng(seed)
        s = sprinkle_4d_cone(n_bar=NBAR_MAX, L=1.0, alpha=alpha, rng=rng, fixed_n=False)
        co = s.coords
        if s.N == 0:
            continue
        tau = co[:, 0] + np.sqrt((co[:, 1:] ** 2).sum(axis=1))
        _, cols, nvals = count_intervals_sgemm(build_causal_matrix(co))
        # independent binning: explicit boolean masks per sub-cone (no searchsorted);
        # smeared weights evaluated directly on the actual interval cardinalities
        w_all = {eps: np.asarray(f_smeared(nvals, 4, eps), dtype=float) for eps in EPS_LIST}
        for m in range(K):
            pt_mask = tau <= eta_cuts[m]
            pair_mask = pt_mask[cols]
            Nm = int(pt_mask.sum())
            for eps in EPS_LIST:
                Fm = float(w_all[eps][pair_mask].sum())
                acts[eps][rep, m] = a_n[eps] * Nm + Fm
    return acts


t0 = time.perf_counter()
corr_rows = list(csv.DictReader((DATA / "step3_nested_cones_correlation.csv").open(encoding="utf-8")))
fit_rows = list(csv.DictReader((DATA / "step3_nested_cones_fits.csv").open(encoding="utf-8")))
check("correlation CSV row count = 2 geom x 3 eps x 21 pairs", len(corr_rows) == 126, f"({len(corr_rows)})")

all_acts = {}
for geom, alpha in (("cone_4d", 0.0), ("flrw_cone_4d_alpha2", 2.0)):
    tg = time.perf_counter()
    acts = recompute_actions(alpha)
    all_acts[geom] = acts
    print(f"recomputed {geom}: {time.perf_counter()-tg:.1f}s", flush=True)
    for eps in EPS_LIST:
        mat = acts[eps]
        vars_k = np.var(mat, axis=0, ddof=1)
        corr = np.corrcoef(mat, rowvar=False)
        sub = [r for r in corr_rows if r["geometry"] == geom and abs(float(r["eps"]) - eps) < 1e-12]
        max_dev = 0.0
        for r in sub:
            i, j = int(r["i"]), int(r["j"])
            max_dev = max(max_dev,
                          abs(float(r["var_i"]) - vars_k[i]) / vars_k[i],
                          abs(float(r["var_j"]) - vars_k[j]) / vars_k[j],
                          abs(float(r["var_ratio"]) - vars_k[i] / vars_k[j]) / (vars_k[i] / vars_k[j]),
                          abs(float(r["corr_ij"]) - corr[i, j]),
                          abs(float(r["vol_ratio"]) - VOL_FRACS[i] / VOL_FRACS[j]))
        check(f"var/corr CSV matches seed re-derivation [{geom} eps={eps}]", max_dev < 1e-10,
              f"(max dev {max_dev:.2e}, {len(sub)} pairs)")

# ----------------------------------------------------------------------
# 4. Refit beta / gamma_V + bootstrap CI reproduction + independent OLS
# ----------------------------------------------------------------------
def fit_ls(mat, vf):
    vars_k = np.var(mat, axis=0, ddof=1)
    corr = np.corrcoef(mat, rowvar=False)
    vr, vf_l, cc = [], [], []
    for i in range(len(vf)):
        for j in range(i + 1, len(vf)):
            if vars_k[i] > 0 and vars_k[j] > 0:
                vr.append(vars_k[i] / vars_k[j]); vf_l.append(vf[i] / vf[j]); cc.append(corr[i, j])
    vr, vf_l, cc = np.array(vr), np.array(vf_l), np.array(cc)
    b = optimize.least_squares(lambda p: vr ** (0.5 * p[0]) - cc, x0=[1.0], bounds=(0.0, 4.0)).x[0]
    g = optimize.least_squares(lambda p: vf_l ** p[0] - cc, x0=[0.75], bounds=(0.0, 4.0)).x[0]
    return float(b), float(g), vr, vf_l, cc


print("\n--- fits: archive vs reviewer reproduction vs independent OLS ---", flush=True)
for fr in fit_rows:
    geom, eps, alpha = fr["geometry"], float(fr["eps"]), float(fr["alpha"])
    mat = all_acts[geom][eps]
    boot_seed = MASTER + int(round(eps * 100)) + int(round(alpha * 10))
    b_hat, g_hat, vr, vf_l, cc = fit_ls(mat, VOL_FRACS)
    rng = np.random.default_rng(boot_seed)
    bs, gs = [], []
    for _ in range(1000):
        idx = rng.integers(0, M, size=M)
        b, g, _, _, _ = fit_ls(mat[idx, :], VOL_FRACS)
        bs.append(b); gs.append(g)
    bs, gs = np.array(bs), np.array(gs)
    b_se, g_se = float(np.std(bs, ddof=1)), float(np.std(gs, ddof=1))
    b_ci = (float(np.quantile(bs, 0.025)), float(np.quantile(bs, 0.975)))
    g_ci = (float(np.quantile(gs, 0.025)), float(np.quantile(gs, 0.975)))
    dev = max(abs(b_hat - float(fr["beta"])), abs(g_hat - float(fr["gamma_vol"])),
              abs(b_se - float(fr["beta_se"])), abs(g_se - float(fr["gamma_se"])),
              abs(b_ci[0] - float(fr["beta_ci95_low"])), abs(b_ci[1] - float(fr["beta_ci95_high"])),
              abs(g_ci[0] - float(fr["gamma_ci95_low"])), abs(g_ci[1] - float(fr["gamma_ci95_high"])))
    # independent log-space OLS cross-check (different estimator)
    ok = cc > 0
    b_ols = 2.0 * float(np.sum(np.log(vr[ok]) * np.log(cc[ok])) / np.sum(np.log(vr[ok]) ** 2))
    g_ols = float(np.sum(np.log(vf_l[ok]) * np.log(cc[ok])) / np.sum(np.log(vf_l[ok]) ** 2))
    print(f"[{geom} eps={eps}] beta: archive {float(fr['beta']):.6f} | repro {b_hat:.6f} | OLS {b_ols:.4f} ; "
          f"CI archive [{float(fr['beta_ci95_low']):.4f},{float(fr['beta_ci95_high']):.4f}] repro [{b_ci[0]:.4f},{b_ci[1]:.4f}] ; "
          f"gamma: archive {float(fr['gamma_vol']):.6f} | repro {g_hat:.6f} | OLS {g_ols:.4f}", flush=True)
    check(f"fit+bootstrap reproduction (fp summation-order tol 1e-8) [{geom} eps={eps}]", dev < 1e-8, f"(max dev {dev:.2e})")
    check(f"OLS cross-check within 1.5 se [{geom} eps={eps}]",
          abs(b_ols - b_hat) < 1.5 * b_se and abs(g_ols - g_hat) < 1.5 * g_se)

# ----------------------------------------------------------------------
# 5. Doc table (3 decimals) vs fits CSV
# ----------------------------------------------------------------------
doc_table = {
    ("cone_4d", 1.0): (0.588, 0.116, 0.408, 0.856, 0.576),
    ("cone_4d", 0.5): (0.671, 0.120, 0.476, 0.947, 0.650),
    ("cone_4d", 0.2): (0.700, 0.091, 0.547, 0.889, 0.672),
    ("flrw_cone_4d_alpha2", 1.0): (1.161, 0.168, 0.885, 1.563, 0.998),
    ("flrw_cone_4d_alpha2", 0.5): (0.659, 0.087, 0.514, 0.839, 0.622),
    ("flrw_cone_4d_alpha2", 0.2): (0.564, 0.082, 0.420, 0.734, 0.527),
}
for fr in fit_rows:
    key = (fr["geometry"], float(fr["eps"]))
    db, dse, dlo, dhi, dg = doc_table[key]
    ok = (abs(float(fr["beta"]) - db) <= 0.0005 + 1e-9 and abs(float(fr["beta_se"]) - dse) <= 0.0005 + 1e-9
          and abs(float(fr["beta_ci95_low"]) - dlo) <= 0.0005 + 1e-9
          and abs(float(fr["beta_ci95_high"]) - dhi) <= 0.0005 + 1e-9
          and abs(float(fr["gamma_vol"]) - dg) <= 0.0005 + 1e-9)
    check(f"doc table row matches CSV [{key[0]} eps={key[1]}]", ok)

print(f"\ntotal elapsed {time.perf_counter()-t0:.1f}s")
print("RESULT:", "ALL PASS" if not fails else f"FAILURES: {fails}")
sys.exit(1 if fails else 0)