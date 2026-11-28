"""Step 2 independent high-precision (35-digit mpmath) audit of 1D Minkowski Mecke quadrature
and grid-refinement convergence audit of kink-free FLRW (alpha=0, 1, 2) quadrature.

Outputs:
  - Updates `data/step2_flrw_quadrature_convergence.csv` with kink-free convergence scan
  - Writes `data/step2_mecke_mpmath_audit.json`
"""
from __future__ import annotations

import csv
import json
import pathlib
import sys
import time
import mpmath as mp
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.mecke_integrator import (
    exact_mecke_2d_diamond,
    exact_mecke_4d_diamond,
    exact_mecke_4d_cone,
    _eval_flrw_cone_j1_and_f,
)
from src.myz_estimators import bdg_1point_weight_aN

mp.mp.dps = 35


def _w1_mp(mu, d: int, eps):
    x = eps * mu
    if d == 2:
        # a_k = (-2, 4, -2)
        return (eps ** 2) * mp.exp(-x) * (-2 + 4 * x - x * x)
    # d == 4: a = 4/sqrt(6), b = (-1, 9, -16, 8)
    a = 4 / mp.sqrt(6)
    return (eps ** mp.mpf('1.5')) * a * mp.exp(-x) * (-1 + 9 * x - 8 * (x ** 2) + mp.mpf(4) / 3 * (x ** 3))


def _w2_mp(mu, d: int, eps):
    # Exact W_2(mu; d, eps) = eps^{2+4/d} * exp(-eps*(2-eps)*mu) * sum_{k,j,r} ...
    if d == 2:
        ak = [mp.mpf(-2), mp.mpf(4), mp.mpf(-2)]
        pref = eps ** 4
    else:
        a = 4 / mp.sqrt(6)
        ak = [a * mp.mpf(c) for c in (-1, 9, -16, 8)]
        pref = eps ** 3
    m = len(ak)
    x = eps * mu
    om = 1 - eps
    s = mp.mpf(0)
    for k in range(m):
        for j in range(m):
            for r in range(min(k, j) + 1):
                coeff = ak[k] * ak[j] * (eps ** r) * (om ** (k + j - 2 * r)) / (
                    mp.factorial(r) * mp.factorial(k - r) * mp.factorial(j - r)
                )
                s += coeff * (x ** (k + j - r))
    return pref * mp.exp(-eps * (2 - eps) * mu) * s


def _p_2d_diamond_mp(u):
    return (1 + u) * mp.log(1 / u) - 2 * (1 - u) if (0 < u < 1) else mp.mpf(0)


def _p_4d_diamond_mp(u):
    su = mp.sqrt(u)
    lu = mp.log(u)
    return mp.mpf('0.5') / su + 14 + 3 * lu + 9 * su * lu - 14 * u + 3 * u * lu - mp.mpf('0.5') * u * su


def _mp_mecke_1d(p_fn, d: int, n_bar_f: float, eps_f: float):
    nb = mp.mpf(str(n_bar_f))
    ep = mp.mpf(str(eps_f))
    t_max = min((ep * nb) ** mp.mpf('0.25'), mp.mpf('3.6'))
    pts = [mp.mpf(0)]
    for c in (mp.mpf('0.5'), mp.mpf('1.25'), mp.mpf('2.2')):
        if c < t_max:
            pts.append(c)
    pts.append(t_max)

    def f_int(t):
        if t == 0:
            return mp.mpf(0)
        x = t ** 4
        mu = x / ep
        u = mu / nb
        return p_fn(u) * _w1_mp(mu, d, ep) * (4 * (t ** 3) / ep)

    def j1_int(t):
        if t == 0:
            return mp.mpf(0)
        x = t ** 4
        mu = x / ep
        u = mu / nb
        return p_fn(u) * _w2_mp(mu, d, ep) * (4 * (t ** 3) / ep)

    F_val = nb * mp.quad(f_int, pts)
    J1_val = nb * mp.quad(j1_int, pts)
    a_N = (ep ** (mp.mpf(2) / d)) * (mp.mpf(1) if d == 2 else 4 / mp.sqrt(6))
    S_val = a_N * nb + F_val
    return float(F_val), float(S_val), float(J1_val)


def main():
    t0 = time.time()
    print("=== 1. Independent 35-digit mpmath audit of 2D/4D Minkowski diamond Mecke quadrature ===")
    mink_checks = []
    max_j1_rel = 0.0
    max_f_rel = 0.0
    for geom, d, p_fn, ref_fn in [
        ("diamond_2d", 2, _p_2d_diamond_mp, exact_mecke_2d_diamond),
        ("diamond_4d", 4, _p_4d_diamond_mp, exact_mecke_4d_diamond),
    ]:
        for nb in (10.0, 1e3, 1e5, 1e8):
            for ep in (1.0, 0.2, 0.05):
                r = ref_fn(nb, eps=ep)
                F_mp, S_mp, J1_mp = _mp_mecke_1d(p_fn, d, nb, ep)
                f_rel = abs(r["F_mean"] - F_mp) / max(abs(F_mp), 1e-30)
                j1_rel = abs(r["J1"] - J1_mp) / max(abs(J1_mp), 1e-30)
                s_rel = abs(r["S_mean"] - S_mp) / max(abs(S_mp), 1e-30)
                max_f_rel = max(max_f_rel, f_rel)
                max_j1_rel = max(max_j1_rel, j1_rel)
                mink_checks.append({
                    "geometry": geom, "n_bar": nb, "eps": ep,
                    "F_rel_err": f_rel, "S_rel_err": s_rel, "J1_rel_err": j1_rel,
                })
    print(f"  Checked {len(mink_checks)} (geom, n_bar, eps) points: max F rel_err={max_f_rel:.2e}, max J1 rel_err={max_j1_rel:.2e}")

    print("\n=== 2. Independent cross-check: 4D cone (1D Mellin) vs FLRW alpha=0 (3D kink-free) ===")
    cone_checks = []
    max_cone_j1_rel = 0.0
    max_cone_f_rel = 0.0
    for nb in (100.0, 1e4, 1e6, 1e8):
        for ep in (1.0, 0.2, 0.05):
            r_1d = exact_mecke_4d_cone(nb, eps=ep)
            F_3d, J1_3d = _eval_flrw_cone_j1_and_f(nb, alpha=0, eps=ep, n_z=32, n_t=32, n_r=32)
            f_rel = abs(r_1d["F_mean"] - F_3d) / max(abs(F_3d), 1e-30)
            j1_rel = abs(r_1d["J1"] - J1_3d) / max(abs(J1_3d), 1e-30)
            max_cone_f_rel = max(max_cone_f_rel, f_rel)
            max_cone_j1_rel = max(max_cone_j1_rel, j1_rel)
            cone_checks.append({"n_bar": nb, "eps": ep, "F_rel_err": f_rel, "J1_rel_err": j1_rel})
    print(f"  Checked {len(cone_checks)} 4D cone points (1D vs 3D alpha=0): max F rel_err={max_cone_f_rel:.2e}, max J1 rel_err={max_cone_j1_rel:.2e}")

    print("\n=== 3. FLRW (alpha=1, 2) kink-free grid-refinement convergence table ===")
    flrw_rows = []
    max_flrw_j1_diff = 0.0
    max_flrw_s_diff = 0.0
    for nb in (1e4, 1e6, 1e8):
        for ep in (1.0, 0.2, 0.05):
            for alpha in (1, 2):
                a_N = bdg_1point_weight_aN(4, ep)
                prev = {}
                for n in (20, 28, 32, 40):
                    t_s = time.time()
                    F_v, J1_v = _eval_flrw_cone_j1_and_f(nb, alpha=alpha, eps=ep, n_z=n, n_t=n, n_r=n)
                    S_v = a_N * nb + F_v
                    dt = time.time() - t_s
                    prev[n] = (F_v, S_v, J1_v)
                    flrw_rows.append({
                        "n_bar": nb, "eps": ep, "alpha": alpha,
                        "n_z": n, "n_t": n, "n_r": n,
                        "F_mean": F_v, "S_mean": S_v, "J1": J1_v,
                        "elapsed_s": dt,
                        "status": "CONVERGED_KINK_FREE_DIAGNOSTIC",
                    })
                # Compare n=32 vs n=40
                j1_diff = abs(prev[32][2] - prev[40][2]) / max(abs(prev[40][2]), 1e-30)
                s_diff = abs(prev[32][1] - prev[40][1]) / max(abs(prev[40][1]), 1e-30)
                max_flrw_j1_diff = max(max_flrw_j1_diff, j1_diff)
                max_flrw_s_diff = max(max_flrw_s_diff, s_diff)
                print(f"  alpha={alpha}, nb={nb:.0e}, eps={ep:4.2f}: n=32 vs 40 -> J1 rel_diff={j1_diff:.2e}, S_mean rel_diff={s_diff:.2e} (S={prev[40][1]:.4f})")

    out_csv = ROOT / "data" / "step2_flrw_quadrature_convergence.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["n_bar", "eps", "alpha", "n_z", "n_t", "n_r", "F_mean", "S_mean", "J1", "elapsed_s", "status"])
        w.writeheader()
        w.writerows(flrw_rows)

    summary = {
        "minkowski_diamond_mpmath_max_F_rel_err": max_f_rel,
        "minkowski_diamond_mpmath_max_J1_rel_err": max_j1_rel,
        "cone_4d_1d_vs_3d_alpha0_max_F_rel_err": max_cone_f_rel,
        "cone_4d_1d_vs_3d_alpha0_max_J1_rel_err": max_cone_j1_rel,
        "flrw_n32_vs_n40_max_J1_rel_diff": max_flrw_j1_diff,
        "flrw_n32_vs_n40_max_S_mean_rel_diff": max_flrw_s_diff,
        "minkowski_checks": mink_checks,
        "cone_checks": cone_checks,
        "elapsed_s": time.time() - t0,
    }
    out_json = ROOT / "data" / "step2_mecke_mpmath_audit.json"
    out_json.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\nWrote {out_csv} ({len(flrw_rows)} rows) and {out_json} in {time.time() - t0:.1f}s")
    assert max_j1_rel < 1e-12 and max_f_rel < 1e-9
    assert max_cone_j1_rel < 1e-6 and max_cone_f_rel < 5e-4
    assert max_flrw_j1_diff < 1e-8 and max_flrw_s_diff < 1e-5
    print("ALL MECKE MPMATH & FLRW CONVERGENCE AUDITS PASSED.")


if __name__ == "__main__":
    main()
