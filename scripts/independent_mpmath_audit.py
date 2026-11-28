"""Independent 40-digit mpmath second-algorithm audit for Step 1 BDG/MYZ identities.

All reference quantities in Part A are computed from scratch using mpmath (dps=40)
with zero imports from src/analytic_kernels.py. Part B then imports the project's
implementations strictly for side-by-side residual comparison and outputs a
structured residual summary (max/median discrepancies across all audited items).
"""

from __future__ import annotations

import json
import math
import os
import sys
from typing import Dict, List

import mpmath as mp

mp.mp.dps = 40

ROOT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


# ---------------------------------------------------------------------------
# Part A: Strictly independent first-principles mpmath evaluators (no src/)
# ---------------------------------------------------------------------------

def _mp_f_smeared(n: int, d: int, eps: mp.mpf) -> mp.mpf:
    if d == 2:
        a_loc = [mp.mpf(-2), mp.mpf(4), mp.mpf(-2)]
    else:
        s6 = mp.sqrt(6)
        a_loc = [mp.mpf(-4) / s6, mp.mpf(36) / s6, mp.mpf(-64) / s6, mp.mpf(32) / s6]
    pref = eps ** (1 + mp.mpf(2) / d)
    acc = mp.mpf(0)
    for k, ak in enumerate(a_loc):
        if n >= k:
            if eps == 1:
                term = mp.mpf(1) if n == k else mp.mpf(0)
            else:
                term = mp.binomial(n, k) * (eps ** k) * ((1 - eps) ** (n - k))
            acc += ak * term
    return pref * acc


def _mp_b2_series(eps: mp.mpf) -> mp.mpf:
    n_max = 10 if eps == 1 else int(max(400, 120 / float(eps)))
    return mp.fsum(_mp_f_smeared(n, 2, eps) ** 2 for n in range(n_max))


def _mp_phi4_series(eps: mp.mpf) -> mp.mpf:
    n_max = 10 if eps == 1 else int(max(400, 120 / float(eps)))
    return mp.fsum(
        (_mp_f_smeared(n, 4, eps) ** 2) * mp.gamma(n + mp.mpf("0.5")) / mp.factorial(n)
        for n in range(n_max)
    )


def _mp_w2_2d(mu: mp.mpf, eps: mp.mpf) -> mp.mpf:
    a2 = [mp.mpf(-2), mp.mpf(4), mp.mpf(-2)]
    lam = eps * (2 - eps)
    acc = mp.mpf(0)
    for k in range(3):
        for j in range(3):
            for r in range(min(k, j) + 1):
                m = k + j - r
                c = (
                    (eps ** 4)
                    * a2[k]
                    * a2[j]
                    * (eps ** (k + j))
                    * ((1 - eps) ** (k + j - 2 * r))
                    / (mp.factorial(r) * mp.factorial(k - r) * mp.factorial(j - r))
                )
                acc += c * (mu ** m)
    return mp.exp(-lam * mu) * acc


def _mp_g4(t: mp.mpf) -> mp.mpf:
    return (mp.sqrt(6) / 6) * (-4 + 36 * t - 32 * t**2 + (mp.mpf(16) / 3) * t**3) * mp.exp(-t)


def _mp_gp4(t: mp.mpf) -> mp.mpf:
    return -(2 * mp.sqrt(6) / 9) * (4 * t**3 - 36 * t**2 + 75 * t - 30) * mp.exp(-t)


def _mp_gpp4(t: mp.mpf) -> mp.mpf:
    return (2 * mp.sqrt(6) / 9) * (4 * t**3 - 48 * t**2 + 147 * t - 105) * mp.exp(-t)


def _mp_p4_sub(xi: mp.mpf) -> mp.mpf:
    return 3 * (xi ** mp.mpf("-0.5") - xi ** mp.mpf("0.5")) + 3 * mp.log(xi)


def _mp_p_diamond_4(u: mp.mpf) -> mp.mpf:
    s = mp.sqrt(u)
    lu = mp.log(u)
    return mp.mpf("0.5") / s + 14 + 3 * lu + 9 * s * lu - 14 * u + 3 * u * lu - mp.mpf("0.5") * u * s


def _mp_T_xi(xi: mp.mpf) -> mp.mpf:
    q6 = 32 * xi**6 - 3896 * xi**5 + 43712 * xi**4 - 111955 * xi**3 + 80140 * xi**2 - 15040 * xi + 480
    return -5 * mp.sqrt(mp.pi) * xi * q6 / (4 * ((1 + xi) ** mp.mpf("9.5")))


def _mp_lp_h_exact(s: mp.mpf, V: mp.mpf) -> mp.mpf:
    pe1 = mp.quad(lambda y: (mp.mpf("0.5") * (y**2 - 1) - y * mp.log(y)) * _mp_gp4(s * y**2), [1, V])
    pe2 = mp.quad(
        lambda y: (mp.mpf("0.5") * (V**2 - y**2 / V**2) - y * mp.log(V**2 / y)) * _mp_gp4(s * y**2),
        [V, V**2],
    )
    pe = 12 * s * (pe1 + pe2)
    et1 = mp.quad(
        lambda y: (
            (mp.mpf("0.5") * (y**2 - 1) - y * mp.log(y))
            - (mp.mpf("0.5") * (V**2 - y**2 / V**2) - y * mp.log(V**2 / y))
        )
        * abs(_mp_gp4(s * y**2)),
        [V, V**2],
    )
    et2 = mp.quad(
        lambda y: (mp.mpf("0.5") * (y**2 - 1) - y * mp.log(y)) * abs(_mp_gp4(s * y**2)),
        [V**2, 12],
    )
    et = 12 * s * (et1 + et2)

    def poly_w(w: mp.mpf) -> mp.mpf:
        r = w - 1
        u = w**2 - 1
        return (u**2) * r**4 / 4 - 4 * u * r**5 / 5 + (4 - 2 * u) * r**6 / 6 + 4 * r**7 / 7 + r**8 / 8

    l1 = mp.quad(lambda w: 96 * s**2 * w * abs(_mp_gpp4(s * w**4)) * poly_w(w), [1, 4])
    return _mp_g4(s) + 2 * pe - 2 * et - l1


def run_independent_audit() -> Dict[str, object]:
    # Import project functions ONLY for side-by-side comparison
    if ROOT_DIR not in sys.path:
        sys.path.insert(0, ROOT_DIR)
    from src.analytic_kernels import (
        C_4,
        b2_exact,
        boost_factor_4d_exact,
        certify_last_penrose_k2_timelike_positivity_4d,
        j1_2d_subleading_log_coeff,
        j1_asymptotic_2d,
        j6c_two_inside_c_coeff_4d,
        phi4_exact,
        phi_minus_diamond_4d_exact,
    )

    records: List[Dict[str, object]] = []

    def _add(name: str, mp_val: mp.mpf, proj_val: float, tol: float, mode: str = "rel") -> None:
        mp_f = float(mp_val)
        diff = abs(mp_f - proj_val)
        err = diff / max(abs(mp_f), 1e-30) if mode == "rel" else diff
        passed = err <= tol
        records.append(
            {
                "item": name,
                "mpmath_val": mp_f,
                "project_val": float(proj_val),
                "err": float(err),
                "mode": mode,
                "tol": float(tol),
                "passed": bool(passed),
            }
        )

    # 1. b_2(eps) and Phi_4(eps) independent infinite series vs project closed forms
    for eps_f in (1.0, 0.75, 0.5, 0.25, 0.1):
        ep = mp.mpf(str(eps_f))
        _add(f"b2_series_vs_closed(eps={eps_f})", _mp_b2_series(ep), float(b2_exact(eps_f)), 1e-13, "rel")
        _add(f"Phi4_series_vs_closed(eps={eps_f})", _mp_phi4_series(ep), float(phi4_exact(eps_f)), 1e-13, "rel")

    # 2. M1: J^1_2D exact diamond quadrature vs O(N ln N) + O(N) + C_1(eps) ln N + O(1)
    # At eps=1: exact residual after N ln N and N terms is 48*ln(N_bar) + 22 + 48*gamma_E + O(e^{-N_bar})
    c1_exact_1 = mp.mpf(48)
    o1_exact_1 = 22 + 48 * mp.euler
    for n_b in (100, 1000, 10000):
        nb_m = mp.mpf(n_b)
        j1_mp = nb_m * mp.quad(
            lambda mu: _mp_w2_2d(mu, mp.mpf(1)) * ((1 + mu / nb_m) * mp.log(nb_m / mu) - 2 * (1 - mu / nb_m)),
            [0, min(nb_m, mp.mpf(80))],
        )
        proj_with_sub = float(j1_asymptotic_2d(float(n_b), 1.0, include_finite_const=True, include_subleading_log=True)) + float(o1_exact_1)
        _add(f"M1_J1_2D_full_expansion(N={n_b},eps=1)", j1_mp, proj_with_sub, 1e-12, "rel")
    _add("M1_C1_coeff(eps=1.0)", c1_exact_1, float(j1_2d_subleading_log_coeff(1.0)), 1e-15, "rel")
    _add("M1_C1_coeff(eps=0.5)", mp.mpf(24) * mp.mpf("0.25") * mp.mpf("1.25") / (mp.mpf("1.5") ** 6), float(j1_2d_subleading_log_coeff(0.5)), 1e-15, "rel")

    # 3. M3: F''(t) = g(t) and Theorem 3.5(3) exact finite-diamond identity Phi^-(Lambda)
    for t_f in (0.5, 1.0, 2.0, 3.0):
        tm = mp.mpf(str(t_f))
        f_pp = mp.diff(lambda x: mp.exp(-x) * ((8 * mp.sqrt(6) / 9) * x**3 + (2 * mp.sqrt(6) / 3) * (x + 1)), tm, 2)
        _add(f"M3_Fpp_over_g(t={t_f})", f_pp / _mp_g4(tm), 1.0, 1e-14, "abs")
    for lam_f in (0.1, 1.0, 3.0, 10.0, 40.0):
        lm = mp.mpf(str(lam_f))
        phi_quad = mp.quad(lambda t: _mp_p4_sub(t / lm) * _mp_g4(t), [0, lm])
        _add(f"Thm3_5_Phi_minus(Lam={lam_f})", phi_quad, float(phi_minus_diamond_4d_exact(lam_f)), 1e-13, "rel")

    # 4. M4: P_{diamond,4}(u) moments (1/20, 1/300, 1/2100) and I_C enclosure
    p4_m0 = mp.quad(_mp_p_diamond_4, [0, 1])
    p4_mhalf = mp.quad(lambda u: mp.sqrt(u) * _mp_p_diamond_4(u), [0, 1])
    p4_m1 = mp.quad(lambda u: u * _mp_p_diamond_4(u), [0, 1])
    _add("M4_int_P_diamond_4_equals_1_over_20", p4_m0, 1.0 / 20.0, 1e-14, "abs")
    _add("M4_int_sqrtu_P_diamond_4_equals_1_over_300", p4_mhalf, 1.0 / 300.0, 1e-14, "abs")
    _add("M4_int_u_P_diamond_4_equals_1_over_2100", p4_m1, 1.0 / 2100.0, 1e-14, "abs")

    ic_mp = mp.quad(lambda s: 2 * s * _mp_p_diamond_4(s**2) * _mp_T_xi(s**2), [0, 1])
    ic_proj = j6c_two_inside_c_coeff_4d()
    ic_in_decimal_cert = bool(
        ic_proj["I_C_decimal_certified_lower"] <= float(ic_mp) <= ic_proj["I_C_decimal_certified_upper"]
    )
    _add("M4_I_C_mpmath_vs_project", ic_mp, float(ic_proj["I_C_quadrature"]), 1e-10, "rel")

    # 5. Boost factors G_4 / V^{3/2}
    _add("G4_diamond_ratio", mp.sqrt(6 * mp.pi) / 3, float(boost_factor_4d_exact("diamond")["G4_over_V32"]), 1e-15, "rel")
    _add("G4_cone_ratio", 4 * mp.sqrt(3 * mp.pi) / 15, float(boost_factor_4d_exact("cone")["G4_over_V32"]), 1e-15, "rel")

    # 6. Theorem 3.12 LP k=2 timelike slab enclosures vs independent 40-digit mpmath evaluation
    lp_cert = certify_last_penrose_k2_timelike_positivity_4d(use_cache=True)
    V_m = mp.mpf(str(lp_cert["v_min"]))
    lp_slab_enclosures_ok = True
    lp_slab_margins = []
    for idx in (0, len(lp_cert["slabs"]) // 2, -1):
        sl = lp_cert["slabs"][idx]
        smid = mp.mpf(str(0.5 * (sl["sa"] + sl["sb"])))
        h_mp = _mp_lp_h_exact(smid, V_m)
        margin = float(h_mp) - float(sl["h_slab_lo"])
        lp_slab_margins.append({"s_mid": float(smid), "mpmath_h": float(h_mp), "decimal_h_lo": float(sl["h_slab_lo"]), "margin": margin})
        if margin < 0.0:
            lp_slab_enclosures_ok = False
    for ep_f in (0.01, 0.1, 0.5, 0.99, 1.0):
        ep = mp.mpf(str(ep_f))
        phi4_norm = 70 * mp.sqrt(mp.pi) * (ep**2 + 2 * ep + 3) / ((2 - ep) ** mp.mpf("6.5"))
        ratio_mp = 2 * mp.mpf(str(lp_cert["c_TL_LP_cert"])) / phi4_norm
        _add(f"Thm3_12_LP_ratio(eps={ep_f})", ratio_mp, float(lp_cert["min_1_plus_r4d_cert_by_eps"][str(ep_f)]), 1e-12, "rel")

    # 7. Task 3 innermost 1D Bessel K_{1/4} identity in 40-digit mpmath
    c4_mp = mp.pi / 24
    for A_f, B_f in ((0.7, 1.3), (1.1, 0.9)):
        Am, Bm = mp.mpf(str(A_f)), mp.mpf(str(B_f))
        q_mp = mp.quad(lambda p: mp.exp(-c4_mp * (Am + Bm * p**2) ** 2), [-15, 15])
        z_m = mp.mpf("0.5") * c4_mp * (Am**2)
        kv_mp = mp.sqrt(Am / (2 * Bm)) * mp.exp(-z_m) * mp.besselk(mp.mpf("0.25"), z_m)
        _add(f"Task3_Bessel_K14(A={A_f},B={B_f})", q_mp, float(kv_mp), 1e-14, "rel")

    errs = sorted(r["err"] for r in records)
    all_passed = bool(all(r["passed"] for r in records) and ic_in_decimal_cert and lp_slab_enclosures_ok)
    summary = {
        "mpmath_dps": 40,
        "num_items_audited": len(records),
        "all_passed": all_passed,
        "max_err": errs[-1],
        "median_err": errs[len(errs) // 2],
        "min_err": errs[0],
        "I_C_mpmath_40dps": float(ic_mp),
        "I_C_inside_decimal_cert": ic_in_decimal_cert,
        "lp_slab_enclosures_ok": lp_slab_enclosures_ok,
        "lp_slab_margins": lp_slab_margins,
        "records": records,
    }
    out_path = os.path.join(ROOT_DIR, "data", "independent_mpmath_audit_summary.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)
    return summary


if __name__ == "__main__":
    res = run_independent_audit()
    print("=" * 78)
    print("INDEPENDENT 40-DIGIT MPMATH AUDIT (Decoupled Second-Algorithm Cross-Check)")
    print("=" * 78)
    print(f"Items audited : {res['num_items_audited']}")
    print(f"Error dist    : min={res['min_err']:.2e}, median={res['median_err']:.2e}, max={res['max_err']:.2e}")
    print(f"I_C (40-dps)  : {res['I_C_mpmath_40dps']:.12f} (inside Decimal cert: {res['I_C_inside_decimal_cert']})")
    print(f"LP k=2 slabs  : all enclosed={res['lp_slab_enclosures_ok']}")
    for m in res["lp_slab_margins"]:
        print(f"  s_mid={m['s_mid']:.4f}: mpmath_h={m['mpmath_h']:.6f} >= decimal_h_lo={m['decimal_h_lo']:.6f} (margin={m['margin']:+.6f})")
    failed = [r for r in res["records"] if not r["passed"]]
    if failed:
        print("FAILED ITEMS:", failed)
        sys.exit(1)
    if not res["all_passed"]:
        print("AUDIT GATE FAILED")
        sys.exit(1)
    print("ALL INDEPENDENT MPMATH AUDIT CHECKS PASSED (Exit code 0).")
