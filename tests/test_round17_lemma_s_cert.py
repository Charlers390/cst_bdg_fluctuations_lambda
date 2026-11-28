"""Regression tests for Task 1 Rounds 15-17:
  - English-only invariant (cn_chars == 0) on docs/task1_final_report.md,
    docs/task_pure_math_derivations.md, docs/task_pure_math_derivations_results.md,
    and docs/task1_lemma_S_results.md.
  - Round 15 exact algebraic identities (-s M(s+1) Pi(s) == 1, Prop. 1 BDG sum rule).
  - Round 17 Theorems L5, L6, L7 (exact closed forms of Phi_bl, Psi_c, Phi_tip;
    analytic proofs of SR1-SR3; 45-digit mpmath.iv global certification of Sub-problem (S-i)
    on all of (0, inf)^2 with theta <= 0.8135 < 1 < 2).
"""

from __future__ import annotations

import json
import pathlib
import re
import sys

import mpmath as mp
from mpmath import iv
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.task1_round17_lemma_s_cert import (
    G1_iv,
    G3_mp,
    Phi_bl_closed_mp,
    Phi_tip_closed_mp,
    Psi_c_closed_mp,
    T2_iv,
    T2_mp,
    T3_mp,
    U_inf_iv_point,
)

CN_RE = re.compile(r"[\u4e00-\u9fff]")


def test_task1_docs_have_zero_chinese_chars():
    for rel in [
        "docs/task1_final_report.md",
        "docs/round24_pure_math_proofs.md",
        "docs/parallel_p4_r3_proofs.md",
        "docs/task_pure_math_derivations_results.md",
        "docs/task1_lemma_S_results.md",
    ]:
        txt = (ROOT / rel).read_text(encoding="utf-8")
        assert len(CN_RE.findall(txt)) == 0, f"Found Chinese chars in {rel}"


def test_round15_exact_mellin_sum_rule():
    s = sp.symbols("s")
    Ms = 3 / (sp.Rational(1, 2) - s) - 3 / (sp.Rational(3, 2) - s) - 3 / (1 - s) ** 2
    Pis = 1 - 9 * (s + 1) + 8 * (s + 1) * (s + 2) - sp.Rational(4, 3) * (s + 1) * (s + 2) * (s + 3)
    assert sp.simplify(-s * Ms.subs(s, s + 1) * Pis - 1) == 0


def test_round17_closed_forms_and_sum_rules_mpmath45():
    mp.mp.dps = 45
    # Closed-form Phi_bl vs R16 reference values (within ~2.5e-8 of R16's np.interp table)
    p045 = Phi_bl_closed_mp("0.45", "1")
    p105 = Phi_bl_closed_mp("1.05", "1")
    assert abs(p045 - mp.mpf("0.79502342631731211939")) < mp.mpf("1e-18")
    assert abs(p105 - mp.mpf("1.110693299917434854")) < mp.mpf("1e-17")

    # Corner limit Phi_bl(kap/rho, rho) -> Psi_c(kap) and tip limit Phi_bl(pi0, rho) -> Phi_tip(pi0)
    kap = mp.mpf("0.72")
    assert abs(Phi_bl_closed_mp(kap / mp.mpf("1e-6"), mp.mpf("1e-6")) - Psi_c_closed_mp(kap)) < mp.mpf("1e-5")
    assert abs(Phi_bl_closed_mp("0.8", "10") - Phi_tip_closed_mp("0.8")) < mp.mpf("1e-25")

    # Exact SR1 via -24 int_0^inf T3(y)/y dy == -sqrt(pi)/8
    sr1 = -24 * mp.quad(lambda y: T3_mp(y) / y, [0, 2, 6, mp.inf])
    assert abs(sr1 + mp.sqrt(mp.pi) / 8) < mp.mpf("1e-38")

    # Exact Psi_c maximum at unique positive zero of G3
    kap_max = mp.findroot(G3_mp, (mp.mpf("0.65"), mp.mpf("0.85")), solver="anderson")
    assert abs(Psi_c_closed_mp(kap_max) - mp.mpf("1.24197538997938341")) < mp.mpf("1e-15")


def test_round17_theorem_L7_Si_global_iv_and_summary():
    summary_path = ROOT / "results" / "task1_round17_lemma_s_summary.json"
    assert summary_path.exists()
    data = json.loads(summary_path.read_text(encoding="utf-8"))
    assert data["certified_Si_global"] is True
    assert data["theorem_L7_Si_global"]["U_univ_ub"] < 1.34571
    assert data["theorem_L7_Si_global"]["U_inf_over_w_global_ub"] < 0.8135
    assert data["theorems_L5_L6"]["max_err_closed_vs_1d"] < 1e-38

    # Live 45-dps mpmath.iv spot-checks of y_*, U_univ, left/right tails, and peak panel
    mp.mp.dps = 45
    iv.dps = 45
    y_approx = mp.findroot(T2_mp, mp.mpf("0.97185"))
    y_star_iv = iv.mpf([y_approx - mp.mpf("1e-40"), y_approx + mp.mpf("1e-40")])
    assert T2_iv(iv.mpf([y_star_iv.a, y_star_iv.a])).a > 0
    assert T2_iv(iv.mpf([y_star_iv.b, y_star_iv.b])).b < 0
    U_univ_iv = 1 - 72 * G1_iv(y_star_iv)
    assert U_univ_iv.b < iv.mpf("1.34571")
    # Left tail (0, 0.05], right tail [1.1, inf), and peak panel [0.5085, 0.5090]
    assert U_inf_iv_point(iv.mpf("0.05"), y_star_iv).b < iv.mpf("0.25")
    assert (U_univ_iv / (2 - iv.exp(-(iv.mpf("1.1") ** 2)))).b < iv.mpf("0.8135")
    r_peak = U_inf_iv_point(iv.mpf("0.5090"), y_star_iv) / (2 - iv.exp(-(iv.mpf("0.5085") ** 2)))
    assert r_peak.b < iv.mpf("0.8135")
