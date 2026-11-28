"""Regression tests for Task 1 Round 18 (Theorems L8a, L8b, and Theorem 4.12):
  - English-only invariant (cn_chars == 0) across all Task 1 docs.
  - Exact SymPy identities & L-monotonicity derivatives of Theorem L8 / Theorem 4.12.
  - Exact 1D chord-length identity for 4D convolution I_00(r1, r2) vs direct 3D integration.
  - Certified summary results/task1_round18_lemma_s_sii_summary.json:
      L_1 = 7.500e+19 (1.520e+06x compression over Round 13's 1.140e26),
      net_L3_k1_ub < 0, all 9 50,000-sample stress-test ratios <= 1.0,
      and live 45-dps mpmath.iv spot check of eval_B_Sii_iv.
"""

from __future__ import annotations

from fractions import Fraction
import json
import math
import pathlib
import re
import sys

import mpmath as mp
from mpmath import iv
import numpy as np
from scipy.special import erfc

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from scripts.task1_round18_lemma_s_sii_and_l1 import (
    build_theorem_L8_constants_iv,
    eval_B_Sii_iv,
    verify_round18_symbolic_identities,
)
from scripts.task1_ultra_tight_cert import pt_iv

CN_RE = re.compile(r"[\u4e00-\u9fff]")


def test_task1_docs_cn_chars_zero():
    for rel in [
        "docs/task1_final_report.md",
        "docs/round24_pure_math_proofs.md",
        "docs/parallel_p4_r3_proofs.md",
        "docs/task_pure_math_derivations_results.md",
        "docs/task1_lemma_S_results.md",
    ]:
        txt = (ROOT / rel).read_text(encoding="utf-8")
        assert len(CN_RE.findall(txt)) == 0, f"Found Chinese chars in {rel}"


def test_round18_symbolic_identities():
    verify_round18_symbolic_identities()


def test_round18_exact_chord_length_I00_identity():
    sqpi = math.sqrt(math.pi)
    T_vec = lambda x: -2 * sqpi * x * erfc(x) + (-x ** 4 / 3 + 1.5 * x ** 2 + 0.5) * np.exp(-x * x)
    T1_vec = lambda y: -sqpi * y ** 2 * erfc(y) + (y ** 3 / 6 + y / 2) * np.exp(-y * y)

    r1, r2 = 0.7, 0.4
    a, b = (r1 - r2) ** 2, (r1 + r2) ** 2
    xg, wg = np.polynomial.legendre.leggauss(36)
    phi = 0.25 * math.pi * (xg + 1.0)
    wphi = 0.25 * math.pi * wg
    u = a + (b - a) * np.sin(phi) ** 2
    du = 2.0 * (b - a) * np.sin(phi) * np.cos(phi) * wphi
    v1d = math.pi * float(np.sum(du * T1_vec(u) * np.sqrt((b - u) * (u - a)) / (2.0 * u)))

    x, w = np.polynomial.legendre.leggauss(48)
    r = 0.5 * r2 * (x + 1); wr = 0.5 * r2 * w
    s = 0.5 * r1 * (x + 1); ws = 0.5 * r1 * w
    th = np.linspace(0, 2 * math.pi, 96, endpoint=False); dth = 2 * math.pi / 96
    tot = 0.0
    for ri, wri in zip(r, wr):
        d2 = ri * ri + s[:, None] ** 2 - 2 * ri * s[:, None] * np.cos(th[None, :])
        tot += wri * ri * np.sum(ws * s * np.sum(T_vec(d2), axis=1) * dth)
    v3d = 2 * math.pi * tot
    assert abs(v1d - v3d) < 1e-12


def test_round18_theorem_412_and_sii_summary():
    p = ROOT / "results" / "task1_round18_lemma_s_sii_summary.json"
    assert p.exists()
    data = json.loads(p.read_text(encoding="utf-8"))
    assert data["certified"] is True
    c412 = data["theorem_412_L1_cert"]
    assert c412["L1"] <= 7.50001e19
    assert c412["net_L3_k1_ub"] < -0.05
    assert c412["compression_vs_r13"] > 1.5e6
    assert c412["sii_scaling_a0_17"]["1e32"] < 0.05

    for k, val in data["stress_test_ratios"].items():
        if k == "x01_min_slack_ge_0":
            assert val >= -1e-10
        else:
            assert val <= 1.0 + 1e-11, f"Stress test failed for {k}: {val}"

    # Live 45-dps mpmath.iv spot-check of eval_B_Sii_iv using certified kernel bounds
    mp.mp.dps = 45
    iv.dps = 45
    consts_iv = {k: iv.mpf(str(v)) for k, v in data["kernel_constants_iv_ub"].items()}
    C = build_theorem_L8_constants_iv(consts_iv, lam_frac=Fraction(7, 10))
    L_chk = iv.mpf(10) ** 32
    v_chk = 17 * (L_chk ** pt_iv(Fraction(-1, 4)))
    pip_chk = pt_iv(Fraction(1, 2)) * v_chk * iv.sqrt(L_chk)
    bs_chk = eval_B_Sii_iv(v_chk, pip_chk, L_chk, C)
    assert bs_chk.b < iv.mpf("0.05")
