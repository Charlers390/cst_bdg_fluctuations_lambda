"""Unit & regression audit for Round 14 exact lightcone moments cache and 2nd-order Taylor bound."""

from fractions import Fraction
import pathlib
import pickle

import mpmath as mp
from mpmath import iv
import numpy as np
import pytest
import sympy as sp

ROOT = pathlib.Path(__file__).resolve().parents[1]
CACHE_PATH = ROOT / "results" / "round14_exact_moments_cache.pkl"


@pytest.mark.skipif(not CACHE_PATH.exists(), reason="Round 14 exact moments cache not built")
def test_round14_exact_moments_cache_and_gl44():
    with open(CACHE_PATH, "rb") as f:
        cached = pickle.load(f)
    Eu = cached["Eu"]
    P2, F2, PF = cached["syms"]
    C_mk = cached["C_mk"]
    D_jk = cached["D_jk"]

    assert len(Eu) == 10
    assert D_jk[(0, 0)] == Fraction(1, 1455300)
    assert C_mk[(1, 0)] == Fraction(1, 35280)
    assert C_mk[(1, 1)] == Fraction(953, 582120000)

    # Independent 2D Gauss-Legendre 44 quadrature check on highest-order entries
    gx, gw = np.polynomial.legendre.leggauss(44)
    un = 0.5 * (gx + 1.0)
    wu = 0.5 * gw
    U, S = np.meshgrid(un, un, indexing="ij")
    V = U * S
    W2 = np.outer(wu, wu) * U * 12.0 * ((U - V) ** 2)
    P2g = U * V
    F2g = (1.0 - U) * (1.0 - V)
    PFg = 0.5 * (U * (1.0 - V) + V * (1.0 - U))
    VM = P2g ** 2
    VP = F2g ** 2

    def eval_eu(k: int):
        terms = [(a, b, c, float(cf)) for (a, b, c), cf in sp.Poly(Eu[k], P2, F2, PF).terms()]
        return sum(cf * (P2g ** a) * (F2g ** b) * (PFg ** c) for a, b, c, cf in terms)

    Eu9 = eval_eu(9)
    Eu8 = eval_eu(8)

    gl_c25_9 = float(np.sum(W2 * (VP ** 25) * VM * VP * Eu9))
    assert abs(gl_c25_9 - float(C_mk[(25, 9)])) / float(C_mk[(25, 9)]) < 1e-12

    gl_d8_9 = float(np.sum(W2 * ((VM * VP) ** 2) * Eu8 * Eu9))
    assert abs(gl_d8_9 - float(D_jk[(8, 9)])) / float(D_jk[(8, 9)]) < 1e-12

    gl_d9_9 = float(np.sum(W2 * ((VM * VP) ** 2) * Eu9 * Eu9))
    assert abs(gl_d9_9 - float(D_jk[(9, 9)])) / float(D_jk[(9, 9)]) < 1e-12


@pytest.mark.skipif(not CACHE_PATH.exists(), reason="Round 14 exact moments cache not built")
def test_round14_exact_covariant_moments_45dps_symmetry():
    """Verify exact (u, v) <-> (1-v, 1-u) past/future reflection symmetry of E[u^k | c] in 45-digit mpmath.iv."""
    iv.dps = 45
    mp.mp.dps = 45
    with open(CACHE_PATH, "rb") as f:
        cached = pickle.load(f)
    Eu = cached["Eu"]
    P2, F2, PF = cached["syms"]

    u1, v1 = iv.mpf("0.73"), iv.mpf("0.29")
    u2, v2 = 1 - v1, 1 - u1

    def eval_iv(expr, u_v, v_v):
        p2 = u_v * v_v
        f2 = (1 - u_v) * (1 - v_v)
        pf = (u_v * (1 - v_v) + v_v * (1 - u_v)) / 2
        tot = iv.mpf(0)
        for (a, b, c), cf in sp.Poly(expr, P2, F2, PF).terms():
            tot += (iv.mpf(int(cf.p)) / iv.mpf(int(cf.q))) * (p2 ** a) * (f2 ** b) * (pf ** c)
        return tot

    for k in (5, 7, 8, 9):
        val1 = eval_iv(Eu[k], u1, v1)
        val2 = eval_iv(Eu[k], u2, v2)
        diff = val1 - val2
        assert abs(float(diff.a)) < 1e-40 and abs(float(diff.b)) < 1e-40
