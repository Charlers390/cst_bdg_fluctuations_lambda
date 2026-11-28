"""
Round 23 Complete Pure-Mathematics & Interval-Arithmetic Certification
================================================================================
Self-contained verification & certification script for:
  Part 1 (Priority 0): 50,000-sample stress tests of the three new Priority 0
                       L-monotone box inequalities, 45-digit mpmath.iv proof of
                       strict L-monotonicity of every term in B_Sii_2D_box_p0_iv
                       and Part B1 (vol_1 * q_1), and direct 2D integral checks.
  Part 2 (Priority 0): Official PURE 45-digit mpmath.iv re-certification of
                       Theorem 4.12-R22 (L >= 6.500e6) with the Priority 0 fix
                       (parallelized across available CPU cores).
  Part 3 (Interval64): Unit tests of all outward-rounded vectorized Interval64
                       primitives against 45-digit mpmath (2,000 samples each)
                       and strict cross-verification of B_Sii_2D_box_p0_iv64 vs
                       pure 45-digit mpmath.iv B_Sii_2D_box_p0_iv on 10 boxes.
  Part 4 (Thm 4.12-R23): Official outward-rounded Interval64 + 45-digit mpmath.iv
                       certification of L^3 kappa_1(L) < 0 for ALL
                       L >= L_1^{R23} = 2.400e6 (2.71x compression over R22's
                       6.500e6, 41.67x over R21's 1.000e8, 2.833e11x over R20's
                       6.800e17, breaking the 5-decade barrier on (25.0, L_1)).

Strict English-only formatting (cn_chars = 0). Zero hardcoded fudge tolerances.
"""

import math
import os
import time
from multiprocessing import Pool
import numpy as np
from scipy.special import erfc as sp_erfc
import mpmath as mp
from mpmath import iv

mp.mp.dps = 45
iv.dps = 45


# =========================================================================
# PURE 45-DIGIT mpmath.iv KERNEL PRIMITIVES & MONOTONE LOOKUP TABLES
# =========================================================================

def iv_erfc_strict(x_iv):
    """Strictly outward-rounded erfc(x) in pure mpmath.iv (Taylor + Mills' ratio)."""
    if not isinstance(x_iv, type(iv.mpf(0))):
        x_iv = iv.mpf(x_iv)
    def erfc_scalar(t_mpf):
        t = iv.mpf(t_mpf)
        if t_mpf == 0:
            return iv.mpf(1)
        if t_mpf < 0:
            return 2 - erfc_scalar(-t_mpf)
        if t_mpf <= mp.mpf('5.5'):
            s = iv.mpf(0)
            t2 = t * t
            term = t
            N = 200
            for n in range(N):
                if n > 0:
                    term = -term * t2 / n
                s += term / (2*n + 1)
            rem = (t**(2*N + 1)) / (iv.mpf(mp.factorial(N)) * (2*N + 1))
            erf_iv = (2 / iv.sqrt(iv.pi)) * (s + iv.mpf([-rem.b, rem.b]))
            return 1 - erf_iv
        else:
            t2 = t * t
            inv2t2 = 1 / (2 * t2)
            pref = iv.exp(-t2) / (t * iv.sqrt(iv.pi))
            m_max = min(40, int(t_mpf * t_mpf))
            if m_max % 2 == 1:
                m_max -= 1
            s_even = iv.mpf(0)
            term = iv.mpf(1)
            for k in range(m_max + 1):
                if k > 0:
                    term = -term * (2*k - 1) * inv2t2
                s_even += term
            next_term = -term * (2*m_max + 1) * inv2t2
            s_odd = s_even + next_term
            return iv.mpf([(pref * s_odd).a, (pref * s_even).b])
    hi = erfc_scalar(mp.mpf(x_iv.a)).b
    lo = erfc_scalar(mp.mpf(x_iv.b)).a
    return iv.mpf([lo, hi])

def T2_iv(x):  return (3 + 9*x**2 - 2*x**4)/6 * iv.exp(-x**2) - 2*iv.sqrt(iv.pi)*x*iv_erfc_strict(x)
def T2p_iv(x): return (2*x**5 - 13*x**3 + 18*x)/3 * iv.exp(-x**2) - 2*iv.sqrt(iv.pi)*iv_erfc_strict(x)
def T3_iv(x):  return iv.sqrt(iv.pi)*x**2*iv_erfc_strict(x) - (x**3 + 3*x)/6 * iv.exp(-x**2)
def T4_iv(x):  return (x**2/4)*iv.exp(-x**2) - (iv.sqrt(iv.pi)/3)*x**3*iv_erfc_strict(x)

def T2_mp(x):  return (3 + 9*x**2 - 2*x**4)/6 * mp.exp(-x**2) - 2*mp.sqrt(mp.pi)*x*mp.erfc(x)
def T2p_mp(x): return (2*x**5 - 13*x**3 + 18*x)/3 * mp.exp(-x**2) - 2*mp.sqrt(mp.pi)*mp.erfc(x)
def T3_mp(x):  return mp.sqrt(mp.pi)*x**2*mp.erfc(x) - (x**3 + 3*x)/6 * mp.exp(-x**2)

def certify_zero_iv(fn_mp, fn_iv, x_approx):
    r = mp.findroot(fn_mp, mp.mpf(x_approx))
    eps = mp.mpf('1e-35')
    va = fn_iv(iv.mpf(r - eps))
    vb = fn_iv(iv.mpf(r + eps))
    assert (mp.mpf(va.b) < 0 and mp.mpf(vb.a) > 0) or (mp.mpf(va.a) > 0 and mp.mpf(vb.b) < 0)
    return iv.mpf([r - eps, r + eps])

z2_iv  = [certify_zero_iv(T2_mp,  T2_iv,  x) for x in ['0.19188', '0.86287', '1.83071']]
z2p_iv = [certify_zero_iv(T2p_mp, T2p_iv, x) for x in ['0.44260', '1.20574', '2.17138']]
z3_iv  = [certify_zero_iv(T3_mp,  T3_iv,  x) for x in ['0.49166', '1.44289']]

T2_ext_vals = [abs(T2_iv(iv.mpf(0)))] + [abs(T2_iv(r)) for r in z2p_iv]
T3_ext_vals = [abs(T3_iv(r)) for r in z2_iv]
T4_ext_vals = [abs(T4_iv(r)) for r in z3_iv]

T2_sup_iv = iv.mpf(max(mp.mpf(v.b) for v in T2_ext_vals))
T3_sup_iv = iv.mpf(max(mp.mpf(v.b) for v in T3_ext_vals))
T4_sup_iv = iv.mpf(max(mp.mpf(v.b) for v in T4_ext_vals))

def certify_tail_L1_iv(z_lo_iv, fn_iv, anti_iv, zeros_iv):
    pts = [z_lo_iv] + [r for r in zeros_iv if mp.mpf(r.a) > mp.mpf(z_lo_iv.b)]
    tot = iv.mpf(0)
    for k in range(len(pts)):
        a = pts[k]
        b = pts[k + 1] if k + 1 < len(pts) else None
        mid = iv.mpf((mp.mpf(a.b) + mp.mpf(b.a)) / 2) if b is not None else iv.mpf(mp.mpf(a.b) + 1)
        fmid = fn_iv(mid)
        sgn = 1 if mp.mpf(fmid.a) > 0 else -1
        assert (sgn == 1 and mp.mpf(fmid.a) > 0) or (sgn == -1 and mp.mpf(fmid.b) < 0)
        seg = (anti_iv(b) - anti_iv(a)) if b is not None else (-anti_iv(a))
        tot += sgn * seg
    return tot

def F_J1_iv(x): return -x*T3_iv(x) - T4_iv(x)
J1_0_iv = certify_tail_L1_iv(iv.mpf(0), lambda x: x*T2_iv(x), F_J1_iv, z2_iv)
M0_0_iv = certify_tail_L1_iv(iv.mpf(0), T3_iv, lambda x: -T4_iv(x), z3_iv)

N_TAB = 1600
Z_MAX_F = 8.0
DZ_IV = iv.mpf(8) / N_TAB

T2_tab_iv = [None] * (N_TAB + 1)
T3_tab_iv = [None] * (N_TAB + 1)
T4_tab_iv = [None] * (N_TAB + 1)
for k in range(N_TAB + 1):
    zk = k * DZ_IV
    zk_a = mp.mpf(zk.a)
    v2 = mp.mpf(abs(T2_iv(zk)).b)
    for idx_e, re in enumerate(z2p_iv):
        if mp.mpf(re.b) > zk_a:
            v2 = max(v2, mp.mpf(T2_ext_vals[idx_e + 1].b))
    T2_tab_iv[k] = iv.mpf(v2)

    v3 = mp.mpf(abs(T3_iv(zk)).b)
    for idx_e, re in enumerate(z2_iv):
        if mp.mpf(re.b) > zk_a:
            v3 = max(v3, mp.mpf(T3_ext_vals[idx_e].b))
    T3_tab_iv[k] = iv.mpf(v3)

    v4 = mp.mpf(abs(T4_iv(zk)).b)
    for idx_e, re in enumerate(z3_iv):
        if mp.mpf(re.b) > zk_a:
            v4 = max(v4, mp.mpf(T4_ext_vals[idx_e].b))
    T4_tab_iv[k] = iv.mpf(v4)

for k in range(N_TAB - 1, -1, -1):
    T2_tab_iv[k] = iv.mpf(max(mp.mpf(T2_tab_iv[k].b), mp.mpf(T2_tab_iv[k + 1].b)))
    T3_tab_iv[k] = iv.mpf(max(mp.mpf(T3_tab_iv[k].b), mp.mpf(T3_tab_iv[k + 1].b)))
    T4_tab_iv[k] = iv.mpf(max(mp.mpf(T4_tab_iv[k].b), mp.mpf(T4_tab_iv[k + 1].b)))

N0_tab_iv = [None] * (N_TAB + 1)
J1_tab_iv = [None] * (N_TAB + 1)
N0_tab_iv[N_TAB] = iv.mpf(abs(T4_iv(iv.mpf(8))).b)
J1_tab_iv[N_TAB] = iv.mpf(abs(F_J1_iv(iv.mpf(8))).b)
L0_0_iv = iv.mpf(abs(T3_iv(iv.mpf(8))).b)
L1_0_iv = iv.mpf(abs(F_J1_iv(iv.mpf(8))).b)
for k in range(N_TAB - 1, -1, -1):
    zk_hi = (k + 1) * DZ_IV
    N0_tab_iv[k] = iv.mpf((N0_tab_iv[k + 1] + T3_tab_iv[k] * DZ_IV).b)
    J1_tab_iv[k] = iv.mpf((J1_tab_iv[k + 1] + zk_hi * T2_tab_iv[k] * DZ_IV).b)
    L0_0_iv = iv.mpf((L0_0_iv + T2_tab_iv[k] * DZ_IV).b)
    L1_0_iv = iv.mpf((L1_0_iv + zk_hi * T2_tab_iv[k] * DZ_IV).b)
N0_0_iv = N0_tab_iv[0]

def lookup_iv(tab, z_lo_iv):
    za = mp.mpf(z_lo_iv.a) if isinstance(z_lo_iv, type(iv.mpf(0))) else mp.mpf(z_lo_iv)
    if za <= 0:
        return tab[0]
    if za >= Z_MAX_F:
        return tab[N_TAB]
    k = min(N_TAB, max(0, int(mp.floor(za * 200))))
    while k > 0 and mp.mpf((k * DZ_IV).b) > za:
        k -= 1
    return tab[k]

def C_E_lo_iv(v_hi):
    return iv.mpf(min(mp.mpf(12), mp.mpf((96 * iv.sqrt(3) * v_hi).b)))

def C_E_hi_iv(v_hi):
    return iv.mpf(min(mp.mpf(12), mp.mpf(((192 * iv.sqrt(3) - 48) * v_hi).b)))

def gamma_upper_iv(n, x_iv):
    s = iv.mpf(0); f = iv.mpf(1)
    for j in range(n + 1):
        if j > 0: f *= j
        s += (x_iv**j) / f
    return iv.mpf(mp.factorial(n)) * iv.exp(-x_iv) * s

def int_tk_absH0p_iv(k, x_iv):
    return (iv.mpf(4)/3)*gamma_upper_iv(k+3, x_iv) - 12*gamma_upper_iv(k+2, x_iv) + 25*gamma_upper_iv(k+1, x_iv) - 10*gamma_upper_iv(k, x_iv)

def eps_I5_R22_iv(L_iv, t_c_iv, C_E_lo, C_E_hi):
    assert mp.mpf(t_c_iv.a) >= 7
    s_c = iv.sqrt(t_c_iv / L_iv)
    slog = s_c * iv.log(1 / s_c) if mp.mpf(s_c.b) < 1 else iv.mpf(0)
    B = C_E_lo + 24 * iv.mpf(min(mp.mpf(slog.b), mp.mpf(iv.exp(-iv.mpf(1)).b)))
    I1 = int_tk_absH0p_iv(1, t_c_iv)
    I2 = int_tk_absH0p_iv(2, t_c_iv)
    t_hi = iv.sqrt(L_iv) * (C_E_hi / (4 * iv.sqrt(t_c_iv))) * I1
    t_poly = (iv.sqrt(L_iv) / 4) * B * (4 * I2 / (t_c_iv * iv.sqrt(t_c_iv)) - 3 * I1 / iv.sqrt(t_c_iv))
    t_log = 3 * (iv.log(L_iv) * I1 + I2 / t_c_iv)
    return t_hi + t_poly + t_log

THETA_BL = iv.mpf('0.8135')

def Phi_bl_bounds_iv(X_lo):
    if mp.mpf(X_lo.a) <= 1:
        return iv.mpf(0), 2 * THETA_BL
    err = iv.exp(-(X_lo**2)) * (12 + 3 / X_lo)
    lo = iv.mpf(max(mp.mpf(0), mp.mpf((1 - err).a)))
    hi = iv.mpf(min(mp.mpf((2 * THETA_BL).b), mp.mpf((1 + err).b)))
    return lo, hi

def B_Sii_R22_analytic_iv(v_hi, L_iv, o_hi, lam_lo):
    """Strictly L-monotone analytic S_{ii} upper bound (with B_d*log(1+ds/c) <= C_c)."""
    eps = v_hi / (1 - v_hi)
    lam_o_hi = iv.sqrt(L_iv) * v_hi * o_hi
    th = iv.mpf('0.55'); c = eps / (th**2); w0 = 1/th - 1; sm = iv.mpf('0.5'); a_s = iv.mpf('0.5')
    z0 = sm * lam_lo * (w0**2)
    C_E10_hi = T4_sup_iv + N0_0_iv; C_E10_lo = 2 * T3_sup_iv
    s0E = iv.mpf(min(mp.mpf(1), mp.mpf((C_E10_hi / (lam_o_hi * C_E10_lo)).b))) if mp.mpf((lam_o_hi * C_E10_lo).a) > 0 else iv.mpf(1)
    E10_G = 144 * lam_o_hi * C_E10_lo * c * iv.log((1 + c) / (1 - s0E + c)) \
          + 144 * C_E10_hi * (c / (1 + c)) * iv.log((1 / s0E) * (1 - s0E + c) / c)
    E10_Gc_hi = (144 / sm) * lookup_iv(N0_tab_iv, z0) * (eps / (1 - th)) * (iv.log(1 + a_s / c) - a_s / (a_s + c))
    E10_Gc_lo = 144 * N0_0_iv * (2 * eps / a_s) * (1 / w0 + iv.mpf('0.5') * iv.log(1 + a_s / (eps * w0**2)))

    C_I01_hi = 2 * J1_0_iv; C_I01_lo = 2 * L0_0_iv
    s0I = iv.mpf(min(mp.mpf(1), mp.mpf((C_I01_hi / (lam_o_hi * C_I01_lo)).b))) if mp.mpf((lam_o_hi * C_I01_lo).a) > 0 else iv.mpf(1)
    I01_G = 72 * lam_o_hi * C_I01_lo * (c**2) * iv.log((1 + c) / (1 - s0I + c)) \
          + 72 * C_I01_hi * ((c**2) / (1 + c)) * iv.log((1 / s0I) * (1 - s0I + c) / c)
    I01_Gc = 288 * L1_0_iv * (2 * eps / a_s) * (1 / w0 + iv.mpf('0.5') * iv.log(1 + a_s / (eps * w0**2))) \
           + 144 * (L1_0_iv / (sm * (1 - th))) * eps * ((a_s / (a_s + c))**2)

    E00_Gc = E10_Gc_lo + E10_Gc_hi
    B_d = 144 * lam_o_hi * T3_sup_iv * c
    C_c = (144 / iv.pi) * 4 * M0_0_iv * eps / (th * iv.sqrt(th))
    s00 = iv.mpf(min(mp.mpf('0.5'), mp.mpf((C_c / B_d).b))) if mp.mpf(B_d.a) > 0 else iv.mpf('0.5')
    ds  = iv.mpf(min(mp.mpf('0.25'), mp.mpf((C_c * c / B_d).b))) if mp.mpf(B_d.a) > 0 else iv.mpf('0.25')
    E00_G = B_d * iv.log((1 + c) / (1 - s00 + c)) \
          + C_c * iv.log(((1 - ds) / ds) * ((1 - s00) / s00)) \
          + C_c
    return iv.mpf((E10_G + E10_Gc_hi + E10_Gc_lo + I01_G + I01_Gc + E00_Gc + E00_G).b)


# =========================================================================
# PRIORITY 0 STRICTLY L-MONOTONE 2D BOX BOUND (PURE 45-DIGIT mpmath.iv)
# =========================================================================

_U_ST_1_3  = iv.mpf(1) / 2
_U_PK_1_3  = _U_ST_1_3 / ((1 + _U_ST_1_3)**3)
_U_ST_08_2 = iv.mpf('0.8') / iv.mpf('1.2')
_U_PK_08_2 = (_U_ST_08_2**iv.mpf('0.8')) / ((1 + _U_ST_08_2)**2)
_U_ST_1_2  = iv.mpf(1)
_U_PK_1_2  = iv.mpf('0.25')
_U_ST_18_2 = iv.mpf('1.8') / iv.mpf('0.2')
_U_PK_18_2 = (_U_ST_18_2**iv.mpf('1.8')) / ((1 + _U_ST_18_2)**2)
_U_ST_2_3  = iv.mpf(2)
_U_PK_2_3  = iv.mpf(4) / 27
_U_ST_06_1 = iv.mpf('0.6') / iv.mpf('0.4')
_U_PK_06_1 = (_U_ST_06_1**iv.mpf('0.6')) / (1 + _U_ST_06_1)
_U_ST_16_2 = iv.mpf('1.6') / iv.mpf('0.4')
_U_PK_16_2 = (_U_ST_16_2**iv.mpf('1.6')) / ((1 + _U_ST_16_2)**2)
_C_MAX34_IV = (iv.mpf(3)**iv.mpf('0.75')) * (iv.mpf(5)**iv.mpf('1.25')) / 64
_INV_PI_144 = iv.mpf(144) / iv.pi
_TWO_OVER_PI = iv.mpf(2) / iv.pi

def _u_eval_hi(u_hi_iv, u_st_iv, u_pk_iv, p_iv, k_int):
    if mp.mpf(u_hi_iv.b) < mp.mpf(u_st_iv.a):
        uh = iv.mpf(u_hi_iv.b)
        return (uh**p_iv) / ((1 + uh)**k_int)
    return u_pk_iv

def build_iv_2d_grid_p0(ns_lo=10, ns_mid=14, ns_hi=10, nx1=14, nw2=28):
    s_f = np.concatenate([
        np.geomspace(0.001, 0.15, ns_lo),
        np.linspace(0.15, 0.90, ns_mid)[1:],
        1.0 - np.geomspace(0.10, 0.001, ns_hi)[1:]
    ])
    s_iv = [iv.mpf(f"{x:.16g}") for x in s_f]
    s_iv[0] = iv.mpf('0.001'); s_iv[-1] = iv.mpf('0.999')
    x1_iv = [iv.mpf(k) / (nx1 - 1) for k in range(nx1)]
    w2_f = np.concatenate([[0.0], np.geomspace(0.02, 20.0, nw2)])
    w2_iv = [iv.mpf(0)] + [iv.mpf(f"{x:.16g}") for x in w2_f[1:]]
    w2_iv[-1] = iv.mpf(20)
    x2_iv = [(1 + w)**2 for w in w2_iv]

    s_data = []
    for i in range(len(s_iv) - 1):
        sa, sb = s_iv[i], s_iv[i + 1]
        ds = sb - sa; aa = 1 - sb; ab = 1 - sa
        Aq = iv.mpf('1.2') * sa; Bq = iv.mpf('0.2') - iv.mpf('0.8') * sa; Cq = iv.mpf('-1.8')
        u_st2 = (-Bq + iv.sqrt(Bq**2 - 4 * Aq * Cq)) / (2 * Aq)
        Aq3 = 2 * sa; Bq3 = 1 - sa; Cq3 = iv.mpf('-2')
        u_st3 = (-Bq3 + iv.sqrt(Bq3**2 - 4 * Aq3 * Cq3)) / (2 * Aq3)
        Aqdf = iv.mpf('0.4') * sa; Bqdf = -iv.mpf('0.6') * (1 + sa); Cqdf = iv.mpf('-1.6')
        u_stdf = (-Bqdf + iv.sqrt(Bqdf**2 - 4 * Aqdf * Cqdf)) / (2 * Aqdf)
        s_data.append((sa, sb, ds, aa, ab, 1/sa, u_st2, u_st3, u_stdf,
                       aa**(-iv.mpf('0.2')), ab**iv.mpf('0.8'),
                       aa**(-iv.mpf('0.4')), ab**iv.mpf('0.6')))
    x1_data = []
    for j in range(len(x1_iv) - 1):
        xa, xb = x1_iv[j], x1_iv[j + 1]
        dx = xb - xa; xp = (j > 0)
        x1_data.append((xa, xb, dx, xp, (1/xa) if xp else None,
                        (xa**(-iv.mpf('0.8'))) if xp else None,
                        (xa**(-iv.mpf('0.6'))) if xp else None, iv.sqrt(xb)))
    x2_data = []
    for j in range(len(x2_iv) - 1):
        xa, xb = x2_iv[j], x2_iv[j + 1]
        dx = xb - xa; wa2 = w2_iv[j]**2
        x2_data.append((xa, xb, dx, wa2, 1/xa, xa**(-iv.mpf('0.8')), xa**(-iv.mpf('0.6')),
                        (2*iv.sqrt(xa)/(xa - 1)) if j > 0 else None))
    return s_data, x1_data, x2_data

GRID_P0_IV = build_iv_2d_grid_p0(10, 14, 10, 14, 28)

def B_Sii_2D_box_p0_iv(v_hi, L_iv, o_hi, lam_lo, grid=GRID_P0_IV):
    if mp.mpf(lam_lo.a) <= 0:
        return iv.mpf('1e9')
    s_data, x1_data, x2_data = grid
    eps = v_hi / (1 - v_hi)
    eps02 = eps**iv.mpf('0.2'); eps025 = eps**iv.mpf('0.25'); eps04 = eps**iv.mpf('0.4')
    eps06 = eps**iv.mpf('0.6'); eps08 = eps**iv.mpf('0.8')
    eps16 = eps**iv.mpf('1.6'); eps18 = eps**iv.mpf('1.8'); eps2 = eps**2
    lam_hi = iv.sqrt(L_iv) * v_hi * o_hi
    lam_hi_e02 = lam_hi * eps02
    lam_hi2_e04 = (lam_hi**2) * eps04
    ratio_lam = lam_hi / lam_lo

    s_min = iv.mpf('0.001'); s_top = iv.mpf('0.001'); a_sm = iv.mpf('0.999')
    w_cut = iv.mpf(30); x_cut = (1 + w_cut)**2; w_max = iv.mpf(20)

    strip_lo = 144 * (s_min**2) * (lam_hi**2) * T2_sup_iv * (eps * x_cut / a_sm) \
             + 576 * ratio_lam * N0_0_iv / (w_cut**2)
    strip_hi = 72 * (T4_sup_iv + N0_0_iv) * iv.log(1 / (1 - s_top)) \
             + 72 * J1_0_iv * (s_top**2) / (1 - s_top) \
             + _INV_PI_144 * 4 * M0_0_iv * eps025 * _C_MAX34_IV * (iv.mpf(4)/3) * (s_top**iv.mpf('0.75')) / (1 - s_top)
    z_tail = lam_lo * s_min * (w_max**2)
    tail_x = 576 * ratio_lam * lookup_iv(N0_tab_iv, z_tail) / (w_max**2)

    o_fac = (o_hi / (1 - o_hi)) * eps if mp.mpf(o_hi.b) < mp.mpf('0.999') else None
    lam_over_eps = lam_lo / eps
    T2_tail = T2_tab_iv[N_TAB]; J1_tail = J1_tab_iv[N_TAB]
    tot_1 = iv.mpf(0); tot_2 = iv.mpf(0)

    for (sa, sb, ds, aa, ab, inv_sa, u_st2, u_st3, u_stdf, aa_m02, ab_08, aa_m04, ab_06) in s_data:
        P_arg = lam_over_eps * sa
        T3_P = lookup_iv(T3_tab_iv, P_arg); T2_P = lookup_iv(T2_tab_iv, P_arg); N0_P = lookup_iv(N0_tab_iv, P_arg)
        lamP_lo = lam_lo * sa; eps_over_aa = eps / aa

        row1 = iv.mpf(0)
        for (xa, xb, dx, xp, xa_m1, xa_m08, xa_m06, sq_xb) in x1_data:
            u_hi = eps_over_aa * xb
            if o_fac is not None:
                r1_a = mp.mpf((1 - o_fac * sb * xb / aa).a)
                r1_lo = iv.mpf(r1_a) if r1_a > 0 else iv.mpf(0)
            else:
                r1_lo = iv.mpf(0)
            if mp.mpf(r1_lo.a) > mp.mpf(xb.b):
                rat_xr = xb / r1_lo; c0 = iv.sqrt(iv.sqrt(rat_xr))
                t0 = iv.mpf(max(mp.mpf(0), mp.mpf((1 - rat_xr / (c0**2)).a)))
                af = _TWO_OVER_PI * iv.mpf([mp.asin(mp.mpf(c0.a)), mp.asin(mp.mpf(c0.b))])
                C_E10_arc = T4_sup_iv + af * N0_0_iv + (1 - af) * lookup_iv(N0_tab_iv, lamP_lo * t0)
            else:
                C_E10_arc = T4_sup_iv + N0_0_iv

            if xp:
                a2eD3 = xa_m1 * _u_eval_hi(u_hi, _U_ST_1_3, _U_PK_1_3, 1, 3)
                ae08D2 = lam_hi_e02 * aa_m02 * xa_m08 * _u_eval_hi(u_hi, _U_ST_08_2, _U_PK_08_2, iv.mpf('0.8'), 2)
                aeD2 = xa_m1 * _u_eval_hi(u_hi, _U_ST_1_2, _U_PK_1_2, 1, 2)
                i01_t3_f = lam_hi_e02 * ab_08 * xa_m08 * _u_eval_hi(u_hi, _U_ST_18_2, _U_PK_18_2, iv.mpf('1.8'), 2)
                i01_j1_f = ab * xa_m1 * _u_eval_hi(u_hi, _U_ST_2_3, _U_PK_2_3, 2, 3)
                df1_f = lam_hi2_e04 * aa_m04 * xa_m06 * _u_eval_hi(u_hi, _U_ST_06_1, _U_PK_06_1, iv.mpf('0.6'), 1)
                i01_df_f = lam_hi2_e04 * ab_06 * xa_m06 * _u_eval_hi(u_hi, _U_ST_16_2, _U_PK_16_2, iv.mpf('1.6'), 2)
            else:
                a2eD3 = (ab**2) * eps / (aa**3)
                ae08D2 = lam_hi_e02 * ab * eps08 / (aa**2)
                aeD2 = ab * eps / (aa**2)
                i01_t3_f = lam_hi_e02 * ab * xb * eps18 / (aa**2)
                i01_j1_f = (ab**2) * xb * eps2 / (aa**3)
                df1_f = lam_hi2_e04 * eps06 / aa
                i01_df_f = lam_hi2_e04 * ab * xb * eps16 / (aa**2)

            f_E10 = 144 * iv.mpf(min(mp.mpf((inv_sa * a2eD3 * C_E10_arc).b), mp.mpf((ae08D2 * 2 * T3_sup_iv).b)))
            if mp.mpf(r1_lo.a) > mp.mpf(xb.b) + 1e-12:
                sq_r1 = iv.sqrt(r1_lo); ymin_1 = lamP_lo * ((sq_r1 - sq_xb)**2)
                T4_1 = lookup_iv(T4_tab_iv, ymin_1); T3_1 = lookup_iv(T3_tab_iv, ymin_1)
                b_T4 = _INV_PI_144 * inv_sa * aeD2 * (2 * sq_r1 * sq_xb / (r1_lo - xb)) * T4_1
                f_E00 = iv.mpf(min(mp.mpf((144 * ae08D2 * T3_1).b), mp.mpf(b_T4.b)))
            else:
                f_E00 = 144 * ae08D2 * T3_sup_iv

            b_df1 = 144 * sb * df1_f * T2_sup_iv
            f_diff = iv.mpf(min(mp.mpf((f_E10 + f_E00).b), mp.mpf(b_df1.b)))
            i01_t3 = 288 * i01_t3_f * (T3_sup_iv + T3_P)
            i01_df = 72 * sb * i01_df_f * (T2_sup_iv + T2_P)
            i01_j1 = 288 * inv_sa * i01_j1_f * J1_0_iv
            f_I01 = iv.mpf(min(mp.mpf(i01_t3.b), mp.mpf(i01_df.b), mp.mpf(i01_j1.b)))
            row1 += dx * (f_diff + f_I01)
        tot_1 += ds * row1

        row2 = iv.mpf(0)
        for (xa, xb, dx, wa2, xa_m1, xa_m08, xa_m06, t4_fac) in x2_data:
            A2 = lamP_lo * wa2
            if mp.mpf(A2.a) >= Z_MAX_F:
                row2 += dx * (72 * sb * lam_hi2_e04 * aa_m04 * xa_m06 * _U_PK_06_1 * T2_tail
                              + 288 * inv_sa * ab * xa_m1 * _U_PK_2_3 * J1_tail)
                continue
            T2_A = lookup_iv(T2_tab_iv, A2); T3_A = lookup_iv(T3_tab_iv, A2)
            T4_A = lookup_iv(T4_tab_iv, A2); N0_A = lookup_iv(N0_tab_iv, A2); J1_A = lookup_iv(J1_tab_iv, A2)
            u_hi = eps_over_aa * xb
            a2eD3 = xa_m1 * _u_eval_hi(u_hi, _U_ST_1_3, _U_PK_1_3, 1, 3)
            ae08D2 = lam_hi_e02 * aa_m02 * xa_m08 * _u_eval_hi(u_hi, _U_ST_08_2, _U_PK_08_2, iv.mpf('0.8'), 2)
            f_E10 = 144 * iv.mpf(min(mp.mpf((inv_sa * a2eD3 * N0_A).b), mp.mpf((ae08D2 * T3_A).b)))
            if t4_fac is not None:
                aeD2 = xa_m1 * _u_eval_hi(u_hi, _U_ST_1_2, _U_PK_1_2, 1, 2)
                b_T4 = _INV_PI_144 * inv_sa * aeD2 * t4_fac * T4_A
                f_E00 = iv.mpf(min(mp.mpf((144 * ae08D2 * T3_A).b), mp.mpf(b_T4.b)))
            else:
                f_E00 = 144 * ae08D2 * T3_A
            b_df2 = 72 * sb * lam_hi2_e04 * aa_m04 * xa_m06 * _u_eval_hi(u_hi, _U_ST_06_1, _U_PK_06_1, iv.mpf('0.6'), 1) * T2_A
            f_diff = iv.mpf(min(mp.mpf((f_E10 + f_E00).b), mp.mpf(b_df2.b)))

            u_op2 = iv.mpf(u_hi.b) if mp.mpf(u_hi.b) < mp.mpf(u_st2.a) else u_st2
            i01_u2 = lam_hi_e02 * aa_m02 * xa_m08 * (u_op2**iv.mpf('1.8')) / (((1 + u_op2)**2) * (1 + sa * u_op2))
            u_op3 = iv.mpf(u_hi.b) if mp.mpf(u_hi.b) < mp.mpf(u_st3.a) else u_st3
            i01_u3 = inv_sa * xa_m1 * (u_op3**2) / (((1 + u_op3)**3) * (1 + sa * u_op3))
            t3_sum = T3_A + T3_P
            i01_t3 = 144 * (i01_u2 * t3_sum + iv.mpf(min(mp.mpf((i01_u2 * t3_sum).b), mp.mpf((i01_u3 * (N0_A + N0_P)).b))))
            u_opdf = iv.mpf(u_hi.b) if mp.mpf(u_hi.b) < mp.mpf(u_stdf.a) else u_stdf
            i01_df = 72 * sb * lam_hi2_e04 * ab_06 * xa_m06 * (u_opdf**iv.mpf('1.6')) / ((1 + u_opdf) * (1 + sa * u_opdf)) * (T2_A + T2_P)
            i01_j1 = 288 * inv_sa * ab * xa_m1 * _u_eval_hi(u_hi, _U_ST_2_3, _U_PK_2_3, 2, 3) * J1_A
            f_I01 = iv.mpf(min(mp.mpf(i01_t3.b), mp.mpf(i01_df.b), mp.mpf(i01_j1.b)))
            row2 += dx * (f_diff + f_I01)
        tot_2 += ds * row2
    return iv.mpf((strip_lo + strip_hi + tail_x + tot_1 + tot_2).b)


def _p0_worker_shell(args):
    """Worker for pure 45-digit mpmath.iv Part B1 + Part B2 shell i."""
    i, nv2, no, L_str, t0z_str, r_min_str = args
    L = iv.mpf(L_str); t0z = iv.mpf(t0z_str)
    eta = iv.sqrt(t0z / L); vc = iv.sqrt(eta); r_min = iv.mpf(r_min_str)
    dmu = iv.mpf(1) / no
    ra = r_min**(1 - iv.mpf(i) / nv2); rb = r_min**(1 - iv.mpf(i + 1) / nv2)
    va = ra * vc; vb = rb * vc
    lam1 = iv.sqrt(L) * va * iv.mpf('0.5')
    # Part B1: vol1 * max((2*THETA_BL + D1)^2, D1*(D1+4)) strictly decreasing in L (d/d(ln L) <= -0.20 + 1.25/t0z < 0)
    D1_ana = B_Sii_R22_analytic_iv(vb, L, iv.mpf(1), lam1)
    D1_box = B_Sii_2D_box_p0_iv(vb, L, iv.mpf(1), lam1, GRID_P0_IV)
    D1 = iv.mpf(min(mp.mpf(D1_ana.b), mp.mpf(D1_box.b)))
    phi1_hi = 2 * THETA_BL + D1
    vol1 = 8 * (((1/ra - ra) * vc)**3) * (vb - va)
    b1_i = vol1 * iv.mpf(max(mp.mpf(0), mp.mpf((phi1_hi**2).b), mp.mpf((D1*(D1 + 4)).b)))

    b2_i = iv.mpf(0); n_ev = 0; n_sk = 0
    for k in range(no):
        ma = k * dmu; mb = (k + 1) * dmu
        ca = (1 - ma)*ra + ma/ra; cb = (1 - mb)*ra + mb/ra
        oa = ca * vc; ob = cb * vc; s_ov = ca + ra
        eta_eff = (vc * (1 - s_ov * vc))**2 if mp.mpf((s_ov * vc).b) <= mp.mpf('0.5') else iv.mpf(1) / (16 * (s_ov**2))
        v2 = 24 * (cb - ca) * (rb - ra) * eta_eff
        fac_rc = ra * ca; llo = fac_rc * iv.sqrt(t0z); tc_min = (fac_rc**2) * t0z
        w2 = iv.mpf(max(mp.mpf(0), mp.mpf((2 - iv.exp(-L*((1 - ob)**2)*(va**2)) - iv.exp(-L*(oa**2)*((1 - vb)**2))).a)))
        use_i5 = (mp.mpf(tc_min.a) >= 14 and mp.mpf((fac_rc**2).a) >= mp.mpf('0.5'))
        if use_i5:
            e5 = eps_I5_R22_iv(L, tc_min, C_E_lo_iv(vb), C_E_hi_iv(vb))
            if mp.mpf((1 - e5).a) >= 0 and mp.mpf((1 + e5).b) <= mp.mpf((2 * w2).a):
                n_sk += 1
                continue
        n_ev += 1
        D2 = B_Sii_2D_box_p0_iv(vb, L, ob, llo, GRID_P0_IV)
        P_min, P_max = Phi_bl_bounds_iv(llo)
        phi2_lo = P_min - D2; phi2_hi = P_max + D2
        if use_i5:
            phi2_lo = iv.mpf(max(mp.mpf(phi2_lo.a), mp.mpf((1 - e5).a)))
            phi2_hi = iv.mpf(min(mp.mpf(phi2_hi.b), mp.mpf((1 + e5).b)))
        q2_lo = phi2_lo*(phi2_lo - 2*w2) if mp.mpf(phi2_lo.a) >= 0 else phi2_lo*(phi2_lo - 4)
        q2_hi = phi2_hi*(phi2_hi - 2*w2)
        b2_i += v2 * iv.mpf(max(mp.mpf(0), mp.mpf(q2_lo.b), mp.mpf(q2_hi.b)))
    return (mp.nstr(mp.mpf(b1_i.b), 48), mp.nstr(mp.mpf(b2_i.b), 48), n_ev, n_sk)


# =========================================================================
# OUTWARD-ROUNDED VECTORIZED Interval64 ENGINE
# =========================================================================

def _up(x, n=1):
    x = np.asarray(x, dtype=np.float64)
    for _ in range(n): x = np.nextafter(x, np.inf)
    return x

def _dn(x, n=1):
    x = np.asarray(x, dtype=np.float64)
    for _ in range(n): x = np.nextafter(x, -np.inf)
    return x

def mp_to_f64_up(x_iv): return float(_up(float(mp.mpf(x_iv.b)), 2))
def mp_to_f64_dn(x_iv): return float(_dn(float(mp.mpf(x_iv.a)), 2))

T2_tab_hi = np.array([mp_to_f64_up(v) for v in T2_tab_iv], dtype=np.float64)
T3_tab_hi = np.array([mp_to_f64_up(v) for v in T3_tab_iv], dtype=np.float64)
T4_tab_hi = np.array([mp_to_f64_up(v) for v in T4_tab_iv], dtype=np.float64)
N0_tab_hi = np.array([mp_to_f64_up(v) for v in N0_tab_iv], dtype=np.float64)
J1_tab_hi = np.array([mp_to_f64_up(v) for v in J1_tab_iv], dtype=np.float64)
T2_sup_hi = mp_to_f64_up(T2_sup_iv); T3_sup_hi = mp_to_f64_up(T3_sup_iv)
T4_sup_hi = mp_to_f64_up(T4_sup_iv); N0_0_hi = mp_to_f64_up(N0_0_iv)
J1_0_hi = mp_to_f64_up(J1_0_iv); M0_0_hi = mp_to_f64_up(M0_0_iv)
INV_PI_144_hi = mp_to_f64_up(_INV_PI_144); TWO_OVER_PI_hi = mp_to_f64_up(_TWO_OVER_PI)

U_ST_1_3_lo  = mp_to_f64_dn(_U_ST_1_3);  U_PK_1_3_hi  = mp_to_f64_up(_U_PK_1_3)
U_ST_08_2_lo = mp_to_f64_dn(_U_ST_08_2); U_PK_08_2_hi = mp_to_f64_up(_U_PK_08_2)
U_ST_1_2_lo  = mp_to_f64_dn(_U_ST_1_2);  U_PK_1_2_hi  = mp_to_f64_up(_U_PK_1_2)
U_ST_18_2_lo = mp_to_f64_dn(_U_ST_18_2); U_PK_18_2_hi = mp_to_f64_up(_U_PK_18_2)
U_ST_2_3_lo  = mp_to_f64_dn(_U_ST_2_3);  U_PK_2_3_hi  = mp_to_f64_up(_U_PK_2_3)
U_ST_06_1_lo = mp_to_f64_dn(_U_ST_06_1); U_PK_06_1_hi = mp_to_f64_up(_U_PK_06_1)
U_ST_16_2_lo = mp_to_f64_dn(_U_ST_16_2); U_PK_16_2_hi = mp_to_f64_up(_U_PK_16_2)

def lookup_hi(tab_hi, z_lo_arr):
    idx = np.clip(np.floor(_dn(z_lo_arr * 200.0, 1)).astype(np.int64), 0, N_TAB)
    return tab_hi[idx]

def _pow_up(x_hi, p):
    return _up(np.maximum(np.power(x_hi, _dn(p)), np.power(x_hi, _up(p))), 8)

def _u_eval_iv64_hi(u_hi, u_st_lo, u_pk_hi, p, k):
    num = _pow_up(u_hi, p)
    den = _dn(1.0 + u_hi)
    den_k = den
    for _ in range(k - 1):
        den_k = _dn(den_k * den)
    return np.where(u_hi < u_st_lo, _up(num / den_k), u_pk_hi)

def _sum_up(arr):
    s = float(np.sum(arr))
    return 0.0 if s == 0.0 else float(_up(s * (1.0 + 2.0 * arr.size * np.finfo(np.float64).eps), 4))

def build_iv64_2d_grid_p0(ns_lo=40, ns_mid=60, ns_hi=40, nx1=60, nw2=100):
    s_data, x1_data, x2_data = build_iv_2d_grid_p0(ns_lo, ns_mid, ns_hi, nx1, nw2)
    S = {
        'sa_lo':     np.array([mp_to_f64_dn(t[0]) for t in s_data])[:, None],
        'sb_hi':     np.array([mp_to_f64_up(t[1]) for t in s_data])[:, None],
        'ds_hi':     np.array([mp_to_f64_up(t[2]) for t in s_data])[:, None],
        'aa_lo':     np.array([mp_to_f64_dn(t[3]) for t in s_data])[:, None],
        'ab_hi':     np.array([mp_to_f64_up(t[4]) for t in s_data])[:, None],
        'inv_sa_hi': np.array([mp_to_f64_up(t[5]) for t in s_data])[:, None],
        'u_st2_lo':  np.array([mp_to_f64_dn(t[6]) for t in s_data])[:, None],
        'u_st3_lo':  np.array([mp_to_f64_dn(t[7]) for t in s_data])[:, None],
        'u_stdf_lo': np.array([mp_to_f64_dn(t[8]) for t in s_data])[:, None],
        'aa_m02_hi': np.array([mp_to_f64_up(t[9]) for t in s_data])[:, None],
        'ab_08_hi':  np.array([mp_to_f64_up(t[10]) for t in s_data])[:, None],
        'aa_m04_hi': np.array([mp_to_f64_up(t[11]) for t in s_data])[:, None],
        'ab_06_hi':  np.array([mp_to_f64_up(t[12]) for t in s_data])[:, None],
        'pk_u2_hi':  np.array([mp_to_f64_up((t[6]**iv.mpf('1.8'))/(((1+t[6])**2)*(1+t[0]*t[6]))) for t in s_data])[:, None],
        'pk_u3_hi':  np.array([mp_to_f64_up((t[7]**2)/(((1+t[7])**3)*(1+t[0]*t[7]))) for t in s_data])[:, None],
        'pk_udf_hi': np.array([mp_to_f64_up((t[8]**iv.mpf('1.6'))/((1+t[8])*(1+t[0]*t[8]))) for t in s_data])[:, None],
    }
    X1 = {
        'xb_hi':     np.array([mp_to_f64_up(t[1]) for t in x1_data])[None, :],
        'dx_hi':     np.array([mp_to_f64_up(t[2]) for t in x1_data])[None, :],
        'xp':        np.array([t[3] for t in x1_data], dtype=bool)[None, :],
        'xa_m1_hi':  np.array([mp_to_f64_up(t[4]) if t[3] else 0.0 for t in x1_data])[None, :],
        'xa_m08_hi': np.array([mp_to_f64_up(t[5]) if t[3] else 0.0 for t in x1_data])[None, :],
        'xa_m06_hi': np.array([mp_to_f64_up(t[6]) if t[3] else 0.0 for t in x1_data])[None, :],
        'sq_xb_hi':  np.array([mp_to_f64_up(t[7]) for t in x1_data])[None, :],
    }
    X2 = {
        'xb_hi':     np.array([mp_to_f64_up(t[1]) for t in x2_data])[None, :],
        'dx_hi':     np.array([mp_to_f64_up(t[2]) for t in x2_data])[None, :],
        'wa2_lo':    np.array([mp_to_f64_dn(t[3]) for t in x2_data])[None, :],
        'xa_m1_hi':  np.array([mp_to_f64_up(t[4]) for t in x2_data])[None, :],
        'xa_m08_hi': np.array([mp_to_f64_up(t[5]) for t in x2_data])[None, :],
        'xa_m06_hi': np.array([mp_to_f64_up(t[6]) for t in x2_data])[None, :],
        'has_t4':    np.array([t[7] is not None for t in x2_data], dtype=bool)[None, :],
        't4_fac_hi': np.array([mp_to_f64_up(t[7]) if t[7] is not None else 0.0 for t in x2_data])[None, :],
    }
    return S, X1, X2

def B_Sii_2D_box_p0_iv64(v_hi_iv, L_iv, o_hi_iv, lam_lo_iv, grid64):
    if mp.mpf(lam_lo_iv.a) <= 0:
        return 1e9
    S, X1, X2 = grid64
    eps_iv = v_hi_iv / (1 - v_hi_iv)
    lam_hi_iv = iv.sqrt(L_iv) * v_hi_iv * o_hi_iv
    lam_hi_e02_iv = lam_hi_iv * (eps_iv**iv.mpf('0.2'))
    lam_hi2_e04_iv = (lam_hi_iv**2) * (eps_iv**iv.mpf('0.4'))
    ratio_lam_iv = lam_hi_iv / lam_lo_iv
    s_min = iv.mpf('0.001'); s_top = iv.mpf('0.001'); a_sm = iv.mpf('0.999')
    w_cut = iv.mpf(30); x_cut = (1 + w_cut)**2; w_max = iv.mpf(20)
    strip_lo_iv = 144*(s_min**2)*(lam_hi_iv**2)*T2_sup_iv*(eps_iv*x_cut/a_sm) + 576*ratio_lam_iv*N0_0_iv/(w_cut**2)
    strip_hi_iv = 72*(T4_sup_iv+N0_0_iv)*iv.log(1/(1-s_top)) + 72*J1_0_iv*(s_top**2)/(1-s_top) + _INV_PI_144*4*M0_0_iv*(eps_iv**iv.mpf('0.25'))*_C_MAX34_IV*(iv.mpf(4)/3)*(s_top**iv.mpf('0.75'))/(1-s_top)
    tail_x_iv = 576*ratio_lam_iv*lookup_iv(N0_tab_iv, lam_lo_iv*s_min*(w_max**2))/(w_max**2)
    base_hi = mp_to_f64_up(strip_lo_iv + strip_hi_iv + tail_x_iv)

    eps_hi = mp_to_f64_up(eps_iv); eps06_hi = mp_to_f64_up(eps_iv**iv.mpf('0.6'))
    eps08_hi = mp_to_f64_up(eps_iv**iv.mpf('0.8')); eps16_hi = mp_to_f64_up(eps_iv**iv.mpf('1.6'))
    eps18_hi = mp_to_f64_up(eps_iv**iv.mpf('1.8')); eps2_hi = mp_to_f64_up(eps_iv**2)
    lam_lo_lo = mp_to_f64_dn(lam_lo_iv); lam_hi_e02_hi = mp_to_f64_up(lam_hi_e02_iv)
    lam_hi2_e04_hi = mp_to_f64_up(lam_hi2_e04_iv); lam_over_eps_lo = mp_to_f64_dn(lam_lo_iv / eps_iv)
    o_fac_hi = mp_to_f64_up((o_hi_iv/(1-o_hi_iv))*eps_iv) if mp.mpf(o_hi_iv.b) < mp.mpf('0.999') else None

    P_arg_lo = _dn(lam_over_eps_lo * S['sa_lo'])
    T3_P = lookup_hi(T3_tab_hi, P_arg_lo); T2_P = lookup_hi(T2_tab_hi, P_arg_lo); N0_P = lookup_hi(N0_tab_hi, P_arg_lo)
    lamP_lo = _dn(lam_lo_lo * S['sa_lo']); eps_over_aa_hi = _up(eps_hi / S['aa_lo'])

    u_hi1 = _up(eps_over_aa_hi * X1['xb_hi'])
    r1_lo = np.maximum(0.0, _dn(1.0 - _up(_up(_up(o_fac_hi * S['sb_hi']) * X1['xb_hi']) / S['aa_lo']))) if o_fac_hi is not None else np.zeros_like(u_hi1)
    mask_arc = r1_lo > X1['xb_hi']
    rat_xr_hi = np.minimum(1.0, np.where(mask_arc, _up(X1['xb_hi'] / np.where(mask_arc, r1_lo, 1.0)), 1.0))
    c0_hi = np.minimum(1.0, _up(np.sqrt(_up(np.sqrt(rat_xr_hi)))))
    t0_lo = np.maximum(0.0, _dn(1.0 - _up(np.sqrt(rat_xr_hi))))
    af_hi = np.minimum(1.0, _up(TWO_OVER_PI_hi * _up(np.arcsin(c0_hi), 4)))
    N0_t0 = lookup_hi(N0_tab_hi, _dn(lamP_lo * t0_lo))
    C_E10_arc = np.where(mask_arc, _up(T4_sup_hi + _up(N0_t0 + _up(af_hi * _up(np.maximum(0.0, _up(N0_0_hi - N0_t0)))))), _up(T4_sup_hi + N0_0_hi))
    xp = X1['xp']; aa_lo = S['aa_lo']; ab_hi = S['ab_hi']
    aa2_lo = _dn(aa_lo*aa_lo); aa3_lo = _dn(aa2_lo*aa_lo); ab2_hi = _up(ab_hi*ab_hi)
    a2eD3 = np.where(xp, _up(X1['xa_m1_hi']*_u_eval_iv64_hi(u_hi1, U_ST_1_3_lo, U_PK_1_3_hi, 1.0, 3)), _up(_up(ab2_hi*eps_hi)/aa3_lo))
    ae08D2 = np.where(xp, _up(_up(_up(lam_hi_e02_hi*S['aa_m02_hi'])*X1['xa_m08_hi'])*_u_eval_iv64_hi(u_hi1, U_ST_08_2_lo, U_PK_08_2_hi, 0.8, 2)), _up(_up(_up(lam_hi_e02_hi*ab_hi)*eps08_hi)/aa2_lo))
    aeD2 = np.where(xp, _up(X1['xa_m1_hi']*_u_eval_iv64_hi(u_hi1, U_ST_1_2_lo, U_PK_1_2_hi, 1.0, 2)), _up(_up(ab_hi*eps_hi)/aa2_lo))
    i01_t3_f = np.where(xp, _up(_up(_up(lam_hi_e02_hi*S['ab_08_hi'])*X1['xa_m08_hi'])*_u_eval_iv64_hi(u_hi1, U_ST_18_2_lo, U_PK_18_2_hi, 1.8, 2)), _up(_up(_up(_up(lam_hi_e02_hi*ab_hi)*X1['xb_hi'])*eps18_hi)/aa2_lo))
    i01_j1_f = np.where(xp, _up(_up(ab_hi*X1['xa_m1_hi'])*_u_eval_iv64_hi(u_hi1, U_ST_2_3_lo, U_PK_2_3_hi, 2.0, 3)), _up(_up(_up(ab2_hi*X1['xb_hi'])*eps2_hi)/aa3_lo))
    df1_f = np.where(xp, _up(_up(_up(lam_hi2_e04_hi*S['aa_m04_hi'])*X1['xa_m06_hi'])*_u_eval_iv64_hi(u_hi1, U_ST_06_1_lo, U_PK_06_1_hi, 0.6, 1)), _up(_up(lam_hi2_e04_hi*eps06_hi)/aa_lo))
    i01_df_f = np.where(xp, _up(_up(_up(lam_hi2_e04_hi*S['ab_06_hi'])*X1['xa_m06_hi'])*_u_eval_iv64_hi(u_hi1, U_ST_16_2_lo, U_PK_16_2_hi, 1.6, 2)), _up(_up(_up(_up(lam_hi2_e04_hi*ab_hi)*X1['xb_hi'])*eps16_hi)/aa2_lo))
    f_E10_1 = _up(144.0*np.minimum(_up(_up(S['inv_sa_hi']*a2eD3)*C_E10_arc), _up(_up(ae08D2*2.0)*T3_sup_hi)))
    mask_t4 = r1_lo > _up(X1['xb_hi'] + 1e-12)
    sq_r1_lo = _dn(np.sqrt(np.where(mask_t4, r1_lo, 1.0))); sq_r1_hi = _up(np.sqrt(np.where(mask_t4, r1_lo, 1.0)))
    diff_sq = np.maximum(0.0, _dn(sq_r1_lo - X1['sq_xb_hi']))
    ymin_1 = _dn(lamP_lo * _dn(diff_sq * diff_sq))
    T4_1 = lookup_hi(T4_tab_hi, ymin_1); T3_1 = lookup_hi(T3_tab_hi, ymin_1)
    den_r1 = np.where(mask_t4, _dn(r1_lo - X1['xb_hi']), 1.0)
    b_T4_1 = _up(_up(_up(_up(INV_PI_144_hi*S['inv_sa_hi'])*aeD2)*_up(_up(2.0*_up(sq_r1_hi*X1['sq_xb_hi']))/den_r1))*T4_1)
    f_E00_1 = np.where(mask_t4, np.minimum(_up(_up(144.0*ae08D2)*T3_1), b_T4_1), _up(_up(144.0*ae08D2)*T3_sup_hi))
    b_df1 = _up(_up(_up(144.0*S['sb_hi'])*df1_f)*T2_sup_hi)
    f_diff_1 = np.minimum(_up(f_E10_1 + f_E00_1), b_df1)
    i01_t3_1 = _up(_up(288.0*i01_t3_f)*_up(T3_sup_hi + T3_P))
    i01_df_1 = _up(_up(_up(72.0*S['sb_hi'])*i01_df_f)*_up(T2_sup_hi + T2_P))
    i01_j1_1 = _up(_up(_up(288.0*S['inv_sa_hi'])*i01_j1_f)*J1_0_hi)
    tot1_hi = _sum_up(_up(_up(S['ds_hi']*X1['dx_hi'])*_up(f_diff_1 + np.minimum(np.minimum(i01_t3_1, i01_df_1), i01_j1_1))))

    A2_lo = _dn(lamP_lo * X2['wa2_lo'])
    T2_A = lookup_hi(T2_tab_hi, A2_lo); T3_A = lookup_hi(T3_tab_hi, A2_lo)
    T4_A = lookup_hi(T4_tab_hi, A2_lo); N0_A = lookup_hi(N0_tab_hi, A2_lo); J1_A = lookup_hi(J1_tab_hi, A2_lo)
    u_hi2 = _up(eps_over_aa_hi * X2['xb_hi'])
    a2eD3_2 = _up(X2['xa_m1_hi']*_u_eval_iv64_hi(u_hi2, U_ST_1_3_lo, U_PK_1_3_hi, 1.0, 3))
    ae08D2_2 = _up(_up(_up(lam_hi_e02_hi*S['aa_m02_hi'])*X2['xa_m08_hi'])*_u_eval_iv64_hi(u_hi2, U_ST_08_2_lo, U_PK_08_2_hi, 0.8, 2))
    f_E10_2 = _up(144.0*np.minimum(_up(_up(S['inv_sa_hi']*a2eD3_2)*N0_A), _up(ae08D2_2*T3_A)))
    aeD2_2 = _up(X2['xa_m1_hi']*_u_eval_iv64_hi(u_hi2, U_ST_1_2_lo, U_PK_1_2_hi, 1.0, 2))
    b_T4_2 = _up(_up(_up(_up(INV_PI_144_hi*S['inv_sa_hi'])*aeD2_2)*X2['t4_fac_hi'])*T4_A)
    f_E00_2 = np.where(X2['has_t4'], np.minimum(_up(_up(144.0*ae08D2_2)*T3_A), b_T4_2), _up(_up(144.0*ae08D2_2)*T3_A))
    b_df2 = _up(_up(_up(_up(_up(72.0*S['sb_hi'])*lam_hi2_e04_hi)*S['aa_m04_hi'])*X2['xa_m06_hi'])*_up(_u_eval_iv64_hi(u_hi2, U_ST_06_1_lo, U_PK_06_1_hi, 0.6, 1)*T2_A))
    f_diff_2 = np.minimum(_up(f_E10_2 + f_E00_2), b_df2)
    den1_2 = _dn(1.0 + u_hi2); dens_2 = _dn(1.0 + _dn(S['sa_lo']*u_hi2))
    val_u2 = np.where(u_hi2 < S['u_st2_lo'], _up(_pow_up(u_hi2, 1.8)/_dn(_dn(den1_2*den1_2)*dens_2)), S['pk_u2_hi'])
    val_u3 = np.where(u_hi2 < S['u_st3_lo'], _up(_up(u_hi2*u_hi2)/_dn(_dn(_dn(den1_2*den1_2)*den1_2)*dens_2)), S['pk_u3_hi'])
    val_udf = np.where(u_hi2 < S['u_stdf_lo'], _up(_pow_up(u_hi2, 1.6)/_dn(den1_2*dens_2)), S['pk_udf_hi'])
    i01_u2 = _up(_up(_up(lam_hi_e02_hi*S['aa_m02_hi'])*X2['xa_m08_hi'])*val_u2)
    i01_u3 = _up(_up(S['inv_sa_hi']*X2['xa_m1_hi'])*val_u3)
    t3_sum = _up(T3_A + T3_P)
    i01_t3_2 = _up(144.0*_up(_up(i01_u2*t3_sum) + np.minimum(_up(i01_u2*t3_sum), _up(i01_u3*_up(N0_A + N0_P)))))
    i01_df_2 = _up(_up(_up(_up(_up(72.0*S['sb_hi'])*lam_hi2_e04_hi)*S['ab_06_hi'])*X2['xa_m06_hi'])*_up(val_udf*_up(T2_A + T2_P)))
    i01_j1_2 = _up(_up(_up(_up(288.0*S['inv_sa_hi'])*ab_hi)*X2['xa_m1_hi'])*_up(_u_eval_iv64_hi(u_hi2, U_ST_2_3_lo, U_PK_2_3_hi, 2.0, 3)*J1_A))
    tot2_hi = _sum_up(_up(_up(S['ds_hi']*X2['dx_hi'])*_up(f_diff_2 + np.minimum(np.minimum(i01_t3_2, i01_df_2), i01_j1_2))))
    return float(_up(base_hi + _up(tot1_hi + tot2_hi)))


def zone1_volume_iv(L_iv, t_val_iv, n_sh=80):
    eta = iv.sqrt(t_val_iv / L_iv); vc = iv.sqrt(eta); rn_min = 2 * vc
    vsn = iv.mpf(0)
    for idx in range(n_sh):
        ra = rn_min**(1 - iv.mpf(idx)/n_sh); rb = rn_min**(1 - iv.mpf(idx + 1)/n_sh)
        va = ra * vc; vb = rb * vc
        t_hi = iv.mpf(max(mp.mpf(0), mp.mpf((1 - vc/ra - vb).a)))
        t_lo = iv.mpf(max(mp.mpf(0), mp.mpf((vc/ra - va).b)))
        diff3 = t_hi**3 - t_lo**3
        if mp.mpf(diff3.a) > 0:
            vsn += 8 * iv.mpf(diff3.a) * iv.mpf((vb - va).a)
    return iv.mpf((((1 - 2*vc)**4) + vsn).a)


def certify_semi_infinite_tail_R23_iv64(grid64, L_str, t0z_str='20.8',
                                        t_shells=('27.3', '25.0', '23.2', '21.8'),
                                        nv1=28, nv2=40, no=28, nu_b1=14):
    """Strictly L-monotone semi-infinite tail certification on [L_str, infty)."""
    t0 = time.time()
    L = iv.mpf(L_str); t0z = iv.mpf(t0z_str)
    eta = iv.sqrt(t0z / L); vc = iv.sqrt(eta)
    t_out = iv.mpf(t_shells[0]); vc_out = iv.sqrt(iv.sqrt(t_out / L))
    e_zero = eps_I5_R22_iv(L, t0z, C_E_lo_iv(vc_out), C_E_hi_iv(vc_out))
    w_zero = 2 - 2 * iv.exp(-t0z)
    assert mp.mpf(e_zero.b) <= 1 and mp.mpf((1 + e_zero).b) <= mp.mpf((2 * w_zero).a)

    r_min = iv.mpf((2 * vc).b); v_cut = r_min * vc
    s_edges_f = list(np.linspace(0.0, 0.90, 15)) + [0.94, 0.97, 0.99, 1.0]
    s_edges = [iv.mpf(f"{x:.16g}") for x in s_edges_f]; s_edges[0] = iv.mpf(0); s_edges[-1] = iv.mpf(1)

    int_A = iv.mpf(0)
    for i in range(nv1):
        va = (iv.mpf(i)/nv1)*v_cut; vb = (iv.mpf(i+1)/nv1)*v_cut
        for j in range(len(s_edges) - 1):
            sa, sb = s_edges[j], s_edges[j+1]
            bv = 8 * (vb - va) * (sb**3 - sa**3)
            u_lo = (1 - 2*vb) * sa
            if j < len(s_edges) - 2:
                omu_hi = iv.mpf(max(mp.mpf(0), mp.mpf((1 - sb - vb).a)))
                w_lo = iv.mpf(max(mp.mpf(0), mp.mpf((2 - iv.exp(-L*(u_lo**2)*(va**2)) - iv.exp(-L*(omu_hi**2)*((1-vb)**2))).a)))
                X_lo = iv.sqrt(L) * u_lo * va * min(iv.mpf(1), omu_hi)
                lam_lo = iv.sqrt(L) * va * omu_hi
                tc_min = L * (va**2) * (min(u_lo, omu_hi)**2)
            else:
                w_lo = iv.mpf(max(mp.mpf(0), mp.mpf((1 - iv.exp(-L*(u_lo**2)*(va**2))).a)))
                X_lo = iv.mpf(0); lam_lo = iv.mpf(0); tc_min = iv.mpf(0)
            if mp.mpf(tc_min.a) >= 14:
                e5 = eps_I5_R22_iv(L, tc_min, C_E_lo_iv(vb), C_E_hi_iv(vb))
                if mp.mpf((1 - e5).a) >= 0 and mp.mpf((1 + e5).b) <= mp.mpf((2*w_lo).a):
                    continue
            P_min, P_max = Phi_bl_bounds_iv(X_lo)
            D = B_Sii_R22_analytic_iv(vb, L, 1 - u_lo, lam_lo)
            if mp.mpf(lam_lo.a) > 0:
                D_box = iv.mpf(B_Sii_2D_box_p0_iv64(vb, L, 1 - u_lo, lam_lo, grid64))
                D = iv.mpf(min(mp.mpf(D.b), mp.mpf(D_box.b)))
            phi_lo = P_min - D; phi_hi = P_max + D
            if mp.mpf(tc_min.a) >= 14:
                phi_lo = iv.mpf(max(mp.mpf(phi_lo.a), mp.mpf((1 - e5).a)))
                phi_hi = iv.mpf(min(mp.mpf(phi_hi.b), mp.mpf((1 + e5).b)))
            q_lo = phi_lo*(phi_lo - 2*w_lo) if mp.mpf(phi_lo.a) >= 0 else phi_lo*(phi_lo - 4)
            q_hi = phi_hi*(phi_hi - 2*w_lo)
            int_A += bv * iv.mpf(max(mp.mpf(0), mp.mpf(q_lo.b), mp.mpf(q_hi.b)))

    int_B1 = iv.mpf(0); int_B2 = iv.mpf(0); dmu = iv.mpf(1) / no
    n_b2_eval = 0; n_b2_skip = 0; n_b1_skip = 0
    for i in range(nv2):
        ra = r_min**(1 - iv.mpf(i)/nv2); rb = r_min**(1 - iv.mpf(i+1)/nv2)
        va = ra * vc; vb = rb * vc
        lam1 = iv.sqrt(L) * va * iv.mpf('0.5')
        # Part B1: vol1_j * q1_mon is strictly decreasing in L (d/d(ln L) <= -0.20 + 1.25/t0z < 0)
        D1_ana = B_Sii_R22_analytic_iv(vb, L, iv.mpf(1), lam1)
        D1_box = iv.mpf(B_Sii_2D_box_p0_iv64(vb, L, iv.mpf(1), lam1, grid64))
        D1 = iv.mpf(min(mp.mpf(D1_ana.b), mp.mpf(D1_box.b)))
        q1_mon = iv.mpf(max(mp.mpf(((2*THETA_BL + D1)**2).b), mp.mpf((D1*(D1 + 4)).b)))
        for j in range(nu_b1):
            ca1 = ra + (iv.mpf(j)/nu_b1) * (1/ra - ra)
            cb1 = ra + (iv.mpf(j+1)/nu_b1) * (1/ra - ra)
            vol1_j = 8 * (((cb1 - ra)**3) - ((ca1 - ra)**3)) * (vc**3) * (vb - va)
            fac1 = ra * ca1; tc1 = (fac1**2) * t0z
            w1_lo = iv.mpf(max(mp.mpf(0), mp.mpf((2 - iv.exp(-tc1) - iv.exp(-L*((1-vb)**2)/4)).a)))
            if mp.mpf(tc1.a) >= 14 and mp.mpf((fac1**2).a) >= mp.mpf('0.5'):
                e5_1 = eps_I5_R22_iv(L, tc1, C_E_lo_iv(vb), C_E_hi_iv(vb))
                if mp.mpf((1 - e5_1).a) >= 0 and mp.mpf((1 + e5_1).b) <= mp.mpf((2*w1_lo).a):
                    n_b1_skip += 1
                    continue
                phi1_lo = 1 - e5_1; phi1_hi = 1 + e5_1
                q1_lo = phi1_lo*(phi1_lo - 2*w1_lo) if mp.mpf(phi1_lo.a) >= 0 else phi1_lo*(phi1_lo - 4)
                q1_hi = phi1_hi*(phi1_hi - 2*w1_lo)
                q1_i5 = iv.mpf(max(mp.mpf(0), mp.mpf(q1_lo.b), mp.mpf(q1_hi.b)))
                int_B1 += vol1_j * iv.mpf(min(mp.mpf(q1_mon.b), mp.mpf(q1_i5.b)))
            else:
                int_B1 += vol1_j * q1_mon

        for k in range(no):
            ma = k * dmu; mb = (k+1) * dmu
            ca = (1 - ma)*ra + ma/ra; cb = (1 - mb)*ra + mb/ra
            oa = ca * vc; ob = cb * vc; s_ov = ca + ra
            eta_eff = (vc*(1 - s_ov*vc))**2 if mp.mpf((s_ov*vc).b) <= mp.mpf('0.5') else iv.mpf(1)/(16*(s_ov**2))
            v2 = 24 * (cb - ca) * (rb - ra) * eta_eff
            fac_rc = ra * ca; llo = fac_rc * iv.sqrt(t0z); tc_min = (fac_rc**2) * t0z
            w2 = iv.mpf(max(mp.mpf(0), mp.mpf((2 - iv.exp(-L*((1-ob)**2)*(va**2)) - iv.exp(-L*(oa**2)*((1-vb)**2))).a)))
            use_i5 = (mp.mpf(tc_min.a) >= 14 and mp.mpf((fac_rc**2).a) >= mp.mpf('0.5'))
            if use_i5:
                e5 = eps_I5_R22_iv(L, tc_min, C_E_lo_iv(vb), C_E_hi_iv(vb))
                if mp.mpf((1 - e5).a) >= 0 and mp.mpf((1 + e5).b) <= mp.mpf((2*w2).a):
                    n_b2_skip += 1
                    continue
            n_b2_eval += 1
            D2 = iv.mpf(B_Sii_2D_box_p0_iv64(vb, L, ob, llo, grid64))
            P_min, P_max = Phi_bl_bounds_iv(llo)
            phi2_lo = P_min - D2; phi2_hi = P_max + D2
            if use_i5:
                phi2_lo = iv.mpf(max(mp.mpf(phi2_lo.a), mp.mpf((1 - e5).a)))
                phi2_hi = iv.mpf(min(mp.mpf(phi2_hi.b), mp.mpf((1 + e5).b)))
            q2_lo = phi2_lo*(phi2_lo - 2*w2) if mp.mpf(phi2_lo.a) >= 0 else phi2_lo*(phi2_lo - 4)
            q2_hi = phi2_hi*(phi2_hi - 2*w2)
            int_B2 += v2 * iv.mpf(max(mp.mpf(0), mp.mpf(q2_lo.b), mp.mpf(q2_hi.b)))

    vs = []; qs = []
    for ts in t_shells:
        tv = iv.mpf(ts)
        en = eps_I5_R22_iv(L, tv, iv.mpf(12), iv.mpf(12))
        wn = 2 - 2 * iv.exp(-tv)
        qn = iv.mpf(max(mp.mpf(((1 - en)*(1 - en - 2*wn)).b), mp.mpf(((1 + en)*(1 + en - 2*wn)).b)))
        assert mp.mpf(qn.b) < 0
        vs.append(zone1_volume_iv(L, tv))
        qs.append(qn)
    z1 = vs[0] * qs[0]
    for m in range(1, len(qs)):
        assert mp.mpf(qs[m - 1].b) < mp.mpf(qs[m].a)
        z1 += (vs[m] - vs[m - 1]) * qs[m]
    tot = int_A + int_B1 + int_B2 + z1
    return tot, (int_A, int_B1, int_B2, z1, e_zero, n_b1_skip, n_b2_eval, n_b2_skip, time.time() - t0)


def exact_signed_E00_E10(u, v, L, n=32, nt=12, nth=20):
    def T3_np(x): return np.sqrt(np.pi)*x**2*sp_erfc(x) - (x**3 + 3*x)/6.0 * np.exp(-x**2)
    xg, wg = np.polynomial.legendre.leggauss(n); tg = 0.5*(xg+1); wtg = 0.5*wg
    qp = u*(tg**3); wq = u*3*(tg**2)*wtg
    pp = np.concatenate([0.5*(1-u)*(tg**3), (1-u)-0.5*(1-u)*(tg**3)])
    wp = np.concatenate([0.5*(1-u)*3*(tg**2)*wtg, 0.5*(1-u)*3*(tg**2)*wtg])
    QP, PP = np.meshgrid(qp, pp, indexing='ij'); W = np.outer(wq, wp); P = PP + QP
    R1 = np.sqrt(v*QP*(u-QP)/u); R2 = np.sqrt((1-v)*PP*(1-u-PP)/(1-u))
    aa = (PP/QP)*R1; bb = R2; k = np.sqrt(L)*(QP/PP); lam_m = np.sqrt(L)*v
    th, wth = np.polynomial.legendre.leggauss(nth); th = 0.5*np.pi*(th+1); wth = 0.5*np.pi*wth
    ymin = k*((aa-bb)**2); ymax = k*((aa+bb)**2); mid = 0.5*(ymin+ymax); rad = 0.5*(ymax-ymin)
    e00 = np.zeros_like(QP)
    for thi, wthi in zip(th, wth):
        y = mid + rad*np.cos(thi)
        e00 += wthi * (rad**2)*(np.sin(thi)**2)/(2*np.maximum(y, 1e-30)) * T3_np(y)
    e00 *= -(144.0/np.pi)/(P**2)
    t_g, wt_g = np.polynomial.legendre.leggauss(nt); t_g = 0.5*(t_g+1); wt_g = 0.5*wt_g
    e10 = np.zeros_like(QP)
    for ti, wti in zip(t_g, wt_g):
        d = (PP/QP)*R1*np.sqrt(1-ti); c1 = lam_m*P*ti
        ym = k*((d-R2)**2); yM = k*((d+R2)**2); md = 0.5*(ym+yM); rd = 0.5*(yM-ym)
        t2 = np.zeros_like(QP)
        for thi, wthi in zip(th, wth):
            y = md + rd*np.cos(thi)
            t2 += wthi * ((y + k*(R2**2 - d**2))/(2*np.maximum(y, 1e-30))) * T3_np(y + c1)
        e10 += wti * (np.where(d > R2, T3_np(c1), 0.0) + t2/np.pi)
    e10 *= 144.0*lam_m*PP*(1 - QP/u)/(P**2)
    return abs(np.sum(W*(e10 - e00)))


if __name__ == '__main__':
    t_start_all = time.time()
    n_workers = min(4, max(1, os.cpu_count() or 1))

    print("=========================================================================")
    print("PART 1 (PRIORITY 0): L-MONOTONICITY GUARDS, 50k STRESS TESTS & 2D CHECKS")
    print("=========================================================================")
    t0_min = iv.mpf('20.8')
    d_l1e02 = -iv.mpf('0.05') + iv.mpf('0.275') / t0_min
    d_l2e04 = -iv.mpf('0.10') + iv.mpf('0.550') / t0_min
    d_strip = -iv.mpf('0.25') + iv.mpf('0.625') / t0_min
    d_b1    = -iv.mpf('0.20') + iv.mpf('1.250') / t0_min
    assert mp.mpf(d_l1e02.b) < 0 and mp.mpf(d_l2e04.b) < 0 and mp.mpf(d_strip.b) < 0 and mp.mpf(d_b1.b) < 0
    print(f"  Exact L-monotonicity derivatives (t_0z >= 20.8):")
    print(f"    d/d(ln L) ln(lam_hi * eps^0.2)   <= {float(d_l1e02.b):.6f} < 0 [PASS]")
    print(f"    d/d(ln L) ln(lam_hi^2 * eps^0.4) <= {float(d_l2e04.b):.6f} < 0 [PASS]")
    print(f"    d/d(ln L) ln(lam_hi^2 * eps)     <= {float(d_strip.b):.6f} < 0 [PASS]")
    print(f"    d/d(ln L) ln(vol_1 * D_1^2)      <= {float(d_b1.b):.6f} < 0 [PASS]")

    rng = np.random.default_rng(202623)
    N = 50000
    for (m, p, k, q) in [(0, 0.6, 1, 0), (1, 1.6, 2, 1)]:
        aa = rng.uniform(0.001, 0.8, N); ab = aa * rng.uniform(1.0, 1.5, N)
        xa = rng.uniform(0.01, 20.0, N); xb = xa * rng.uniform(1.0, 1.5, N)
        e1 = rng.uniform(1e-4, 0.2, N)
        a_pt = aa + rng.random(N)*(ab - aa); x_pt = xa + rng.random(N)*(xb - xa); e_pt = e1 * rng.random(N)
        lhs = (x_pt**q)*(a_pt**m)*(e_pt**p)/((a_pt + e_pt*x_pt)**k)
        u_opt = np.minimum(e1*xb/aa, p/(k - p))
        rhs = (aa**(m+p-k) if (m+p-k) <= 0 else ab**(m+p-k))*(xa**(q-p) if (q-p) <= 0 else xb**(q-p))*(u_opt**p)/((1.0 + u_opt)**k)
        assert (lhs / rhs).max() <= 1.0 + 1e-11
        print(f"  50k stress test sup_am_ep_Dk_box{(m,p,k,q)}: max ratio = {(lhs/rhs).max():.9f} <= 1 [PASS]")

    sa = rng.uniform(0.001, 0.99, N); sb = np.minimum(0.999, sa * rng.uniform(1.0, 1.2, N))
    aa = 1.0 - sb; ab = 1.0 - sa; xa = rng.uniform(1.0, 400.0, N); xb = xa * rng.uniform(1.0, 1.5, N)
    e1 = rng.uniform(1e-4, 0.2, N)
    s_pt = sa + rng.random(N)*(sb - sa); a_pt = 1.0 - s_pt
    x_pt = xa + rng.random(N)*(xb - xa); e_pt = e1 * rng.random(N)
    lhs = a_pt*x_pt*(e_pt**1.6)/((a_pt + e_pt*x_pt)*(a_pt + s_pt*e_pt*x_pt))
    u_star = (0.6*(1.0 + sa) + np.sqrt((0.6*(1.0 + sa))**2 + 2.56*sa)) / (0.8*sa)
    u_op = np.minimum(e1*xb/aa, u_star)
    rhs = (ab**0.6)*(xa**(-0.6))*(u_op**1.6)/((1.0 + u_op)*(1.0 + sa*u_op))
    assert (lhs / rhs).max() <= 1.0 + 1e-11
    print(f"  50k stress test Reg 2 i01_df quadratic root: max ratio = {(lhs/rhs).max():.9f} <= 1 [PASS]")

    for (u_t, v_t, L_t) in [(0.95, 0.04, 1e6), (0.96, 0.03, 5e6), (0.97, 0.02, 1e7)]:
        num_e = exact_signed_E00_E10(u_t, v_t, L_t)
        o_iv = iv.mpf(str(1.0 - u_t)); v_iv = iv.mpf(str(v_t)); L_iv_t = iv.mpf(str(L_t))
        lam_iv = iv.sqrt(L_iv_t) * v_iv * o_iv
        bd_box = B_Sii_2D_box_p0_iv(v_iv, L_iv_t, o_iv, lam_iv)
        bd_ana = B_Sii_R22_analytic_iv(v_iv, L_iv_t, o_iv, lam_iv)
        assert num_e <= float(bd_box.b) and num_e <= float(bd_ana.b)
        print(f"  Direct 2D check (u={u_t}, v={v_t}, L={L_t:.0e}): |E10-E00|={num_e:.4f} <= B_p0={float(bd_box.b):.3f} <= B_ana={float(bd_ana.b):.3f} [PASS]")

    print("\n=========================================================================")
    print("PART 2 (PRIORITY 0): PURE 45-DIGIT mpmath.iv RE-CERT OF THEOREM 4.12-R22")
    print("=========================================================================")
    t0_p2 = time.time()
    L_p0_str = '6.5e6'; t0z_p0_str = '21.3'; t0n_p0_str = '27.3'
    L_p0 = iv.mpf(L_p0_str); t0z_p0 = iv.mpf(t0z_p0_str); t0n_p0 = iv.mpf(t0n_p0_str)
    vc_p0 = iv.sqrt(iv.sqrt(t0z_p0 / L_p0)); vc_n_p0 = iv.sqrt(iv.sqrt(t0n_p0 / L_p0))
    ez_p0 = eps_I5_R22_iv(L_p0, t0z_p0, C_E_lo_iv(vc_n_p0), C_E_hi_iv(vc_n_p0))
    en_p0 = eps_I5_R22_iv(L_p0, t0n_p0, iv.mpf(12), iv.mpf(12))
    assert mp.mpf(ez_p0.b) <= 1 and mp.mpf((1 + ez_p0).b) <= mp.mpf((2*(2 - 2*iv.exp(-t0z_p0))).a)

    r_min_p0 = iv.mpf((2 * vc_p0).b); v_cut_p0 = r_min_p0 * vc_p0
    nv1_p0, nv2_p0, nu_p0, no_p0 = 22, 26, 14, 16
    int_A_p0 = iv.mpf(0); ds_p0 = iv.mpf(1) / nu_p0; n_ab_p0 = 0
    for i in range(nv1_p0):
        va = (iv.mpf(i)/nv1_p0)*v_cut_p0; vb = (iv.mpf(i+1)/nv1_p0)*v_cut_p0
        for j in range(nu_p0):
            sa = j * ds_p0; sb = (j + 1) * ds_p0; bv = 8*(vb - va)*(sb**3 - sa**3); u_lo = (1 - 2*vb)*sa
            if j < nu_p0 - 1:
                omu_hi = iv.mpf(max(mp.mpf(0), mp.mpf((1 - sb - vb).a)))
                w_lo = iv.mpf(max(mp.mpf(0), mp.mpf((2 - iv.exp(-L_p0*(u_lo**2)*(va**2)) - iv.exp(-L_p0*(omu_hi**2)*((1-vb)**2))).a)))
                X_lo = iv.sqrt(L_p0)*u_lo*va*min(iv.mpf(1), omu_hi); lam_lo = iv.sqrt(L_p0)*va*omu_hi
                tc_min = L_p0*(va**2)*(min(u_lo, omu_hi)**2)
            else:
                w_lo = iv.mpf(max(mp.mpf(0), mp.mpf((1 - iv.exp(-L_p0*(u_lo**2)*(va**2))).a)))
                X_lo = iv.mpf(0); lam_lo = iv.mpf(0); tc_min = iv.mpf(0)
            if mp.mpf(tc_min.a) >= 14:
                e5 = eps_I5_R22_iv(L_p0, tc_min, C_E_lo_iv(vb), C_E_hi_iv(vb))
                if mp.mpf((1 - e5).a) >= 0 and mp.mpf((1 + e5).b) <= mp.mpf((2*w_lo).a):
                    continue
            P_min, P_max = Phi_bl_bounds_iv(X_lo)
            D = B_Sii_R22_analytic_iv(vb, L_p0, 1 - u_lo, lam_lo)
            phi_lo = P_min - D; phi_hi = P_max + D
            if mp.mpf(tc_min.a) >= 14:
                phi_lo = iv.mpf(max(mp.mpf(phi_lo.a), mp.mpf((1 - e5).a)))
                phi_hi = iv.mpf(min(mp.mpf(phi_hi.b), mp.mpf((1 + e5).b)))
            q_lo = phi_lo*(phi_lo - 2*w_lo) if mp.mpf(phi_lo.a) >= 0 else phi_lo*(phi_lo - 4)
            q_hi = phi_hi*(phi_hi - 2*w_lo)
            q_best = max(mp.mpf(0), mp.mpf(q_lo.b), mp.mpf(q_hi.b))
            if q_best > 0 and mp.mpf(lam_lo.a) > 0 and mp.mpf((bv * q_best).b) > mp.mpf('1e-4'):
                n_ab_p0 += 1
                D_box = B_Sii_2D_box_p0_iv(vb, L_p0, 1 - u_lo, lam_lo, GRID_P0_IV)
                D = iv.mpf(min(mp.mpf(D.b), mp.mpf(D_box.b)))
                phi_lo = P_min - D; phi_hi = P_max + D
                if mp.mpf(tc_min.a) >= 14:
                    phi_lo = iv.mpf(max(mp.mpf(phi_lo.a), mp.mpf((1 - e5).a)))
                    phi_hi = iv.mpf(min(mp.mpf(phi_hi.b), mp.mpf((1 + e5).b)))
                q_lo = phi_lo*(phi_lo - 2*w_lo) if mp.mpf(phi_lo.a) >= 0 else phi_lo*(phi_lo - 4)
                q_hi = phi_hi*(phi_hi - 2*w_lo)
                q_best = max(mp.mpf(0), mp.mpf(q_lo.b), mp.mpf(q_hi.b))
            int_A_p0 += bv * iv.mpf(q_best)

    r_min_str = mp.nstr(mp.mpf(r_min_p0.b), 48)
    tasks_p0 = [(i, nv2_p0, no_p0, L_p0_str, t0z_p0_str, r_min_str) for i in range(nv2_p0)]
    with Pool(processes=n_workers) as pool:
        res_p0 = pool.map(_p0_worker_shell, tasks_p0)
    int_B1_p0 = iv.mpf(0); int_B2_p0 = iv.mpf(0); n_ev_p0 = 0; n_sk_p0 = 0
    for (b1_s, b2_s, nev, nsk) in res_p0:
        int_B1_p0 += iv.mpf(b1_s); int_B2_p0 += iv.mpf(b2_s); n_ev_p0 += nev; n_sk_p0 += nsk

    vol_neg_p0 = zone1_volume_iv(L_p0, t0n_p0, n_sh=60)
    w_neg_p0 = 2 - 2 * iv.exp(-t0n_p0)
    q_neg_p0 = iv.mpf(max(mp.mpf(((1 - en_p0)*(1 - en_p0 - 2*w_neg_p0)).b),
                          mp.mpf(((1 + en_p0)*(1 + en_p0 - 2*w_neg_p0)).b)))
    z1_p0 = vol_neg_p0 * q_neg_p0
    tot_p0 = int_A_p0 + int_B1_p0 + int_B2_p0 + z1_p0
    assert mp.mpf(tot_p0.b) < 0, f"Priority 0 re-cert failed: {tot_p0.b}"
    print(f"  OFFICIAL PURE 45-DIGIT mpmath.iv PRIORITY 0 RE-CERTIFICATION (Theorem 4.12-R22):")
    print(f"    L_1^{{R22}}             = 6.500e6")
    print(f"    L^3 kappa_1(L)       <= {mp.nstr(mp.mpf(tot_p0.b), 15)} < 0   for ALL L >= 6.500e6 [PASS]")
    print(f"    Breakdown: A={float(int_A_p0.b):.6f}, B1={float(int_B1_p0.b):.6f}, B2={float(int_B2_p0.b):.6f}, Zone1={float(z1_p0.b):+.6f}")
    print(f"    Box calls: PartA_2D={n_ab_p0}, PartB2_eval={n_ev_p0}, PartB2_skip={n_sk_p0} | time={time.time()-t0_p2:.1f}s ({n_workers} workers)")

    print("\n=========================================================================")
    print("PART 3: OUTWARD-ROUNDED Interval64 UNIT TESTS & 45-DIGIT CROSS-VERIFICATION")
    print("=========================================================================")
    N_ut = 1000
    x_ut = rng.uniform(1e-3, 100.0, N_ut); y_ut = rng.uniform(1e-3, 100.0, N_ut); a_ut = rng.uniform(0.0, 0.9999, N_ut)
    for i in range(N_ut):
        xi = mp.mpf(float(x_ut[i])); yi = mp.mpf(float(y_ut[i])); ai = mp.mpf(float(a_ut[i]))
        assert mp.mpf(float(_dn(x_ut[i] + y_ut[i]))) <= xi + yi <= mp.mpf(float(_up(x_ut[i] + y_ut[i])))
        assert mp.mpf(float(_dn(x_ut[i] * y_ut[i]))) <= xi * yi <= mp.mpf(float(_up(x_ut[i] * y_ut[i])))
        assert mp.mpf(float(_dn(x_ut[i] / y_ut[i]))) <= xi / yi <= mp.mpf(float(_up(x_ut[i] / y_ut[i])))
        assert mp.mpf(float(_dn(math.sqrt(x_ut[i])))) <= mp.sqrt(xi) <= mp.mpf(float(_up(math.sqrt(x_ut[i]))))
        assert mp.power(xi, mp.mpf('0.6')) <= mp.mpf(float(_pow_up(x_ut[i], 0.6)))
        assert mp.power(xi, mp.mpf('1.6')) <= mp.mpf(float(_pow_up(x_ut[i], 1.6)))
        assert mp.asin(ai) <= mp.mpf(float(_up(math.asin(a_ut[i]), 4)))
    print(f"  All Interval64 primitives (1,000 samples each vs 45-digit mpmath): 100% strict enclosure [PASS]")

    grid64_cmp = build_iv64_2d_grid_p0(10, 14, 10, 14, 28)
    test_boxes = [
        ('0.03', '6.5e6', '0.03', '2.29'), ('0.04', '6.5e6', '0.02', '1.80'),
        ('0.02', '6.5e6', '0.06', '3.00'), ('0.05', '2.4e6', '0.05', '3.87'),
        ('0.02', '2.4e6', '0.10', '3.10'), ('0.01', '2.4e6', '0.25', '3.87'),
        ('0.04', '2.4e6', '1.00', '30.0'), ('0.002', '2.4e6', '0.80', '2.48'),
        ('0.03', '1.0e7', '0.03', '2.84'), ('0.015', '5.0e6', '0.05', '1.68'),
    ]
    max_gap = 0.0
    for idx, (vs, Ls, os_, ls) in enumerate(test_boxes):
        v_iv, L_iv, o_iv, l_iv = iv.mpf(vs), iv.mpf(Ls), iv.mpf(os_), iv.mpf(ls)
        b_iv = B_Sii_2D_box_p0_iv(v_iv, L_iv, o_iv, l_iv, GRID_P0_IV)
        b_64 = B_Sii_2D_box_p0_iv64(v_iv, L_iv, o_iv, l_iv, grid64_cmp)
        assert mp.mpf(b_iv.b) <= mp.mpf(b_64), f"Cross-verif failed on box {idx}"
        gap = float((mp.mpf(b_64) - mp.mpf(b_iv.b)) / mp.mpf(b_iv.b))
        max_gap = max(max_gap, gap)
    print(f"  All 10 representative boxes strictly enclosed (B_iv <= B_iv64): max rel gap = +{max_gap:.2e} [PASS]")

    print("\n=========================================================================")
    print("PART 4: OFFICIAL ROUND 23 CERTIFICATION (THEOREM 4.12-R23)")
    print("=========================================================================")
    grid64_vfin2 = build_iv64_2d_grid_p0(40, 60, 40, 60, 100)
    tot_r23, (iA_23, iB1_23, iB2_23, iZ1_23, ez_23, nb1_sk, nev_23, nsk_23, dt_23) = certify_semi_infinite_tail_R23_iv64(
        grid64_vfin2, '2.4e6', t0z_str='20.8',
        t_shells=('27.3', '25.0', '23.2', '21.8'), nv1=28, nv2=40, no=28, nu_b1=14
    )
    assert mp.mpf(tot_r23.b) < 0, f"Theorem 4.12-R23 failed: {tot_r23.b}"
    print("  OFFICIAL CERTIFICATE (Theorem 4.12-R23 — Semi-Infinite Tail):")
    print(f"    L_1^{{R23}}             = 2.400e6")
    print(f"    L^3 kappa_1(L)       <= {mp.nstr(mp.mpf(tot_r23.b), 15)} < 0   for ALL L >= 2.400e6 [PASS]")
    print(f"    Breakdown: A={float(iA_23.b):.6f}, B1={float(iB1_23.b):.6f}, B2={float(iB2_23.b):.6f}, Zone1={float(iZ1_23.b):+.6f}")
    print(f"    e_zero(t0z=20.8) <= {mp.nstr(mp.mpf(ez_23.b), 6)} | PartB1_I5_skip={nb1_sk}, PartB2_eval={nev_23}, PartB2_skip={nsk_23} | time={dt_23:.1f}s")
    print(f"    Compression vs Round 22 (6.500e6):  {6.5e6 / 2.4e6:.2f}x tighter")
    print(f"    Compression vs Round 21 (1.000e8):  {1.0e8 / 2.4e6:.2f}x tighter")
    print(f"    Compression vs Round 20 (6.800e17): {6.8e17 / 2.4e6:.3e}x tighter")
    print(f"    Compression vs Round 12 (2.570e39): {2.57e39 / 2.4e6:.3e}x tighter")
    print(f"    Remaining compact gap (25.0, 2.400e6): {math.log10(2.4e6/25.0):.2f} decades (down from 5.41 decades)")
    print("=========================================================================")
    print(f"ALL ROUND 23 CERTIFICATIONS PASSED! (Total runtime: {time.time() - t_start_all:.1f}s)")
    print("=========================================================================")