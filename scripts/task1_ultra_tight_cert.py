"""Ultra-tight interval-arithmetic certification of B_Endpt5, k=2 spacelike bulk c_bulk, and log10(L*).

Rigorous [bound] components (pure outward-rounded mpmath.iv, zero uncertified float64 in bounds):
1. Part 1 (45-digit mpmath.iv): Tightened B_Endpt5_total using:
   - Exact asymmetric exponential split (1-lam)(A+B) + (1-2*lam)u = (t1+t2-u) - lam(t1+t2),
   - Exact SymPy root-isolated 1D suprema for |D_r|, |E_r|, |F_r| and exact integral-average suprema for u^r/r!,
   - Exact closed-form polar constant J_CONST = (sqrt(pi)/16)*(2 - 2*sqrt(2) + 14*ln(1 + sqrt(2))) for OneInside_ABCD.
2. Part 2 (30-digit mpmath.iv, 16-core parallel): Ultra-tight k=2 spacelike bulk certificate c_bulk using:
   - Exact Minkowski lightcone boundary identities (y - q_-)^2 > 0, (x - q_+)^2 > 0 on symmetric diamond bands
     1/kappa <= a_- / a_+ <= kappa with exact rational diamond-band integral E_exact(kappa, u_0, a_cut),
   - Exact Möbius-symmetric closed-form azimuthal integral W(h1, h2, Q; 1, 1) with proved monotonicity,
   - Exact 6D -> 1D reduction I(s) = int_1^oo (w-1)^4 M_tilde(w) g''(s w^2) dw with singularity-free S_max(b, w),
   - Non-asymptotic finite-(chi, X) error bounds eta_LB, eta_UB and exact closed-form Gamma tail on w >= w_max,
   - Disjoint s-intervals combining Region II (s in [0.55, 1.45], I < 0) and Region III (s in [2.20, 7.64], I > 0).
3. Part 3 (45-digit mpmath.iv): Certified high-density positivity threshold log10(L*) for J > 0 and J > |E|.
4. Part 4 ([diagnostic] only, separate from bounds): Full-diamond k=2 spacelike asymptotic prefactor C_SL_k2_true.
"""
import math
import os
import time
from fractions import Fraction
from math import factorial
from multiprocessing import Pool

import mpmath as mp
import numpy as np
import sympy as sp
from mpmath import iv
from numpy.polynomial.legendre import leggauss


def pt_iv(val):
    f = Fraction(val)
    return iv.mpf(f.numerator) / f.denominator


def span_iv(a, b):
    return iv.mpf([a.a, b.b])


# ============================================================================
# Part 1: Tightened B_Endpt5 in 45-digit mpmath.iv
# ============================================================================

def poly_exp_sup_iv(coeffs_frac, gamma_frac):
    """Rigorous upper bound on sup_{x >= 0} |P(x)| * exp(-gamma * x) via exact SymPy root isolation."""
    x = sp.Symbol('x')
    P_expr = sum(sp.Rational(c.numerator, c.denominator) * x**k for k, c in enumerate(coeffs_frac))
    gamma_s = sp.Rational(gamma_frac.numerator, gamma_frac.denominator)
    dP_expr = sp.expand(sp.diff(P_expr, x) - gamma_s * P_expr)
    dP_poly = sp.Poly(dP_expr, x)

    cands = [iv.mpf(0)]
    if dP_poly.degree() >= 1:
        for (lo, hi), _ in dP_poly.intervals(eps=sp.Rational(1, 10**25)):
            if hi > 0:
                cands.append(span_iv(pt_iv(max(Fraction(0), Fraction(lo.p, lo.q))), pt_iv(Fraction(hi.p, hi.q))))

    gamma_iv = pt_iv(gamma_frac)
    c_iv = [pt_iv(c) for c in coeffs_frac]
    sup_ub = iv.mpf(0)
    for xv in cands:
        val = iv.mpf(0)
        for k, c in enumerate(c_iv):
            val += c * (xv ** k)
        val *= iv.exp(-gamma_iv * xv)
        mag = max(abs(val.a), abs(val.b))
        if mag > sup_ub.b:
            sup_ub = iv.mpf(mag)
    return sup_ub


def avg_ur_sup_iv(r, gamma_frac):
    """Rigorous upper bound on sup_{z > 0} (1/z) int_0^z (u^r / r!) e^{-gamma u} du."""
    if r == 0:
        return iv.mpf(1)
    # Unique positive critical point y* of phi_r(y) = (1/y) int_0^y (t^r / r!) e^{-t} dt solves
    # f_r(y) = e^y - sum_{k=0}^r y^k/k! - y^{r+1}/r! = 0, with phi_r(y*) = (y*^r / r!) e^{-y*}.
    f_mp = lambda y: mp.exp(y) - sum(y**k / factorial(k) for k in range(r + 1)) - (y**(r + 1)) / factorial(r)
    y_star = mp.findroot(f_mp, r + 1.0)
    y_lo = iv.mpf(y_star - mp.mpf('1e-22'))
    y_hi = iv.mpf(y_star + mp.mpf('1e-22'))

    def f_iv(y):
        return iv.exp(y) - sum(y**k / factorial(k) for k in range(r + 1)) - (y**(r + 1)) / factorial(r)

    assert f_iv(y_lo).b < 0 and f_iv(y_hi).a > 0, f"Root bracket failed for r={r}"
    y_box = iv.mpf([y_lo.a, y_hi.b])
    val = (y_box ** r) / factorial(r) * iv.exp(-y_box)
    return val / (pt_iv(gamma_frac) ** r)


def certify_ultra_b_endpt5():
    """Certify tightened B_Endpt5_total in 45-digit mpmath.iv."""
    iv.dps = 45
    mp.mp.dps = 45

    # Symbolic self-checks
    t1_s, t2_s, u_s, lam_s = sp.symbols('t1 t2 u lam')
    diff_exp = sp.expand((1 - lam_s) * (t1_s - u_s) + (1 - lam_s) * (t2_s - u_s) + (1 - 2 * lam_s) * u_s
                         - ((t1_s + t2_s - u_s) - lam_s * (t1_s + t2_s)))
    assert diff_exp == 0, "Exponential split identity failed!"

    # Exact closed-form J_CONST verification via SymPy
    s_sym = sp.Symbol('s', positive=True)
    r2_sym = 1 / sp.sqrt(2)
    I1 = sp.integrate(s_sym**4 * (sp.Rational(5, 2) + sp.Rational(1, 2) * sp.log(1 - s_sym**2) - sp.log(s_sym)), (s_sym, 0, r2_sym))
    I2a = sp.integrate(sp.Rational(1, 2) * s_sym**2 * (1 - s_sym**2), (s_sym, r2_sym, 1))
    I2b = sp.integrate(2 * (1 - s_sym**2) * s_sym**2 * (1 + sp.Rational(1, 2) * sp.log(1 - s_sym**2) - sp.log(s_sym)), (s_sym, 0, r2_sym))
    J_sym = sp.simplify(sp.Rational(15, 8) * sp.sqrt(sp.pi) * (I1 + I2a + I2b))
    J_closed_sym = sp.sqrt(sp.pi) * (2 - 2 * sp.sqrt(2) + 14 * sp.log(1 + sp.sqrt(2))) / 16
    assert sp.simplify(sp.radsimp((1 + sp.sqrt(2) / 2) / (1 - sp.sqrt(2) / 2)) - (1 + sp.sqrt(2))**2) == 0
    assert sp.simplify(J_sym.subs((sp.sqrt(2) / 2 + 1)**7 / (1 - sp.sqrt(2) / 2)**7, (1 + sp.sqrt(2))**14) - J_closed_sym) == 0, (
        f"J_CONST closed form mismatch: {J_sym}"
    )

    j_const_iv = iv.sqrt(iv.pi) * (2 - 2 * iv.sqrt(2) + 14 * iv.log(1 + iv.sqrt(2))) / 16

    c_bdg = [Fraction(-1), Fraction(9), Fraction(-16), Fraction(8)]
    def q_poly(r):
        return [c_bdg[k] / Fraction(factorial(k - r)) for k in range(r, 4)]
    def poly_sub(p1, p2):
        n = max(len(p1), len(p2))
        return [(p1[i] if i < len(p1) else Fraction(0)) - (p2[i] if i < len(p2) else Fraction(0)) for i in range(n)]

    d_polys = [poly_sub(q_poly(r), q_poly(r + 1) if r + 1 < 4 else []) for r in range(4)]
    e_polys = [poly_sub(d_polys[r + 1] if r + 1 < 4 else [], d_polys[r]) for r in range(4)]
    f_polys = [poly_sub(e_polys[r + 1] if r + 1 < 4 else [], e_polys[r]) for r in range(4)]

    best_tot = None
    best_info = None
    for num in (30, 32, 33, 34, 35, 36):
        lam_f = Fraction(num, 100)
        gA = Fraction(1) - lam_f
        gU = Fraction(1) - 2 * lam_f
        m_d = [poly_exp_sup_iv(p, gA) for p in d_polys]
        m_e = [poly_exp_sup_iv(p, gA) for p in e_polys]
        m_f = [poly_exp_sup_iv(p, gA) for p in f_polys]
        m_u = [avg_ur_sup_iv(r, gU) for r in range(4)]

        c10 = pt_iv(Fraction(8, 3)) * sum(m_u[r] * m_e[r] * m_d[r] for r in range(4))
        c11 = 2 * c10 + pt_iv(Fraction(8, 3)) * sum(m_u[r] * m_e[r] * m_e[r] for r in range(4))
        c20 = 2 * c10 + pt_iv(Fraction(8, 3)) * sum(m_u[r] * m_f[r] * m_d[r] for r in range(4))

        lam = pt_iv(lam_f)
        b_lin5 = pt_iv(Fraction(560000))  # covers certified B_2CD_lin5 (2.15) + B_2AB_lin5 (559745)
        b_2cd = 2 * c20 * pt_iv(Fraction(1, 2)) * pt_iv(Fraction(1, 2100)) * pt_iv(Fraction(15, 8)) * iv.sqrt(iv.pi) / (lam**3 * iv.sqrt(lam))
        r_ab = lam / 2
        b_2ab = 2 * c11 * 32 * 2 * 36 * 12 * iv.sqrt(2 * iv.pi) * (iv.sqrt(iv.pi) / (4 * r_ab * iv.sqrt(r_ab))) * iv.sqrt(iv.pi / r_ab)
        b_1abcd = pt_iv(Fraction(1, 2)) * c10 * pt_iv(Fraction(256, 9)) * (24 ** 4) * (j_const_iv / (lam**3 * iv.sqrt(lam)))
        tot = b_lin5 + b_2cd + b_2ab + b_1abcd
        if best_tot is None or tot.b < best_tot.b:
            best_tot = tot
            best_info = (lam_f, c10, c11, c20, b_2cd, b_2ab, b_1abcd, j_const_iv)

    return best_tot, best_info


# ============================================================================
# Part 2: 30-digit mpmath.iv parallel M_tilde(w) table + c_bulk_II + c_bulk_III
# ============================================================================

def _W_iv(h1, h2, Q):
    """Rigorous outward-rounded enclosure of W(h1, h2, Q; 1, 1) for h1 <= h2, Q >= 0."""
    c = h1 / h2
    sq = iv.sqrt(Q * (Q + 2))
    em = 1 + Q - sq
    ep = 1 + Q + sq
    if c.b <= em.a:
        return 1 / h2
    if c.a >= ep.b:
        return 1 / h1
    if sq.a <= 0:
        return iv.mpf([min((1 / h1).a, (1 / h2).a), max((1 / h1).b, (1 / h2).b)])
    cos_p = (c - 1 - Q) / sq
    # Clamp safely into [-1, 1] when interval straddles endpoint (continuous & monotone)
    if cos_p.b <= -1:
        return 1 / h2
    if cos_p.a >= 1:
        return 1 / h1
    cp_lo = max(cos_p.a, iv.mpf(-1).a)
    cp_hi = min(cos_p.b, iv.mpf(1).b)
    cos_c = iv.mpf([cp_lo, cp_hi])
    s_m = iv.sqrt(iv.mpf([max(iv.mpf(0).a, (1 - cos_c).a), (1 - cos_c).b]))
    s_p = iv.sqrt(iv.mpf([max(iv.mpf(0).a, (1 + cos_c).a), (1 + cos_c).b]))
    phi_s = 2 * iv.atan2(s_m, s_p)
    return (1 / h1) * (iv.pi - phi_s) / iv.pi + (1 / h2) * (2 / iv.pi) * iv.atan2(em * s_m, s_p)


def _F_min_frac(A, B):
    m = min(A, B)
    M = max(A, B)
    return (m * m) * (3 * M - m) / 6


def _worker_mtilde_bin(args):
    """Compute rigorous [Mt_lo, Mt_hi] in 30-digit mpmath.iv for one w-bin [wa_f, wb_f]."""
    wa_f, wb_f, na, nb, nS = args
    iv.dps = 30
    wa = pt_iv(wa_f)
    wb = pt_iv(wb_f)

    a_f = [Fraction(2 * i, na) for i in range(na + 1)]
    b_f = [Fraction(2 * j, nb) for j in range(nb + 1)]
    a_ed = [pt_iv(x) for x in a_f]
    xi_ed = [pt_iv(Fraction(k, nS)) for k in range(nS + 1)]
    dxi4 = [pt_iv((Fraction(k + 1, nS)**4 - Fraction(k, nS)**4) / 4) for k in range(nS)]

    cb_lo = [pt_iv(b_f[j] - b_f[j] * b_f[j] / 4) for j in range(nb)]
    cb_hi = [pt_iv(b_f[j + 1] - b_f[j + 1] * b_f[j + 1] / 4) for j in range(nb)]
    psi_lo4 = [(1 / (1 + iv.sqrt(1 + (wb - 1) * cb_hi[j]))) ** 4 for j in range(nb)]
    psi_hi4 = [(1 / (1 + iv.sqrt(1 + (wa - 1) * cb_lo[j]))) ** 4 for j in range(nb)]
    Smax_lo = [(wa - 1) / (1 + iv.sqrt(1 + (wa - 1) * cb_hi[j])) for j in range(nb)]
    Smax_hi = [(wb - 1) / (1 + iv.sqrt(1 + (wb - 1) * cb_lo[j])) for j in range(nb)]

    w_min = [[pt_iv(_F_min_frac(a_f[i + 1], b_f[j + 1]) - _F_min_frac(a_f[i + 1], b_f[j])
                    - _F_min_frac(a_f[i], b_f[j + 1]) + _F_min_frac(a_f[i], b_f[j]))
              for j in range(nb)] for i in range(na)]

    Mt_lo = iv.mpf(0)
    Mt_hi = iv.mpf(0)
    half = pt_iv(Fraction(1, 2))
    t_l = [a_ed[i] / 4 for i in range(na)]
    t_r = [a_ed[i + 1] / 4 for i in range(na)]
    omt_r = [1 - t_r[i] for i in range(na)]
    omt_l = [1 - t_l[i] for i in range(na)]

    for j in range(nb):
        sml = Smax_lo[j]
        smh = Smax_hi[j]
        cbl = cb_lo[j]
        cbh = cb_hi[j]
        pl4 = psi_lo4[j]
        ph4 = psi_hi4[j]
        for k in range(nS):
            xil = xi_ed[k]
            xir = xi_ed[k + 1]
            d4 = dxi4[k]
            Sl_lo = xil * sml
            Sr_hi = xir * smh
            num_hi = smh * (2 * (1 - xil) + cbh * (1 - xil * xil) * smh)
            num_lo = sml * (2 * (1 - xir) + cbl * (1 - xir * xir) * sml)
            pl4_d4 = pl4 * d4
            ph4_d4 = ph4 * d4
            for i in range(na):
                h1l = half + Sl_lo * t_l[i]
                h2l = half + Sl_lo * omt_r[i]
                h1r = half + Sr_hi * t_r[i]
                h2r = half + Sr_hi * omt_l[i]
                Q_hi = num_hi / (2 * h1l * h2l)
                Q_lo = num_lo / (2 * h1r * h2r)
                HW_lo = h1l * h2l * _W_iv(h1l, h2l, Q_hi)
                HW_hi = h1r * h2r * _W_iv(h1r, h2r, Q_lo)
                wm = w_min[i][j]
                Mt_lo += pl4_d4 * wm * HW_lo
                Mt_hi += ph4_d4 * wm * HW_hi

    # Return strings to preserve full 30-digit mpmath endpoints across process boundary
    mp.mp.dps = 35
    return str((Mt_lo / 8).a), str((Mt_hi / 8).b)


def certify_ultra_c_bulk():
    """Certify k=2 spacelike bulk constant c_bulk on Region II + Region III in 30-digit mpmath.iv."""
    iv.dps = 30
    mp.mp.dps = 35

    # 1. Exact symbolic verification of C_unit = 24^5 = 7,962,624
    c4_s = sp.pi / 24
    C_unit_sym = sp.simplify(sp.Rational(1, 2) * (8 * sp.pi) * sp.Rational(1, 64) * ((4 * sp.pi**2) ** 2) / (c4_s ** 5))
    assert C_unit_sym == 24**5, f"C_unit mismatch: {C_unit_sym}"
    C_unit_iv = iv.mpf(24**5)

    # 2. Exact SymPy root isolation for the 3 critical points of g''(t) = (2*sqrt(6)/9)*(4t^3-48t^2+147t-105)*e^{-t}
    t_s = sp.Symbol('t')
    dg2_poly = sp.Poly(-4 * t_s**3 + 60 * t_s**2 - 243 * t_s + 252, t_s)
    crit_iv = []
    for (lo, hi), _ in dg2_poly.intervals(eps=sp.Rational(1, 10**26)):
        crit_iv.append(span_iv(pt_iv(Fraction(lo.p, lo.q)), pt_iv(Fraction(hi.p, hi.q))))
    assert len(crit_iv) == 3

    scale_iv = 2 * iv.sqrt(6) / 9

    def g2_pt(t_iv):
        return scale_iv * (((4 * t_iv - 48) * t_iv + 147) * t_iv - 105) * iv.exp(-t_iv)

    crit_vals = [g2_pt(c) for c in crit_iv]

    def g2_minmax_iv(ta, tb):
        va = g2_pt(ta)
        vb = g2_pt(tb)
        lo = min(va.a, vb.a)
        hi = max(va.b, vb.b)
        for c_box, vc in zip(crit_iv, crit_vals):
            # If [ta.a, tb.b] can possibly contain the critical point c_box, include its value range!
            if ta.a < c_box.b and c_box.a < tb.b:
                lo = min(lo, vc.a)
                hi = max(hi, vc.b)
        return iv.mpf(lo), iv.mpf(hi)

    # 3. Build exact rational w-grid on [1, 8.5]
    #    [1.0, 1.5] (14 bins, 12x24x12), [1.5, 3.8] (84 bins, 22x44x22), [3.8, 8.5] (24 bins, 10x18x10)
    tasks = []
    w_edges_f = []
    segs = [
        (Fraction(1, 1), Fraction(3, 2), 14, (12, 24, 12)),
        (Fraction(3, 2), Fraction(19, 5), 84, (22, 44, 22)),
        (Fraction(19, 5), Fraction(17, 2), 24, (10, 18, 10)),
    ]
    for wa_s, wb_s, cnt, (na, nb, nS) in segs:
        step = (wb_s - wa_s) / cnt
        for idx in range(cnt):
            a_f = wa_s + step * idx
            b_f = wa_s + step * (idx + 1)
            w_edges_f.append((a_f, b_f))
            tasks.append((a_f, b_f, na, nb, nS))

    n_workers = min(os.cpu_count() or 4, 16)
    t0 = time.time()
    with Pool(processes=n_workers) as pool:
        results = pool.map(_worker_mtilde_bin, tasks)
    dt_table = time.time() - t0
    print(f"  [mpmath.iv 30-dps] Built {len(tasks)}-bin M_tilde(w) table across {n_workers} cores in {dt_table:.1f}s", flush=True)

    Mt_lo_c = [iv.mpf(r[0]).a for r in results]
    Mt_hi_c = [iv.mpf(r[1]).b for r in results]
    # Quick sanity print at w ~ 2.3
    mid_idx = 14 + 30
    ratio_mid = (Mt_hi_c[mid_idx] / Mt_lo_c[mid_idx]).b
    print(f"  Sample certified M_tilde bin [{float(w_edges_f[mid_idx][0]):.3f}, {float(w_edges_f[mid_idx][1]):.3f}]: "
          f"Mt_lo={float(Mt_lo_c[mid_idx].a):.6e}, Mt_hi={float(Mt_hi_c[mid_idx].b):.6e}, "
          f"ratio={float(ratio_mid):.4f}", flush=True)

    # Expand into fine 1D sub-bins (sub=10) with exact int_{wa}^{wb} (w-1)^4 dw = ((wb-1)^5 - (wa-1)^5)/5
    sub = 10
    wa_sq_f = []
    wb_sq_f = []
    dw5_f = []
    Mtl_f = []
    Mth_f = []
    for (a_f, b_f), ml, mh in zip(w_edges_f, Mt_lo_c, Mt_hi_c):
        step = (b_f - a_f) / sub
        for j in range(sub):
            x0 = a_f + step * j
            x1 = a_f + step * (j + 1)
            wa_sq_f.append(pt_iv(x0 * x0))
            wb_sq_f.append(pt_iv(x1 * x1))
            dw5_f.append(pt_iv(((x1 - 1)**5 - (x0 - 1)**5) / 5))
            Mtl_f.append(ml)
            Mth_f.append(mh)

    # 4. Exact non-asymptotic finite-(chi_min, K0) corrections in mpmath.iv
    #    Parameters: chi_min = 10, K0 = 10^6, u0 = 1/10, a_cut = 1/10, w_max = 17/2 = 8.5, s_max = 764/100
    chi_min = iv.mpf(10)
    K0 = iv.mpf(10**6)
    u0_f = Fraction(1, 10)
    acut_f = Fraction(1, 10)
    u0 = pt_iv(u0_f)
    acut = pt_iv(acut_f)
    wmax_f = Fraction(17, 2)
    wmax = pt_iv(wmax_f)
    smax_f = Fraction(764, 100)
    # Rigorous L_g = s_max * (K0 * exp(chi_min))^4
    Lg_iv = pt_iv(smax_f) * ((K0 * iv.exp(chi_min)) ** 4)

    # Max R, h, Q, D on compact box w <= w_max = 8.5:
    R_box = (wmax - 1) / 2               # 3.75
    h_box = pt_iv(Fraction(1, 2)) + R_box # 4.25
    Q_box = 2 * (wmax - 1)                # 15.0 (since 2*h1*h2 >= 1/2)
    D_box = h_box * (1 + Q_box + iv.sqrt(Q_box * (Q_box + 2)))
    delta1 = (iv.exp(-chi_min) + iv.exp(-2 * chi_min)) / u0
    delta2 = iv.exp(-chi_min) / u0

    def E_diamond_iv(kappa_f):
        gam_f = (kappa_f - 1) / (kappa_f + 1)
        um_f = Fraction(1, 2) - u0_f
        val_f = 8 * (1 - (1 - gam_f)**3) * (Fraction(1, 16) - acut_f**4) * (um_f / 4 - (um_f**3) / 3)
        return pt_iv(val_f), pt_iv(1 - gam_f) * acut

    def eta_factors_iv(a_min_iv):
        # Lower bound factor (1 - eta_LB) and upper bound factor (1 + eta_UB) on w <= w_max
        add_lb = (1 + delta1) * (R_box + h_box * (1 + Q_box)) / (K0 * a_min_iv)
        sub_one = D_box / (K0 * a_min_iv)
        lb_fac = (1 - add_lb) / (1 + delta1) - sub_one
        assert lb_fac.a > 0
        add_ub = (R_box + h_box * (1 + Q_box) + (h_box * h_box) / (u0 * K0 * iv.exp(2 * chi_min))) / (K0 * a_min_iv)
        ub_fac = (1 + add_ub) / (1 - delta2)
        return iv.mpf(lb_fac.a), iv.mpf(ub_fac.b)

    # Exact Gamma tail on w >= w_max = 8.5 for Region II (where t = s w^2 > 7.639, g'' > 0):
    # Global finite-diamond bound (no ubf assumption): cosh(eta_1) - 1 < 1 / (delta e^chi h_1) =>
    # M_true(w)/a_- <= (1/a_min) * ((w-1)^4/384 + (11/7680)*(w-1)^5) <= (C_tail_poly / a_min) * w^5.
    # (Extra factor of 2 included conservatively: 1/192 and 11/3840.)
    C_tail_poly = 2 * (1 / (384 * wmax) + pt_iv(Fraction(11, 7680)))

    def tail_pos_ub_iv(sa_iv, a_min_iv):
        t0 = sa_iv * (wmax * wmax)
        # int_{t0}^oo t^5 e^{-t} dt = e^{-t0} (t0^5 + 5 t0^4 + 20 t0^3 + 60 t0^2 + 120 t0 + 120)
        inc_gam = iv.exp(-t0) * (((((t0 + 5) * t0 + 20) * t0 + 60) * t0 + 120) * t0 + 120)
        val = pt_iv(Fraction(1, 2)) * (C_tail_poly / a_min_iv) * (4 * scale_iv) * (1 / (sa_iv ** 3)) * inc_gam
        return iv.mpf(val.b)

    # 5. Integrate Region II (s in [0.55, 1.45], I < 0) and Region III (s in [2.20, 7.64], I > 0)
    kappas_II = [Fraction(105, 100), Fraction(108, 100), Fraction(110, 100), Fraction(112, 100), Fraction(115, 100), Fraction(118, 100)]
    kappas_III = [Fraction(115, 100), Fraction(125, 100), Fraction(140, 100), Fraction(160, 100), Fraction(200, 100), Fraction(300, 100)]

    # Precompute E_diamond and eta_factors per kappa
    info_II = []
    for kf in kappas_II:
        Ed, amin = E_diamond_iv(kf)
        lbf, ubf = eta_factors_iv(amin)
        info_II.append((pt_iv(kf), Ed, amin, lbf, ubf))

    info_III = []
    for kf in kappas_III:
        Ed, amin = E_diamond_iv(kf)
        lbf, ubf = eta_factors_iv(amin)
        info_III.append((pt_iv(kf), Ed, amin, lbf, ubf))

    # Region II: 72 subintervals on [55/100, 145/100]
    n_s2 = 72
    s2_lo, s2_hi = Fraction(55, 100), Fraction(145, 100)
    ds2 = (s2_hi - s2_lo) / n_s2
    c_bulk_II = iv.mpf(0)
    pos_bins_II = 0
    for idx in range(n_s2):
        sa = pt_iv(s2_lo + ds2 * idx)
        sb = pt_iv(s2_lo + ds2 * (idx + 1))
        ds_iv = pt_iv(ds2)
        neg_lb = iv.mpf(0)
        pos_ub_box = iv.mpf(0)
        for wa2_i, wb2_i, dw5_i, ml_i, mh_i in zip(wa_sq_f, wb_sq_f, dw5_f, Mtl_f, Mth_f):
            glo, ghi = g2_minmax_iv(sa * wa2_i, sb * wb2_i)
            if ghi.b < 0:
                neg_lb += dw5_i * ml_i * (-ghi.b)
            if ghi.b > 0:
                pos_ub_box += dw5_i * mh_i * ghi.b
        best_c = iv.mpf(0)
        for k_iv, Ed, amin, lbf, ubf in info_II:
            tail_ub = tail_pos_ub_iv(sa, amin)
            net = lbf * neg_lb.a - k_iv * ubf * pos_ub_box.b - tail_ub.b
            if net.a > 0:
                c_i = C_unit_iv * Ed * ds_iv * (sa ** 3) * iv.sqrt(sa) * (net.a ** 2)
                if c_i.a > best_c.a:
                    best_c = iv.mpf(c_i.a)
        if best_c.a > 0:
            pos_bins_II += 1
            c_bulk_II += best_c

    # Region III: 60 subintervals on [220/100, 764/100]
    # Note: for s >= 2.20, ALL negative g''(t) satisfy s*w^2 < 7.639 => w < sqrt(7.639/2.20) = 1.864 < 8.5!
    # So ZERO negative tail exists outside w <= 8.5! Verify explicitly:
    assert (pt_iv(Fraction(220, 100)) * wmax * wmax).a > iv.mpf('7.64').b
    n_s3 = 60
    s3_lo, s3_hi = Fraction(220, 100), Fraction(764, 100)
    ds3 = (s3_hi - s3_lo) / n_s3
    c_bulk_III = iv.mpf(0)
    pos_bins_III = 0
    for idx in range(n_s3):
        sa = pt_iv(s3_lo + ds3 * idx)
        sb = pt_iv(s3_lo + ds3 * (idx + 1))
        ds_iv = pt_iv(ds3)
        pos_lb = iv.mpf(0)
        neg_ub = iv.mpf(0)
        for wa2_i, wb2_i, dw5_i, ml_i, mh_i in zip(wa_sq_f, wb_sq_f, dw5_f, Mtl_f, Mth_f):
            glo, ghi = g2_minmax_iv(sa * wa2_i, sb * wb2_i)
            if glo.a > 0:
                pos_lb += dw5_i * ml_i * glo.a
            if glo.a < 0:
                neg_ub += dw5_i * mh_i * (-glo.a)
        best_c = iv.mpf(0)
        for k_iv, Ed, amin, lbf, ubf in info_III:
            net = lbf * pos_lb.a - k_iv * ubf * neg_ub.b
            if net.a > 0:
                c_i = C_unit_iv * Ed * ds_iv * (sa ** 3) * iv.sqrt(sa) * (net.a ** 2)
                if c_i.a > best_c.a:
                    best_c = iv.mpf(c_i.a)
        if best_c.a > 0:
            pos_bins_III += 1
            c_bulk_III += best_c

    c_total = iv.mpf((c_bulk_II + c_bulk_III).a)
    return c_total, iv.mpf(c_bulk_II.a), iv.mpf(c_bulk_III.a), Lg_iv, pos_bins_II, pos_bins_III


# ============================================================================
# Part 4: [diagnostic] Full-diamond k=2 spacelike asymptotic prefactor
# ============================================================================

def diagnostic_full_diamond_k2_prefactor():
    """Numerical [diagnostic] (NOT a rigorous bound) of true lim_{L->oo} B_2^{SL}/(eps L^{3/2} ln L)."""
    scale = 2 * math.sqrt(6) / 9.0
    def g2_np(t):
        return scale * (((4 * t - 48) * t + 147) * t - 105) * np.exp(-t)

    def W_rho(h1, h2, Q, rho):
        h1, h2, Q = np.broadcast_arrays(h1, h2, Q)
        c = h1 / (rho * h2)
        sq = np.sqrt(np.maximum(0.0, Q * (Q + 2.0)))
        em = 1.0 + Q - sq
        ep = 1.0 + Q + sq
        res = np.empty_like(c, dtype=float)
        m_lo = (c <= em)
        m_hi = (c >= ep)
        m_mid = ~(m_lo | m_hi)
        res[m_lo] = (1.0 / h2)[m_lo]
        res[m_hi] = (rho / h1)[m_hi]
        if np.any(m_mid):
            cm = c[m_mid]; Qm = Q[m_mid]; sqm = sq[m_mid]; emm = em[m_mid]
            cos_p = np.clip((cm - 1.0 - Qm) / sqm, -1.0, 1.0)
            s_m = np.sqrt(np.maximum(0.0, 1.0 - cos_p))
            s_p = np.sqrt(np.maximum(0.0, 1.0 + cos_p))
            phi_s = 2.0 * np.arctan2(s_m, s_p)
            res[m_mid] = (rho / h1)[m_mid] * (math.pi - phi_s) / math.pi + (1.0 / h2)[m_mid] * (2.0 / math.pi) * np.arctan2(emm * s_m, s_p)
        return res

    def M_rho_mid(w, rho, n):
        a = (np.arange(n) + 0.5) / n * 2.0; da = 2.0 / n
        b = (np.arange(n) + 0.5) / n * 2.0; db = 2.0 / n
        xi = (np.arange(n) + 0.5) / n; dxi = 1.0 / n
        A = a[:, None, None]; B = b[None, :, None]; XI = xi[None, None, :]
        cb = B - 0.25 * B * B
        Smax = (w - 1.0) / (1.0 + np.sqrt(1.0 + (w - 1.0) * cb))
        S = XI * Smax
        t = A / 4.0
        h1 = 0.5 + S * t; h2 = 0.5 + S * (1.0 - t)
        Q = (1.0 - XI) * Smax * (2.0 + cb * (1.0 + XI) * Smax) / (2.0 * h1 * h2)
        W_avg = 0.5 * (W_rho(h1, h2, Q, rho) + W_rho(h2, h1, Q, rho))
        return float(np.sum(0.125 * (Smax**4) * (XI**3) * np.minimum(A, B) * da * db * dxi * h1 * h2 * W_avg))

    out = []
    for n_y, n_m, n_w in [(8, 12, 220), (12, 16, 300)]:
        yn, yw = leggauss(n_y)
        ys = 0.5 * (yn + 1.0); ywts = 0.5 * yw
        w_grid = 1.0 + (np.linspace(0, 1, n_w)**2.0) * 40.0
        w_mid = 0.5 * (w_grid[:-1] + w_grid[1:]); dw = np.diff(w_grid)
        s_grid = np.concatenate([
            np.linspace(0.0005, 0.02, 20),
            np.linspace(0.022, 0.28, 45),
            np.linspace(0.29, 1.85, 35),
            np.linspace(1.90, 10.0, 20),
        ])
        s_mid = 0.5 * (s_grid[:-1] + s_grid[1:]); ds = np.diff(s_grid)
        tot = r1 = r2 = r3 = 0.0
        for y_v, y_w in zip(ys, ywts):
            rho = (1.0 + y_v) / (1.0 - y_v)
            Mw = np.array([M_rho_mid(w, rho, n_m) for w in w_mid])
            Is = g2_np(s_mid[:, None] * (w_mid[None, :]**2)) @ (Mw * dw)
            dens = (s_mid**3.5) * (Is**2) * ds
            fac = (24**5 / 8.0) * y_w * ((1.0 - y_v)**2)
            tot += fac * np.sum(dens)
            r1 += fac * np.sum(dens[s_mid < 0.28])
            r2 += fac * np.sum(dens[(s_mid >= 0.28) & (s_mid < 1.85)])
            r3 += fac * np.sum(dens[s_mid >= 1.85])
        out.append((n_y, n_m, n_w, tot, r1, r2, r3))
    return out


def main():
    t_start = time.time()
    print("=== Part 1: Ultra-Tight B_Endpt5 (45-digit mpmath.iv, asymmetric split + exact J_CONST) ===")
    b5_tot, b5_info = certify_ultra_b_endpt5()
    lam_f, c10, c11, c20, b_2cd, b_2ab, b_1abcd, j_const_iv = b5_info
    print(f"[exact] J_CONST = (sqrt(pi)/16)*(2 - 2*sqrt(2) + 14*ln(1+sqrt(2))) = {float(j_const_iv.a):.12f}")
    print(f"[bound] Optimal lam = {lam_f} (gA={1-lam_f}, gU={1-2*lam_f}): c10<={float(c10.b):.4f}, c11<={float(c11.b):.4f}, c20<={float(c20.b):.4f}")
    print(f"[bound] B_2CD_nl<={float(b_2cd.b):.4e}, B_2AB_nl<={float(b_2ab.b):.4e}, B_1ABCD_nl<={float(b_1abcd.b):.4e}")
    print(f"[bound] B_Endpt5_total <= {float(b5_tot.b):.6e}  (vs old 3.028e17 -> {3.028e17/float(b5_tot.b):.2e}x tighter!)")

    print("\n=== Part 2: Ultra-Tight k=2 Spacelike Bulk c_bulk (30-digit mpmath.iv, 1D M_tilde reduction) ===")
    c_tot, c_II, c_III, Lg_iv, bins_II, bins_III = certify_ultra_c_bulk()
    print(f"[bound] Region II  (s in [0.55, 1.45], I < 0, {bins_II}/72 bins > 0): c_bulk_II  >= {float(c_II.a):.6e}")
    print(f"[bound] Region III (s in [2.20, 7.64], I > 0, {bins_III}/60 bins > 0): c_bulk_III >= {float(c_III.a):.6e}")
    print(f"[bound] TOTAL certified c_bulk >= {float(c_tot.a):.6e}  (vs old 1.28e-10 -> {float(c_tot.a)/1.28e-10:.2e}x larger!)")
    print(f"[bound] Cutoff Lg <= {float(Lg_iv.b):.6e}  (ln Lg <= {float(iv.log(Lg_iv).b):.4f})")

    print("\n=== Part 3: Certified High-Density Positivity Threshold log10(L*) (45-digit mpmath.iv, eps=1) ===")
    iv.dps = 45
    mp.mp.dps = 45
    c_iv = iv.mpf(str(c_tot.a))
    b5_iv = iv.mpf(str(b5_tot.b))
    lg_45 = iv.mpf(str(Lg_iv.b))
    # Criterion: c_bulk * ln(L / Lg) > m * (B_Endpt5 + 2705 / (eps * sqrt(L))), with eps*sqrt(L) >= 1
    log10_m1 = (iv.log(lg_45) + (b5_iv + 2705) / c_iv) / iv.log(10)
    log10_m2 = (iv.log(lg_45) + 2 * (b5_iv + 2705) / c_iv) / iv.log(10)
    print(f"[bound] Original handoff threshold (J > |E|): log10(L) >= 2.1000e+27")
    print(f"[bound] Round-4 threshold          (J > |E|): log10(L) >= 2.7625e+22")
    print(f"[bound] NEW ULTRA threshold (J > 0,   m=1)  : log10(L) >= {float(log10_m1.b):.6e}")
    print(f"[bound] NEW ULTRA threshold (J > |E|, m=2)  : log10(L) >= {float(log10_m2.b):.6e}  "
          f"(compressed {2.1e27/float(log10_m2.b):.2e}x vs 2.1e27, {1.78e31/float(log10_m2.b):.2e}x vs 1.78e31!)")

    print("\n=== Part 4: [diagnostic] Full-Diamond k=2 Spacelike Asymptotic Prefactor (NOT a bound) ===")
    for n_y, n_m, n_w, tot, r1, r2, r3 in diagnostic_full_diamond_k2_prefactor():
        print(f"[diagnostic] GL-{n_y:2d}, n_M={n_m:2d}, n_w={n_w:3d}: C_SL_k2_true ~ {tot:.6f} "
              f"(Reg I: {r1:.6f}, Reg II: {r2:.6f}, Reg III: {r3:.6f})")

    print(f"\nTotal runtime: {time.time() - t_start:.1f}s")


if __name__ == '__main__':
    main()
