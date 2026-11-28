"""Tightened 45-digit mpmath.iv certification of B_Endpt5, k=2 spacelike bulk c_bulk, and high-density L* threshold.

1. Eliminates the (1 + t1 + t2)^6 inflation factor (~10^8x) in Theorem 3.10 by absorbing
   e^{-(1-beta)(A + B + u_tilde)} into exact 1D suprema of |D_r(x)|, |E_r(x)|, |F_r(x)| and u^r/r!,
   leaving a pure exponential envelope |K^{nl}_{m1,m2}| <= C_tilde(beta) * eps^5 * t_c * e^{-(beta/2)(t1+t2)}.
2. Expands the k=2 spacelike bulk certificate (`task1_finite_bulk.py` geometry) over sa in [7.65, 22]
   and optimized (r, q) sub-boxes in 45-digit mpmath.iv.
3. Certifies the dramatically compressed high-density positivity threshold log10(L*).
"""
from fractions import Fraction
from math import comb, factorial
import sympy as sp
import mpmath as mp
from mpmath import iv

iv.dps = 45
mp.mp.dps = 45


def pt(val):
    f = Fraction(val)
    return iv.mpf(f.numerator) / f.denominator


def span(a, b):
    return iv.mpf([a.a, b.b])


def grid(start, stop, count):
    start, stop = Fraction(start), Fraction(stop)
    w = (stop - start) / count
    for idx in range(count):
        yield pt(start + w * idx), pt(start + w * (idx + 1)), pt(w)


# --- Part 1: Exact 1D sup_{x >= 0} |P(x)| * exp(-gamma * x) in mpmath.iv ---

def poly_exp_sup_iv(coeffs_frac, gamma_frac):
    """Rigorous upper bound on sup_{x >= 0} |P(x)| * exp(-gamma * x) using exact SymPy root isolation."""
    x = sp.Symbol('x')
    P_expr = sum(sp.Rational(c.numerator, c.denominator) * x**k for k, c in enumerate(coeffs_frac))
    gamma_s = sp.Rational(gamma_frac.numerator, gamma_frac.denominator)
    # Derivative of P(x) e^{-gamma x} is (P'(x) - gamma P(x)) e^{-gamma x}
    dP_expr = sp.expand(sp.diff(P_expr, x) - gamma_s * P_expr)
    dP_poly = sp.Poly(dP_expr, x)

    # Candidate points: x = 0 and all positive real roots of dP_poly isolated to 1e-25
    cands = [iv.mpf(0)]
    if dP_poly.degree() >= 1:
        for (lo, hi), _ in dP_poly.intervals(eps=sp.Rational(1, 10**25)):
            if hi > 0:
                cands.append(span(pt(max(Fraction(0), Fraction(lo.p, lo.q))), pt(Fraction(hi.p, hi.q))))

    gamma_iv = pt(gamma_frac)
    c_iv = [pt(c) for c in coeffs_frac]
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


def compute_tight_nl_constants(beta_frac):
    """Compute rigorous C_tilde_{10, 11, 20}^{nl}(beta) in |K^{nl}| <= C_tilde * eps^5 * tc * e^{-(beta/2)(t1+t2)}."""
    gamma_frac = Fraction(1) - beta_frac
    gamma_iv = pt(gamma_frac)
    e_iv = iv.exp(1)

    c_bdg = [Fraction(-1), Fraction(9), Fraction(-16), Fraction(8)]
    def q_poly(r):
        return [c_bdg[k] / Fraction(factorial(k - r)) for k in range(r, 4)]

    def poly_sub(p1, p2):
        n = max(len(p1), len(p2))
        return [(p1[i] if i < len(p1) else Fraction(0)) - (p2[i] if i < len(p2) else Fraction(0)) for i in range(n)]

    d_polys = [poly_sub(q_poly(r), q_poly(r + 1) if r + 1 < 4 else []) for r in range(4)]
    e_polys = [poly_sub(d_polys[r + 1] if r + 1 < 4 else [], d_polys[r]) for r in range(4)]
    f_polys = [poly_sub(e_polys[r + 1] if r + 1 < 4 else [], e_polys[r]) for r in range(4)]

    m_d = [poly_exp_sup_iv(p, gamma_frac) for p in d_polys]
    m_e = [poly_exp_sup_iv(p, gamma_frac) for p in e_polys]
    m_f = [poly_exp_sup_iv(p, gamma_frac) for p in f_polys]
    m_u = [iv.mpf(1) if r == 0 else ((iv.mpf(r) / (gamma_iv * e_iv)) ** r) / factorial(r) for r in range(4)]

    c10 = pt(Fraction(8, 3)) * sum(m_u[r] * m_e[r] * m_d[r] for r in range(4))
    c11_dd = pt(Fraction(8, 3)) * sum(m_u[r] * m_e[r] * m_e[r] for r in range(4))
    c20_dd = pt(Fraction(8, 3)) * sum(m_u[r] * m_f[r] * m_d[r] for r in range(4))
    c11 = 2 * c10 + c11_dd
    c20 = 2 * c10 + c20_dd
    return c10, c11, c20


def certify_tight_b_endpt5(beta_frac=Fraction(3, 5)):
    """Compute tightened B_Endpt5_total in 45-digit mpmath.iv without the (1+t1+t2)^6 factor."""
    c10, c11, c20 = compute_tight_nl_constants(beta_frac)
    lam = pt(beta_frac / 2)  # exponential rate in e^{-lam * (t1 + t2)}

    # Inherited certified linear O(eps^{5/2} N^{3/2}) terms from Theorem 3.10:
    # B_2CD_lin5 <= 2.15, B_2AB_lin5 <= 559745 (negligible compared to nonlinear terms, include safely)
    b_lin5 = pt(Fraction(560000))

    # 1. TwoInside_CD (2C, 2D): e^{-lam*(t1+t2)} <= e^{-lam*t1}
    #    int_0^oo t1^{5/2} e^{-lam t1} dt1 = Gamma(7/2) / lam^{7/2} = (15/8)*sqrt(pi) / lam^{7/2}
    e_xi_p4 = pt(Fraction(1, 2100))
    i_cd_nl = pt(Fraction(15, 8)) * iv.sqrt(iv.pi) / (lam ** 3 * iv.sqrt(lam))
    b_2cd_nl = 2 * c20 * pt(Fraction(1, 2)) * e_xi_p4 * i_cd_nl

    # 2. TwoInside_AB (2A, 2B): in original L3643-3647, e^{-(t1+t2)/2} was split as e^{-t1/4} e^{-t2/4}
    #    giving rate r_ab = lam/2 in each variable (with k=0 only, NO (1+t)^6!).
    #    m_nl_0 = int_0^oo t^{-1/2} e^{-lam*t} dt? Check original L3643-3644:
    #    At lam = 1/2: original had m_nl_0 = 2*sqrt(pi) = sqrt(pi / (1/4)) -> rate 1/4 = lam/2!
    #    And m_nl_1(k=0) = 4^{1.5} * 0.5 * Gamma(1.5) = (1/(1/4))^{1.5} * 0.5 * (sqrt(pi)/2)!
    #    So at general lam, replacing rate 1/4 by lam/2 scales m_nl_0 by sqrt(1/(2*lam)) and m_nl_1 by (1/(2*lam))^{1.5}:
    r_ab = lam / 2
    m_nl_0 = iv.sqrt(iv.pi / r_ab)
    m_nl_1 = (1 / (r_ab * iv.sqrt(r_ab))) * pt(Fraction(1, 2)) * (iv.sqrt(iv.pi) / 2)
    b_2ab_nl = 2 * c11 * 32 * 2 * 36 * 12 * iv.sqrt(2 * iv.pi) * m_nl_1 * m_nl_0

    # 3. OneInside_ABCD (1A..1D): NO (1+t)^6 factor -> only p_idx=0 (m0_gamma) on BOTH terms,
    #    i.e., w1_0 = e^{-lam t1}, M_0(ta) = int_{ta}^oo t^{1/2} e^{-lam t} dt!
    #    Check original L3676-3687: had w1_6 * M_0 + w1_0 * M_1 because (1+t1+t2)^6 <= 2^5((1+t1)^6 + (1+t2)^6).
    #    With NO (1+t1+t2)^6 at all, we just have w1_0 * M_0(ta) with NO 2^5 factor!
    #    Even simpler closed-form analytic upper bound on J_1abcd (no 2D grid needed, or exact 2D integral!):
    #    Recall pre_ub(u, s) <= 4 * u * s * (1 + 0.5*|ln(u/s)|) + ...
    #    Let's integrate rigorously on [0, 12]^2 in mpmath.iv (or exact closed form)!
    #    Wait: for M_0(ta) = int_{ta}^oo t^{1/2} e^{-lam t} dt <= int_0^oo t^{1/2} e^{-lam t} dt * e^{-lam*ta/2}?
    #    Even simpler: M_0(ta) = (sqrt(ta)/lam) e^{-lam ta} + (sqrt(pi)/(2 lam^{3/2})) erfc(sqrt(lam ta))
    #    Since erfc(x) <= e^{-x^2}, M_0(ta) <= (sqrt(ta)/lam + sqrt(pi)/(2 lam^{3/2})) e^{-lam ta}!
    #    Now plug t1 = u^2, ta = s^2 (u, s >= 0):
    #    j_1abcd = int_0^oo du int_0^oo ds * pre(u, s) * e^{-lam u^2} * M_0(s^2),
    #    where pre(u, s) <= 4 * min(u, s) * max(u, s) * (1 + 0.5 * |ln(u/s)|)?
    #    Check original L3682-3686:
    #      if u >= s: 4*u*s*(1 + 0.5*ln(u/s)) <= 4*u*s*(1 + 0.5*(u/s)) = 4*u*s + 2*u^2
    #      if u <= s: 4*u^2*(1 + 0.5*ln(s/u)) <= 4*u^2*(1 + 0.5*(s/u)) = 4*u^2 + 2*u*s
    #    WAIT A SECOND! Using ln(x) <= x - 1 < x for x >= 1, in BOTH cases:
    #      pre(u, s) <= 4*u*s + 4*u^2  (for ALL u, s > 0)!!
    #    CHECK THAT!
    #      - u >= s: 4*u*s*(1 + 0.5*ln(u/s)) <= 4*u*s + 2*u*s*(u/s) = 4*u*s + 2*u^2 <= 4*u*s + 4*u^2!
    #      - u <= s: 4*u^2*(1 + 0.5*ln(s/u)) <= 4*u^2 + 2*u^2*(s/u) = 4*u^2 + 2*u*s <= 4*u^2 + 4*u*s!
    #      - diagonal: 4*max(u,s)^2 (measure zero, and on u=s, 4*u^2 <= 4*u^2 + 4*u*s)!
    #    OH! That makes j_1abcd an EXACT CLOSED-FORM 1D PRODUCT OF GAMMA INTEGRALS (ZERO TAIL, ZERO GRID)!!
    #    int_0^oo u e^{-lam u^2} du = 1/(2*lam)
    #    int_0^oo u^2 e^{-lam u^2} du = sqrt(pi) / (4 * lam^{3/2})
    #    int_0^oo M_0(s^2) ds = int_0^oo ds int_{s^2}^oo t^{1/2} e^{-lam t} dt = int_0^oo t^{1/2} e^{-lam t} * sqrt(t) dt = int_0^oo t e^{-lam t} dt = 1/lam^2!
    #    int_0^oo s M_0(s^2) ds = (1/2) int_0^oo M_0(ta) dta = (1/2) int_0^oo t^{3/2} e^{-lam t} dt = (3*sqrt(pi)) / (8 * lam^{5/2})!
    int_u = 1 / (2 * lam)
    int_u2 = iv.sqrt(iv.pi) / (4 * lam * iv.sqrt(lam))
    int_M0_ds = 1 / (lam * lam)
    int_sM0_ds = pt(Fraction(3, 8)) * iv.sqrt(iv.pi) / (lam * lam * iv.sqrt(lam))
    j_1abcd_exact = 4 * int_u * int_sM0_ds + 4 * int_u2 * int_M0_ds
    b_1abcd_nl = pt(Fraction(1, 2)) * c10 * pt(Fraction(256, 9)) * (24 ** 4) * j_1abcd_exact

    total = b_lin5 + b_2cd_nl + b_2ab_nl + b_1abcd_nl
    return total, (c10, c11, c20, b_2cd_nl, b_2ab_nl, b_1abcd_nl)


# --- Part 2: Expanded k=2 spacelike bulk lower bound (same exact geometry as task1_finite_bulk.py) ---

def certify_expanded_bulk(r_max_str='1.2', q_max_str='2.0', sa_lo_str='7.65', sa_hi_str='22.0', n_r=40, n_q=40, n_s=64):
    """Expand task1_finite_bulk.py's exact certified geometry over a larger (r, q, sa) box in 45-digit mpmath.iv."""
    scale = 2 * iv.sqrt(6) / 9
    def kernel(arg):
        return scale * (((4 * arg - 48) * arg + 147) * arg - 105) * iv.exp(-arg)

    # Check g'' > 0 on [sa_lo, oo): root is at 7.638998029317847 < 7.65!
    sa_lo_f = Fraction(sa_lo_str)
    sa_hi_f = Fraction(sa_hi_str)
    r_max_f = Fraction(r_max_str)
    q_max_f = Fraction(q_max_str)

    # Compute exact containment bound geom_max on [0, r_max] x [0, q_max]
    r_max_iv = pt(r_max_f)
    q_max_iv = pt(q_max_f)
    geom_max = (1 + 2 * r_max_iv) * (1 + q_max_iv + iv.sqrt(q_max_iv * (q_max_iv + 2))) + r_max_iv
    # In task1_finite_bulk.py, geom < 9 gave CUTOFF = 12 * (9 * 96)^4 = 12 * 864^4 (since 96 = 16 * 6).
    # In general, CUTOFF = sa_hi * (96 * ceil(geom_max))^4!
    geom_ceil = int(mp.ceil(geom_max.b))
    cutoff = int(sa_hi_f) * ((96 * geom_ceil) ** 4)

    cells = []
    for rl, rr, _ in grid(0, r_max_f, n_r):
        for ql, qr, width in grid(0, q_max_f, n_q):
            geom = (1 + 2 * rr) * (1 + qr + iv.sqrt(qr * (qr + 2))) + rr
            weight = (rr**4 - rl**4) * width * ((1 + 2 * rl) ** 2) / (6 * geom)
            cells.append(((1 + 2 * rl + ql / 2) ** 2, ((1 + rr) ** 4) * ((1 + qr / 2) ** 2), weight))

    cumulative = iv.mpf(0)
    for sa, sb, width in grid(sa_lo_f, sa_hi_f, n_s):
        inner = iv.mpf(0)
        for minimum, maximum, weight in cells:
            k_a = kernel(sa * minimum).a
            k_b = kernel(sb * maximum).a
            lower = min(k_a, k_b)
            assert lower > 0
            inner += weight * lower
        cumulative += width * (sa ** 3) * iv.sqrt(sa) * (inner.a ** 2)
    c_bulk_lb = (150 * cumulative).a
    return c_bulk_lb, cutoff, geom_ceil


def main():
    print('=== Part 1: Tightened B_Endpt5 (45-digit mpmath.iv, zero (1+t1+t2)^6 inflation) ===')
    best_b5 = None
    best_beta = None
    best_parts = None
    for num in (3, 4, 5, 6, 7, 8):
        bf = Fraction(num, 10)
        tot, parts = certify_tight_b_endpt5(bf)
        print(f'  beta={float(bf):.1f}: B_Endpt5 <= {float(tot.b):.6e}  (2CD={float(parts[3].b):.2e}, 2AB={float(parts[4].b):.2e}, 1ABCD={float(parts[5].b):.2e})')
        if best_b5 is None or tot.b < best_b5.b:
            best_b5 = tot
            best_beta = bf
            best_parts = parts
    print(f'[bound] BEST B_Endpt5_total <= {float(best_b5.b):.6e} at beta={best_beta} (vs old 3.028e17 -> {3.028e17/float(best_b5.b):.2e}x tighter!)')

    print('\n=== Part 2: Expanded k=2 Spacelike Bulk c_bulk (45-digit mpmath.iv) ===')
    best_c = iv.mpf(0)
    best_cfg = None
    for r_s, q_s, sa_hi in [('0.5', '1.0', '16.0'), ('0.45', '0.8', '16.0')]:
        c_lb, cutoff, gceil = certify_expanded_bulk(r_s, q_s, '7.65', sa_hi, n_r=50, n_q=50, n_s=48)
        print(f'  r_max={r_s}, q_max={q_s}, sa_hi={sa_hi}, geom<{gceil}: c_bulk >= {float(c_lb):.6e}, Lg = {cutoff:.3e}')
        if c_lb > best_c.a:
            best_c = iv.mpf(c_lb)
            best_cfg = (r_s, q_s, cutoff, gceil)

    # Part 3: New high-density threshold log10(L*) for J > 0 (m=1) and J > |E| (m=2) in mpmath.iv
    c_iv = iv.mpf(best_c.a)
    b5_iv = iv.mpf(best_b5.b)
    lg_iv = iv.mpf(best_cfg[2])
    log10_m1_iv = (iv.ln(lg_iv) + (b5_iv + 2705) / c_iv) / iv.ln(10)
    log10_m2_iv = (iv.ln(lg_iv) + 2 * (b5_iv + 2705) / c_iv) / iv.ln(10)
    print('\n=== Part 3: New Certified High-Density Positivity Threshold (eps=1) ===')
    print(f'[bound] Old threshold (J > |E|): log10(L) >= 2.1000e+27')
    print(f'[bound] New threshold (J > 0)  : log10(L) >= {float(log10_m1_iv.b):.4e}')
    print(f'[bound] New threshold (J > |E|): log10(L) >= {float(log10_m2_iv.b):.4e}  (compressed by {2.1e27/float(log10_m2_iv.b):.2e}x in log10 L!)')


if __name__ == '__main__':
    main()
