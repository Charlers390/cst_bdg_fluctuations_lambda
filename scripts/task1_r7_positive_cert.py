"""R7: Rigorous mpmath.iv (45-digit) finite-L enclosures at eps=1 for K_bulk lower bound and nested shift class.

Uses centered-form (1st-order Taylor) interval arithmetic in mpmath.iv:
- K_bulk(L, 1)/C lower bound via 1D Cauchy-Schwarz for k=1..4 (zero chaos tail).
- K_{(2,0)+(0,2)}^shift(L, 1)/C collapses analytically from 2D to an exact 1D integral
  using the exact rational moments M(0..3) of P_{diamond,4}(xi) (zero chaos tail at eps=1).
- Endpoint truncation near s=0, 1st-order Taylor quadrature error, and 45-digit rounding
  are all controlled rigorously in mpmath.iv.
"""
from fractions import Fraction
from math import comb, factorial
import mpmath as mp
from mpmath import iv

iv.dps = 45
C_INV = iv.mpf(705600)
# Exact moments M(n) = int_0^1 P_{diamond,4}(u) u^n du for n=0..3
M_EXACT = [Fraction(1, 20), Fraction(1, 2100), Fraction(1, 35280), Fraction(1, 277200)]


def pt(val):
    f = Fraction(val)
    return iv.mpf(f.numerator) / f.denominator


def span(a, b):
    return iv.mpf([a.a, b.b])


def p2s_and_deriv_iv(s_iv):
    """Rigorous enclosure of (p2s(s), p2s'(s)) on s_iv subset (0, 1]."""
    ln_s = iv.ln(s_iv)
    s2 = s_iv * s_iv
    s3 = s2 * s_iv
    s4 = s2 * s2
    val = 1 + 28 * s_iv + 12 * s_iv * ln_s + 36 * s2 * ln_s - 28 * s3 + 12 * s3 * ln_s - s4
    val = iv.mpf([max(val.a, mp.mpf(0)), min(val.b, mp.mpf(1))])
    dval = 40 + 12 * ln_s + 36 * s_iv + 72 * s_iv * ln_s - 72 * s2 + 36 * s2 * ln_s - 4 * s3
    return val, dval


def H0_deriv_polys(max_k=6):
    polys = [[Fraction(-1), Fraction(9), Fraction(-8), Fraction(4, 3)]]
    for _ in range(max_k + 1):
        prev = polys[-1]
        nxt = [(prev[i + 1] * (i + 1) if i + 1 < len(prev) else Fraction(0)) - prev[i]
               for i in range(len(prev))]
        polys.append(nxt)
    return [[pt(c) for c in p] for p in polys]


def eval_poly_iv(coeffs, t_iv):
    res = coeffs[-1]
    for c in reversed(coeffs[:-1]):
        res = res * t_iv + c
    return res


def nested_shift_1d_poly():
    """Exact rational coefficients of Q_nest(t) = int_0^1 P_{diamond,4}(xi) [e^t F_{(2,0)}^shift(t(1-xi), t*xi)] dxi."""
    b = [Fraction(-1), Fraction(9), Fraction(-16), Fraction(8)]
    q_coeffs = [Fraction(0)] * 4
    for r in range(4):
        for p in range(4 - r):
            deg = r + p
            # int_0^1 P(xi) xi^r (1-xi)^p dxi = sum_{j=0}^p C(p,j)(-1)^j M(r+j)
            mom = sum(comb(p, j) * ((-1) ** j) * M_EXACT[r + j] for j in range(p + 1))
            b_shift = b[2 + r + p] if (2 + r + p) < 4 else Fraction(0)
            b_base = b[r + p]
            q_coeffs[deg] += (b[r] * (b_shift - b_base) * mom) / Fraction(factorial(r) * factorial(p))
    # Derivative of Q_nest(t)*e^{-t} is (Q_nest'(t) - Q_nest(t))*e^{-t}
    dq_coeffs = [(q_coeffs[i + 1] * (i + 1) if i + 1 < 4 else Fraction(0)) - q_coeffs[i] for i in range(4)]
    return [pt(c) for c in q_coeffs], [pt(c) for c in dq_coeffs], q_coeffs


def certify_1d_weighted_exp_poly(L_int, s_power, coeffs, dcoeffs, n_cells=1000, delta_frac=Fraction(1, 10000)):
    """Rigorous mpmath.iv enclosure of int_0^1 p2s(s) * s^{s_power} * P(L s^2) * exp(-L s^2) ds."""
    L_iv = iv.mpf(L_int)
    delta_iv = pt(delta_frac)
    t_head = iv.mpf([0, (L_iv * delta_iv * delta_iv).b])
    h_head = eval_poly_iv(coeffs, t_head) * iv.exp(-t_head)
    head_abs_ub = max(abs(h_head.a), abs(h_head.b))
    trunc_ub = (delta_iv ** (s_power + 1) / (s_power + 1)) * head_abs_ub
    I_iv = iv.mpf([-trunc_ub.b, trunc_ub.b])

    one_m_d = pt(1 - delta_frac)
    for idx in range(n_cells):
        ua = pt(Fraction(idx, n_cells))
        ub = pt(Fraction(idx + 1, n_cells))
        sa = delta_iv + one_m_d * (ua * ua)
        sb = delta_iv + one_m_d * (ub * ub)
        s_iv = span(sa, sb)
        sm = (sa + sb) / 2
        hs = sb - sa
        rad = hs / 2

        pm, _ = p2s_and_deriv_iv(sm)
        tm = L_iv * (sm * sm)
        fm = pm * (sm ** s_power) * eval_poly_iv(coeffs, tm) * iv.exp(-tm)

        p_b, dp_b = p2s_and_deriv_iv(s_iv)
        t_b = L_iv * (s_iv * s_iv)
        et_b = iv.exp(-t_b)
        hb = eval_poly_iv(coeffs, t_b) * et_b
        dhb = eval_poly_iv(dcoeffs, t_b) * et_b
        sp_b = s_iv ** s_power
        spm1_b = s_iv ** (s_power - 1)
        df_b = (dp_b * sp_b + p_b * s_power * spm1_b) * hb + p_b * sp_b * (2 * L_iv * s_iv) * dhb
        err_rad = max(abs(df_b.a), abs(df_b.b)) * rad
        I_iv += hs * (fm + iv.mpf([-err_rad, err_rad]))
    return I_iv


def certify_bulk_cs_lower(L_int, max_k=4, n_cells=1000):
    L_iv = iv.mpf(L_int)
    polys = H0_deriv_polys(max_k + 1)
    total_lb = iv.mpf(0)
    per_k = {}
    for k in range(1, max_k + 1):
        I_iv = certify_1d_weighted_exp_poly(L_int, 2 * k, polys[k], polys[k + 1], n_cells=n_cells)
        if I_iv.a > 0:
            sq_lb = iv.mpf(I_iv.a) ** 2
        elif I_iv.b < 0:
            sq_lb = iv.mpf(I_iv.b) ** 2
        else:
            sq_lb = iv.mpf(0)
        contrib_lb = (L_iv ** k / factorial(k)) * sq_lb * C_INV
        per_k[k] = (float(I_iv.a), float(I_iv.b), float(contrib_lb.a))
        total_lb += iv.mpf(contrib_lb.a)
    return float(total_lb.a), per_k


def certify_nested_shift_exact_1d(L_int, n_cells=1000):
    q_iv, dq_iv, _ = nested_shift_1d_poly()
    I_iv = certify_1d_weighted_exp_poly(L_int, 4, q_iv, dq_iv, n_cells=n_cells)
    res = 2 * C_INV * I_iv
    return float(res.a), float(res.b)


def main():
    _, _, q_rat = nested_shift_1d_poly()
    print('Exact rational Q_nest(t) coefficients (t^0..t^3):', q_rat)
    print('=== R7: Rigorous mpmath.iv (45-digit, centered-form) Finite-L Enclosures at eps=1 ===')
    for L_int in (30, 50, 100):
        b_lb, per_k = certify_bulk_cs_lower(L_int, max_k=4, n_cells=1000)
        n_lo, n_hi = certify_nested_shift_exact_1d(L_int, n_cells=1000)
        print(f'\nL = {L_int}:')
        print(f'  [bound] K_bulk(L, 1)/C >= {b_lb:.6f}  (1D Cauchy-Schwarz k=1..4, zero chaos tail)')
        for k, (ia, ib, cb) in per_k.items():
            print(f'    k={k}: I_k in [{ia:+.8e}, {ib:+.8e}], contrib_LB = {cb:.6f}')
        print(f'  [bound] K_(2,0)+(0,2)^shift(L, 1)/C in [{n_lo:+.6f}, {n_hi:+.6f}]  (exact 1D collapse, zero chaos tail)')
        print(f'  [bound] Combined (K_bulk + nested_shift)/C >= {b_lb + n_lo:+.6f}')
    print('\n[open] Full K(L, 1) > 0 at finite L remains open: non-nested (1,0)+(0,1) shift requires')
    print('       preserving ~10x internal sign cancellation across a 7+D non-factorized domain.')


if __name__ == '__main__':
    main()
