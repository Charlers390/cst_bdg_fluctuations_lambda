"""Rigorous mpmath.iv (45-digit) upper bound on the k > M (M=48) chaos tail of K_bulk(L, eps).

Theorem [bound]:
For b = (-1, 9, -16, 8, 0, ...), forward differences satisfy b(n)=0 for n>=4 and for all k >= 3:
  |Delta^k b(0)| = (4/3)k^3 + 4k^2 + (11/3)k + 1,
  |Delta^k b(1)| = 4k^2 + 12k + 9,
  |Delta^k b(2)| = 16 + 8k,
  |Delta^k b(3)| = 8,
  |Delta^k b(n)| = 0 (n >= 4).
Hence |H0^(k)(t)| <= e^{-t} sum_{n=0}^3 (t^n / n!) |Delta^k b(n)|.

For any theta in (1/2, 1), since t_1 = L u_1 >= L v and t_2 = L u_2 >= L v:
  e^{-(t_1+t_2)} <= e^{-2*theta*L*v} * e^{-(1-theta)*t_1} * e^{-(1-theta)*t_2}.
Using sup_{t>=0} t^n e^{-(1-theta)t} / n! = (n / ((1-theta) e))^n / n!, we get
  e^{-(1-theta)t} sum_{n=0}^3 (t^n/n!) |Delta^k b(n)| <= D_k(theta),
an explicit cubic polynomial in k.

1. Uniform-in-L bound (all L > 0, all eps in (0, 1]):
   (eps L v)^k / k! * e^{-2 theta L v} <= (eps / (2 theta))^k * (k^k e^{-k} / k!) <= (eps / (2 theta))^k / sqrt(2 pi k).
   Integrating over the ordered-pair domain (mass <= 1/400) gives a finite, explicit,
   L-independent geometric tail bound for all k > M.

2. Finite-L bound (for L in the MC scan range L = 20..1000):
   Pulling out v^2 (with int v^2 = Z < Z_max) and bounding (eps L v)^{k-2} e^{-2 theta L v} / k!
   yields an even tighter bound when L is moderate.
"""
from fractions import Fraction
from math import comb, factorial
import mpmath as mp
from mpmath import iv

iv.dps = 45
C_INV = iv.mpf(705600)
# Rigorous upper bound Z_max from task1_k2_overlap.py: 1/1248647400 + 139/10405395000
Z_MAX_FRAC = Fraction(1, 1248647400) + Fraction(139, 10405395000)


def pt(val):
    f = Fraction(val)
    return iv.mpf(f.numerator) / f.denominator


def verify_delta_formulas(k_max=60):
    """Verify exact closed forms for |Delta^k b(n)| for n=0..3, k=3..k_max."""
    b = [-1, 9, -16, 8] + [0] * (k_max + 5)
    dif = [b]
    for _ in range(k_max):
        dif.append([y - x for x, y in zip(dif[-1], dif[-1][1:])])
    for k in range(3, k_max + 1):
        assert abs(dif[k][0]) == Fraction(4, 3) * k**3 + 4 * k**2 + Fraction(11, 3) * k + 1
        assert abs(dif[k][1]) == 4 * k**2 + 12 * k + 9
        assert abs(dif[k][2]) == 16 + 8 * k
        assert abs(dif[k][3]) == 8
        assert all(x == 0 for x in dif[k][4:])
    print(f'[exact] Verified |Delta^k b(n)| closed forms for all k=3..{k_max}.')


def D_k_iv(k, theta_iv):
    """Rigorous upper bound on sup_{t>=0} e^{-(1-theta)t} sum_{n=0}^3 (t^n/n!) |Delta^k b(n)|."""
    om = 1 - theta_iv
    e_iv = iv.exp(1)
    # sup_{t>=0} t^n e^{-om t} / n! = (n / (om * e))^n / n!
    c0 = pt(Fraction(4, 3) * k**3 + 4 * k**2 + Fraction(11, 3) * k + 1)
    c1 = pt(4 * k**2 + 12 * k + 9) * (1 / (om * e_iv))
    c2 = pt(16 + 8 * k) * ((2 / (om * e_iv)) ** 2 / 2)
    c3 = pt(8) * ((3 / (om * e_iv)) ** 3 / 6)
    return c0 + c1 + c2 + c3


def certify_uniform_tail(M=48, eps_frac=Fraction(1), theta_frac=Fraction(17, 20), K_split=150):
    """Rigorous mpmath.iv upper bound on Tail_{>M}(L, eps) / C valid for ALL L > 0."""
    eps_iv = pt(eps_frac)
    th_iv = pt(theta_frac)
    rho = eps_iv / (2 * th_iv)  # < 1 since theta > 1/2
    assert rho.b < 1

    # Sum k = M+1 .. K_split explicitly using Stirling upper bound k^k e^{-k}/k! < 1/sqrt(2 pi k)
    # Note: Stirling's theorem gives k! > sqrt(2 pi k) (k/e)^k for all k >= 1, so (k/e)^k/k! < 1/sqrt(2 pi k).
    s_head = iv.mpf(0)
    for k in range(M + 1, K_split + 1):
        dk = D_k_iv(k, th_iv)
        term = (rho ** k) * (dk * dk) / iv.sqrt(2 * iv.pi * k)
        s_head += term

    # Analytic geometric tail for k > K_split:
    # For k >= K_split + 1, D_k(theta) <= C_D * k^3 where C_D = D_{K_split+1}(theta) / (K_split+1)^3
    # (since all terms of D_k(theta)/k^3 are strictly decreasing in k!).
    k0 = K_split + 1
    C_D = D_k_iv(k0, th_iv) / (iv.mpf(k0) ** 3)
    # Sum_{k>=k0} rho^k k^6 / sqrt(2 pi k0):
    # Ratio of consecutive terms for k >= k0 is rho * ((k+1)/k)^6 <= rho * ((k0+1)/k0)^6 = q < 1.
    q = rho * (pt(Fraction(k0 + 1, k0)) ** 6)
    assert q.b < 1
    first_tail = (rho ** k0) * (C_D ** 2) * (iv.mpf(k0) ** 6) / iv.sqrt(2 * iv.pi * k0)
    s_tail = first_tail / (1 - q)

    # Ordered-pair domain mass <= 1/400 (in fact, mass with v > 0 is <= 1/400)
    total_over_C = (pt(Fraction(1, 400)) * C_INV) * (s_head + s_tail)
    return float(total_over_C.b)


def certify_finite_L_tail(L_int, M=48, eps_frac=Fraction(1), theta_frac=Fraction(17, 20), K_split=150):
    """Tighter finite-L mpmath.iv upper bound on Tail_{>M}(L, eps)/C using int v^2 = Z < Z_max."""
    L_iv = iv.mpf(L_int)
    eps_iv = pt(eps_frac)
    th_iv = pt(theta_frac)
    rho = eps_iv / (2 * th_iv)
    z_max_iv = pt(Z_MAX_FRAC)

    # For k >= M+1: (eps L v)^k / k! e^{-2 theta L v}
    #   = (eps L)^2 v^2 * (eps / (2 theta))^{k-2} * [(2 theta L v)^{k-2} e^{-2 theta L v} / k!]
    # For fixed v in [0, 1], max_{x in [0, 2*theta*L]} x^{k-2} e^{-x} is achieved at min(2*theta*L, k-2).
    x_max = 2 * th_iv * L_iv
    s_head = iv.mpf(0)
    for k in range(M + 1, K_split + 1):
        dk = D_k_iv(k, th_iv)
        x_star = iv.mpf(k - 2) if (k - 2) <= x_max.b else x_max
        peak = (x_star ** (k - 2)) * iv.exp(-x_star) / iv.factorial(k)
        s_head += (rho ** (k - 2)) * peak * (dk * dk)

    # Tail k > K_split: use x^{k-2} e^{-x} / k! <= ((k-2)/e)^{k-2} / k! < 1 / (k*(k-1)*sqrt(2 pi (k-2)))
    k0 = K_split + 1
    C_D = D_k_iv(k0, th_iv) / (iv.mpf(k0) ** 3)
    q = rho * (pt(Fraction(k0 + 1, k0)) ** 6)
    assert q.b < 1
    first_tail = (rho ** (k0 - 2)) * (C_D ** 2) * (iv.mpf(k0) ** 6) / (iv.mpf(k0) * (k0 - 1) * iv.sqrt(2 * iv.pi * (k0 - 2)))
    s_tail = first_tail / (1 - q)

    total_over_C = z_max_iv * C_INV * ((eps_iv * L_iv) ** 2) * (s_head + s_tail)
    return float(total_over_C.b)


def main():
    verify_delta_formulas(60)
    print('\n=== [bound] Uniform-in-L Chaos Tail Bound Tail_{>48}(L, eps)/C (valid for ALL L > 0) ===')
    for eps_f in (Fraction(1), Fraction(3, 4), Fraction(1, 2)):
        best = min(certify_uniform_tail(48, eps_f, Fraction(num, 20)) for num in range(13, 19))
        print(f'  eps = {float(eps_f):4.2f}: Tail_{{>48}}(L, eps)/C <= {best:.4e}  (ALL L > 0)')

    print('\n=== [bound] Finite-L Chaos Tail Bound Tail_{>48}(L, 1)/C (using Z < Z_max) ===')
    for L_int in (20, 30, 50, 100, 200, 500, 1000):
        best_f = min(certify_finite_L_tail(L_int, 48, Fraction(1), Fraction(num, 20)) for num in range(13, 19))
        best_u = min(certify_uniform_tail(48, Fraction(1), Fraction(num, 20)) for num in range(13, 19))
        print(f'  L = {L_int:4d} (eps=1): Tail_{{>48}}/C <= {min(best_f, best_u):.4e}')


if __name__ == '__main__':
    main()
