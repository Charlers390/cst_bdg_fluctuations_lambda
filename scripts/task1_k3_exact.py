"""Assemble K0..K3, 4th-order one-sided Taylor remainder, and rational uniform L* certificate."""
import argparse
import csv
from functools import lru_cache
from math import comb
from pathlib import Path
import sympy as s

import task1_k2_geometry as geom
from task1_k2_geometry import chain, class_moment, full_overlap
from task1_k2_overlap import Z, one_cap_squared, two_caps_bounds
from task1_k2_exact import at_tip, bernstein, upper_poly
from task1_round4_weighted_moments import M

# Exact O(1) identical-label specialization for high-degree single-vector tensor contractions.
_ORIG_TENSOR = geom.tensor


@lru_cache(None)
def _fast_tensor(lo, hi, i, labels):
    if labels and len(set(labels)) == 1:
        q = labels[0]
        n = len(labels)
        dp = geom.dot(lo, hi, q)
        dq = geom.d(lo, q)
        dh = geom.d(lo, hi)
        return sum(geom.angular(i, n, k) * dh**(i + k) * dp**(n - 2 * k) * dq**k
                   for k in range(n // 2 + 1))
    return _ORIG_TENSOR(lo, hi, i, labels)


geom.tensor = _fast_tensor

E, L = s.symbols('e L')
W00, W10, W01, Y00, Y10 = s.symbols('W00 W10 W01 Y00 Y10')
C = s.Rational(1, 705600)
CLASSES = [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2), (1, 1)]
NAMES3 = {
    'U111': (3, 0, 0), 'U112': (2, 1, 0), 'U122': (1, 2, 0), 'U222': (0, 3, 0),
    'VU11': (2, 0, 1), 'VU12': (1, 1, 1), 'VU22': (0, 2, 1),
    'VVU1': (1, 0, 2), 'VVU2': (0, 1, 2), 'VVV': (0, 0, 3),
}


def forward_diffs(order=7):
    b = [-1, 9, -16, 8] + [0] * (order + 8)
    dif = [b]
    for _ in range(order):
        dif.append([y - x for x, y in zip(dif[-1], dif[-1][1:])])
    return dif


def H_derivs_at_zero(max_order=3):
    dif = forward_diffs(max_order + 3)
    return [[s.expand(sum(comb(m, r) * E**r * dif[j + r][0] for r in range(m + 1)))
             for m in range(3)] for j in range(max_order + 1)]


def exact_chain_moments(i, j, k):
    n20 = s.Rational(M(j + k)) * s.Rational(M(i + j + k + 2))
    n02 = s.Rational(M(i + k)) * s.Rational(M(i + j + k + 2))
    abcd = (('a', 'b', 2 * i), ('c', 'd', 2 * j))
    cr = chain('acbd', abcd + (('c', 'b', 2 * k),)) + chain('cadb', abcd + (('a', 'd', 2 * k),))
    return {(2, 0): n20, (0, 2): n02, (1, 1): cr}


@lru_cache(None)
def cm(i, j, k=0):
    return class_moment(i, j, k, 0, Z)


def all_moments():
    one = one_cap_squared() + 2 * at_tip(4, 2)
    tim = 2 * at_tip(4, 6) * at_tip(4, 0)
    rows = {}
    for deg in range(4):
        for i in range(deg + 1):
            for j in range(deg - i + 1):
                k = deg - i - j
                if k <= 1:
                    rows[i, j, k] = cm(i, j, k)
                elif (i, j, k) == (0, 0, 2):
                    rows[0, 0, 2] = class_moment(0, 0, 2, one, Z)
                elif (i, j, k) == (1, 0, 2):
                    rows[1, 0, 2] = {(0, 0): W00, (1, 0): W10, (0, 1): W01, **exact_chain_moments(1, 0, 2)}
                elif (i, j, k) == (0, 1, 2):
                    rows[0, 1, 2] = {(0, 0): W00, (1, 0): W01, (0, 1): W10, **exact_chain_moments(0, 1, 2)}
                elif (i, j, k) == (0, 0, 3):
                    rows[0, 0, 3] = {(0, 0): Y00, (1, 0): Y10, (0, 1): Y10, **exact_chain_moments(0, 0, 3)}
    return rows, tim


def general_coefficient(order, rows, H0):
    """Exact coefficient of L^order in K(L, e) / C using the chaos representation."""
    total = s.S.Zero
    for (m1, m2) in CLASSES:
        for k in range(order + 1):
            for i in range(order - k + 1):
                j = order - k - i
                weight = s.Rational(1, s.factorial(i) * s.factorial(j) * s.factorial(k))
                term = H0[i + k][m1] * H0[j + k][m2]
                if k == 0:
                    term -= H0[i][0] * H0[j][0]
                total += weight * E**k * term * rows[i, j, k][m1, m2]
    return s.expand(total / C)


def bulk_derivative(n, *, absolute):
    """Bound integral v * int_0^1 B_theta^n Delta_1 Delta_2(b x b) dtheta, keeping all theta-mixed terms."""
    dif = forward_diffs(n + 2)
    result = s.S.Zero
    for h in range(n + 1):
        for i in range(n - h + 1):
            j = n - h - i
            products = [x * y for x in dif[i + h + 1] for y in dif[j + h + 1]]
            maximum = max(map(abs, products)) if absolute else max(products)
            assert maximum >= 0
            p, q = i, j
            for _ in range(h):
                if p <= q:
                    p += 1
                else:
                    q += 1
            factor = s.Rational(comb(n, h) * comb(n - h, i), h + 1)
            result += factor * E**h * maximum * full_overlap(p, q)
    return s.expand(result)


def upper_remainder_order4():
    """One-sided 4th-order remainder R_4/(C*e) <= A4*L^4 + B5*L^5."""
    dif = forward_diffs(5)
    q0, q1 = s.S.Zero, s.S.Zero
    for i in range(5):
        j = 4 - i
        m4 = cm(i, j, 0)
        m5_u = cm(i + 1, j, 0)
        m5_w = cm(i, j + 1, 0)
        for (a, h), mass in m4.items():
            if a + h == 0:
                continue

            def increment(x, y, full):
                def product(x_, y_):
                    return dif[i][x_] * dif[j][y_]
                if full:
                    return product(x + a, y + h) - product(x, y)
                return a * (product(x + 1, y) - product(x, y)) + h * (product(x, y + 1) - product(x, y))

            for full, weight in [(False, 1 - E), (True, E)]:
                sup = max(increment(x, y, full) for x in range(5) for y in range(5))
                empty = max(increment(l, 0, full) for l in range(j + 1))
                q0 += weight * comb(4, i) * mass * empty
                q1 += weight * comb(4, i) * (sup - empty) * (m5_u[a, h] + m5_w[a, h])
    bulk3 = bulk_derivative(3, absolute=False)
    return s.expand(q0 / (24 * C) + bulk3 / (6 * C)), s.expand(q1 / (120 * C))


def fourth_derivative_bound(quartic, quintic):
    # (t psi)'''' = 4 psi''' + t psi''''; Taylor remainder for t psi itself only needs psi'''.
    return s.expand(24 * quartic + L * (120 * quintic + bulk_derivative(4, absolute=False) / C))


def k3_upper_poly(k3_expr, rows):
    """Rigorous rational upper bound on K3(e)/C for all e in (0, 1]."""
    # Exact coefficients of unknowns verified symbolically:
    assert s.factor(k3_expr.coeff(W00)) == -2074464000 * E**2
    assert s.factor(k3_expr.coeff(Y00)) == 829785600 * E**3
    assert s.factor(k3_expr.coeff(W10)) == 74088000 * E**2 * (55 * E - 28)
    assert s.factor(k3_expr.coeff(Y10)) == -59270400 * E**3 * (55 * E - 28)
    assert s.factor(k3_expr.coeff(W01)) == 414892800 * E**2 * (12 * E - 5)

    # 1. (0,0) pair: since 0 <= v <= u1 => 0 <= Y00 <= W00, and for e in [0,1]:
    #    -2074464000 e^2 W00 + 829785600 e^3 Y00 <= -(2074464000 e^2 - 829785600 e^3) W00_lo <= 0.
    #    Cauchy-Schwarz: W00 >= (VU1_00)^2 / U1_00.
    w00_lo = rows[1, 0, 1][0, 0]**2 / rows[1, 0, 0][0, 0]
    pair00_up = -(2074464000 * E**2 - 829785600 * E**3) * w00_lo

    # 2. (1,0) W10 & Y10: 14817600 e^2 (55e - 28) (5 W10 - 4 e Y10).
    #    Since 0 <= Y10 <= W10 and 0 <= e <= 1, 5 W10 - 4 e Y10 in [W10, 5 W10].
    #    On e in [0, 28/55], 55e - 28 <= 0 => product <= 0.
    #    On e in [28/55, 1], 0 <= 55e - 28 <= 27e => product <= 14817600 * 27 * 5 * e^3 * W10_hi.
    #    Upper bound on W10 = int_{(1,0)} v^2 u1 <= int_{(1,0)} v u1 u2 = VU12[1,0] (since v <= u2).
    w10_hi = rows[1, 1, 1][1, 0]
    pair10_up = 2000376000 * E**3 * w10_hi

    # 3. (0,1) W01: 414892800 e^2 (12e - 5) W01 <= 414892800 * 7 * e^3 * W01_hi for all e in [0,1].
    #    Upper bound on W01 = int_{(0,1)} v^2 u1 = int_{(1,0)} v^2 u2 <= int_{(1,0)} v u2^2 = VU22[1,0].
    w01_hi = rows[0, 2, 1][1, 0]
    term01_up = 2904249600 * E**3 * w01_hi

    known = k3_expr.subs({W00: 0, W10: 0, W01: 0, Y00: 0, Y10: 0})
    return s.expand(known + pair00_up + pair10_up + term01_up), (w00_lo, w10_hi, w01_hi)


def certificate(ans, tim, rows):
    k2_up = upper_poly(ans[:3], tim)
    k3_up, bounds = k3_upper_poly(ans[3], rows)
    a4, b5 = upper_remainder_order4()
    print('W00_lo (Cauchy-Schwarz) =', bounds[0], float(bounds[0]))
    print('W10_hi (VU12_10)        =', bounds[1], float(bounds[1]))
    print('W01_hi (VU22_10)        =', bounds[2], float(bounds[2]))
    print('K3_up/C =', k3_up)
    print('one-sided quartic A4    =', a4)
    print('one-sided quintic B5    =', b5)
    print("K''''/(e*C) upper       =", s.collect(fourth_derivative_bound(a4, b5), L))

    upper = s.expand(s.cancel((ans[0] + ans[1] * L + k2_up * L**2 + k3_up * L**3) / E) + a4 * L**4 + b5 * L**5)
    endpoint = s.Poly(upper.subs(E, 1), L)
    roots = [r for r, _ in endpoint.intervals(eps=s.Rational(1, 10**12)) if r[0] > 0]
    assert len(roots) == 1
    lo, hi = roots[0]
    limit = s.floor(lo * 10**9) / 10**9
    for var in (E, L):
        minimum = min(bernstein(s.diff(upper, var).subs(L, hi * L), E, L))
        print('Bernstein minimum', var, '>', s.floor(minimum), f'({float(minimum):.4f})')
        assert minimum > 0
    assert endpoint.eval(limit) < 0
    print('U4(1, 2.5) =', float(endpoint.eval(s.Rational(5, 2))))
    print('endpoint root interval:', lo, hi)
    print('closed certified L*:', limit, float(limit))
    return lo, hi, limit, a4, b5


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--write-csv', action='store_true')
    args = p.parse_args()
    H0 = H_derivs_at_zero(3)
    rows, tim = all_moments()
    ans = [general_coefficient(order, rows, H0) for order in range(4)]

    # Verify K0, K1, K2 match task1_k2_exact identically
    assert ans[0] == -800 * E + 270 * E**2
    assert s.expand(165 * ans[1]) == 43084 * E - 14868 * E**2 + 826 * E**3
    k2_expected = (-s.Rational(447118, 7865) * E
                   + (s.Rational(2979473, 141570) + 432180000 * Z) * E**2
                   + (s.Rational(2599808036, 23595) - s.Rational(17561600, 1573) * s.pi**2) * E**3
                   + s.Rational(329, 1815) * E**4)
    assert s.simplify(ans[2] - k2_expected) == 0
    print('K0, K1, K2 verified identically against task1_k2_exact!')
    print('K3/C (exact rational + 5 symbols) =', ans[3])
    certificate(ans, tim, rows)

    if args.write_csv:
        data = Path(__file__).resolve().parents[1] / 'data'
        out_path = data / 'task1_k3_moments.csv'
        with out_path.open('w', newline='', encoding='utf-8') as f:
            writer = csv.writer(f)
            writer.writerow(['m1', 'm2', 'moment', 'exact', 'value'])
            for case in CLASSES:
                for name, key in NAMES3.items():
                    val = rows[key][case]
                    num = '' if val.free_symbols else str(val.evalf(16))
                    writer.writerow([*case, name, val, num])
        print('Wrote', out_path)


if __name__ == '__main__':
    main()
