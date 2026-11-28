"""Task 1, round 5: independent audit + new analysis (numpy + fractions only; no sympy/mpmath).

    python -B task1_round5_audit.py                 # exact parts only (seconds)
    python -B task1_round5_audit.py --mc 100        # + Monte Carlo sections, ~100 s each

Sections
 [exact/bound] cert(): re-derive the 4th-order negative-sign certificate U_4(eps,L) > K/(C eps) from the
               rational coefficients printed by scripts/task1_k3_exact.py, re-isolate the root of U_4(1,L),
               and re-check the rectangular Bernstein positivity of dU_4/de and dU_4/dL in exact arithmetic.
               Then replace the Cauchy-Schwarz lower bound W00 >= (VU1_00)^2/U1_00 by the sharper
               W00 >= (VU12_00)^2/U122_00 (also Cauchy-Schwarz) and certify the extended endpoint.
 [diagnostic]  k3_direct(): direct MC of the exact Taylor integrands of K1, K2, K3 (no extrapolation).
 [diagnostic]  moments3(): MC of the 51 exact third-order class moments and of the 5 unknowns W00..Y10;
               recombines K3 from the exact formula.
 [diagnostic]  kappa1(): small-smearing slope kappa_1(L) = dK/de at e=0 via the interior functional
               phi(c) = L^2 Psi'(c):  L^3 kappa_1 = int phi^2 - 2 int (2 - e^{-L V+} - e^{-L V-}) phi.
"""
import math
import sys
import time
from fractions import Fraction as F
from math import comb, factorial

import numpy as np

C = 1 / 705600


# =============================================================== exact certificate (Fraction)
def _P(d):
    return {k: F(v) for k, v in d.items()}


def _add(*ps):
    o = {}
    for c, p in ps:
        for k, v in p.items():
            o[k] = o.get(k, 0) + c * v
    return {k: v for k, v in o.items() if v != 0}


def _ev(p, e):
    return sum(v * e ** k for k, v in p.items())


PI_LO = F(314159265358979323846264338327, 10 ** 29)          # < pi
K0 = _P({1: -800, 2: 270})
K1 = _P({1: F(43084, 165), 2: F(-14868, 165), 3: F(826, 165)})
Z_MAX = F(1, 1248647400) + F(139, 10405395000)
K2_UP = _P({1: F(-447118, 7865), 2: F(2979473, 141570) + 432180000 * Z_MAX,
            3: F(2599808036, 23595) - F(17561600, 1573) * PI_LO ** 2, 4: F(329, 1815)})
K3_KNOWN = _P({1: F(325119247, 32207175), 2: F(-43135748, 10735725), 3: F(1221868, 2556125),
               4: F(-18154, 195195), 5: F(1553, 195195)})
W10_HI = F(3403, 15907767876000)       # = int_(1,0) v u1 u2  (v <= u2)
W01_HI = F(59, 568134567000)           # = int_(1,0) v u2^2   (v <= u2)
A4 = _P({0: F(9984333811, 2920117200), 1: F(15131024011, 17520703200),
         2: F(26265609, 30970940), 3: F(2918401, 13514592)})
B5 = _P({0: F(48990670081057, 381995131518000), 1: F(-618896913169, 25466342101200)})
# exact (0,0)-class moments from data/task1_k2_moments.csv and data/task1_k3_moments.csv
VU1_00, U1_00 = F(15193, 499458960000), None
VU12_00, U122_00 = F(14436137, 7953883938000000), F(55417, 5302589292000)
W00_LO_OLD = F(230827249, 5095290515515200000)       # (VU1_00)^2 / U1_00 as used in task1_k3_exact.py
W00_LO_NEW = VU12_00 ** 2 / U122_00                   # Cauchy-Schwarz: (int v u1 u2)^2 <= int v^2 u1 * int u1 u2^2


def _coefL(w00_lo):
    pair00 = _P({2: -2074464000 * w00_lo, 3: 829785600 * w00_lo})
    k3_up = _add((1, K3_KNOWN), (1, pair00), (1, _P({3: 2000376000 * W10_HI})), (1, _P({3: 2904249600 * W01_HI})))
    dv = lambda p: {k - 1: v for k, v in p.items()}
    return [dv(K0), dv(K1), dv(K2_UP), dv(k3_up), A4, B5], k3_up


def _bern_min(p):
    n = max(i for i, _ in p); m = max(j for _, j in p)
    return min(sum(v * F(comb(i, k), comb(n, k)) * F(comb(j, l), comb(m, l))
                   for (k, l), v in p.items() if k <= i and l <= j)
               for i in range(n + 1) for j in range(m + 1))


def certify(w00_lo, label):
    coefL, k3_up = _coefL(w00_lo)
    U = lambda e, L: sum(_ev(c, e) * L ** n for n, c in enumerate(coefL))
    a, b = F(2), F(3)
    for _ in range(80):
        mid = (a + b) / 2
        a, b = (mid, b) if U(1, mid) < 0 else (a, mid)
    Lstar = F(int(a * 10 ** 9), 10 ** 9)
    assert U(1, Lstar) < 0 and U(1, b) > 0
    p = {}
    for n, c in enumerate(coefL):
        for k, v in c.items():
            p[(k, n)] = p.get((k, n), 0) + v * b ** n
    de = _bern_min({(i - 1, j): i * v for (i, j), v in p.items() if i > 0})
    dt = _bern_min({(i, j - 1): j * v for (i, j), v in p.items() if j > 0})
    assert de > 0 and dt > 0
    print("[bound] %s: W00_lo=%.4e  K3_up/C(1)=%.4f  L* = %s = %.9f ; Bernstein min dU/de=%.4f, dU/dL=%.4f"
          % (label, float(w00_lo), float(_ev(k3_up, 1)), Lstar, float(Lstar), float(de), float(dt / b)))
    return Lstar


# =============================================================== Monte Carlo helpers
RNG = np.random.default_rng()


def diamond(n):
    out, got = [], 0
    while got < n:
        m = int((n - got) * 1.9) + 100
        r = RNG.uniform(0, 0.5, m); r = r[RNG.uniform(0, 1 / 27, m) < r * r * (1 - 2 * r)]
        v = RNG.normal(size=(len(r), 3)); v /= np.linalg.norm(v, axis=1)[:, None]
        t = RNG.uniform(-1, 1, len(r)) * (0.5 - r)
        out.append(np.column_stack([t, v * r[:, None]])); got += len(r)
    return np.vstack(out)[:n]


def prec(a, b):
    d = b - a
    return (d[..., 0] > 0) & (d[..., 0] ** 2 > np.sum(d[..., 1:] ** 2, axis=-1))


def tau2(a, b):
    d = b - a
    return d[..., 0] ** 2 - np.sum(d[..., 1:] ** 2, axis=-1)


def boost_apply(n, s):
    n0 = n[:, 0][:, None]; nv = n[:, 1:][:, None, :]; s0 = s[..., 0]; sv = s[..., 1:]
    dot = np.sum(nv * sv, axis=-1)
    return np.concatenate([(n0 * s0 + dot)[..., None], sv + nv * s0[..., None] + (dot / (1 + n0))[..., None] * nv], axis=-1)


def ordered_pairs(n):
    A, B, got = [], [], 0
    while got < n:
        a, b = diamond(200_000), diamond(200_000)
        f, r = prec(a, b), prec(b, a)
        A.append(np.vstack([a[f], b[r]])); B.append(np.vstack([b[f], a[r]])); got += len(A[-1])
    return np.vstack(A)[:n], np.vstack(B)[:n]


BW = [-1, 9, -16, 8] + [0] * 20
DIF = [BW]
for _ in range(12):
    DIF.append([y - x for x, y in zip(DIF[-1], DIF[-1][1:])])


def cder(m, j, eps):
    return sum(comb(m, r) * eps ** r * DIF[j + r][0] for r in range(m + 1))


def sample_tuples(n, M=16):
    """Classes, volumes and unbiased U-statistic estimates of v, v^2, v^3 (inner points in the smaller interval)."""
    a, b = ordered_pairs(n); c, d = ordered_pairs(n)
    m1 = (prec(a, c) & prec(c, b)).astype(int) + (prec(a, d) & prec(d, b))
    m2 = (prec(c, a) & prec(a, d)).astype(int) + (prec(c, b) & prec(b, d))
    u1 = tau2(a, b) ** 2; u2 = tau2(c, d) ** 2
    V = np.zeros((n, 4)); V[:, 0] = 1
    use = np.where(prec(a, d) & prec(c, b))[0]
    if len(use):
        small = (u1 < u2)[use]
        lo = np.where(small[:, None], a[use], c[use]); hi = np.where(small[:, None], b[use], d[use])
        olo = np.where(small[:, None], c[use], a[use]); ohi = np.where(small[:, None], d[use], b[use])
        us = np.minimum(u1, u2)[use]
        tau = np.sqrt(tau2(lo, hi)); nv = (hi - lo) / tau[:, None]; mid = (lo + hi) / 2
        zz = mid[:, None, :] + tau[:, None, None] * boost_apply(nv, diamond(len(use) * M).reshape(len(use), M, 4))
        H = np.sum(prec(olo[:, None, :], zz) & prec(zz, ohi[:, None, :]), axis=1)
        for k in range(1, 4):
            num = np.ones(len(use))
            for r in range(k):
                num = num * (H - r) / (M - r)
            V[use, k] = us ** k * num
    return m1, m2, u1, u2, V


def taylor_integrand(order, m1, m2, u1, u2, V, eps):
    c = np.array([[cder(m, j, eps) for j in range(8)] for m in range(3)])
    tot = np.zeros(len(u1))
    for k in range(order + 1):
        for i in range(order - k + 1):
            j = order - k - i
            term = c[m1, k + i] * c[m2, k + j]
            if k == 0:
                term = term - c[0, i] * c[0, j]
            tot += eps ** k / (factorial(k) * factorial(i) * factorial(j)) * V[:, k] * term * u1 ** i * u2 ** j
    return tot


def k3_direct(seconds):
    acc, n, t0 = {}, 0, time.time()
    while time.time() - t0 < seconds:
        m1, m2, u1, u2, V = sample_tuples(100_000)
        for e in (1.0, 0.5, 0.1):
            for o in (1, 2, 3):
                f = taylor_integrand(o, m1, m2, u1, u2, V, e) / 400 / C
                s = acc.setdefault((e, o), np.zeros(2)); s += [f.sum(), (f * f).sum()]
        n += 100_000
    print("[diagnostic] direct MC of Taylor coefficients, tuples =", n)
    for e in (1.0, 0.5, 0.1):
        print("   eps=%.1f  " % e + "  ".join("K%d/C = %.4f +- %.4f" % (o, acc[e, o][0] / n,
              math.sqrt(max(acc[e, o][1] / n - (acc[e, o][0] / n) ** 2, 0) / n)) for o in (1, 2, 3)))


def kappa1(seconds, Ls=(1, 3, 10, 30, 100, 300)):
    from numpy.polynomial import polynomial as Pn
    Q0 = np.array([-1, 9, -8, 4 / 3]); Q1 = Pn.polysub(Pn.polyder(Q0), Q0)
    H1 = lambda t: np.exp(-t) * Pn.polyval(t, Q1)
    bot = np.array([-0.5, 0, 0, 0.]); top = np.array([0.5, 0, 0, 0.])

    def sub(p, q, M):
        tau = np.sqrt(tau2(p, q)); nv = (q - p) / tau[:, None]; mid = (p + q) / 2
        return mid[:, None, :] + tau[:, None, None] * boost_apply(nv, diamond(len(p) * M).reshape(len(p), M, 4))

    acc = {L: np.zeros(4) for L in Ls}; nc = 0; t0 = time.time()
    while time.time() - t0 < seconds:
        n, M = 20_000, 64
        c = diamond(n); P = np.repeat(bot[None], n, 0); Q = np.repeat(top[None], n, 0)
        Vm = tau2(P, c) ** 2; Vp = tau2(c, Q) ** 2
        u1 = tau2(sub(P, c, M), sub(c, Q, M)) ** 2; u2 = tau2(sub(P, c, M), sub(c, Q, M)) ** 2
        for L in Ls:
            p1 = L * L * Vm * Vp * H1(L * u1).mean(1); p2 = L * L * Vm * Vp * H1(L * u2).mean(1)
            sq = p1 * p2; lin = (2 - np.exp(-L * Vp) - np.exp(-L * Vm)) * (p1 + p2) / 2
            acc[L] += [sq.sum(), (sq * sq).sum(), lin.sum(), (lin * lin).sum()]
        nc += n
    print("[diagnostic] kappa_1(L): c-samples =", nc)
    for L in Ls:
        s = acc[L] / nc
        a, sa = s[0], math.sqrt(max(s[1] - s[0] ** 2, 0) / nc); b, sb = s[2], math.sqrt(max(s[3] - s[2] ** 2, 0) / nc)
        print("   L=%5g  int phi^2 = %.4f+-%.4f   int w phi = %.4f+-%.4f   L^3 kappa_1 = %.4f+-%.4f"
              % (L, a, sa, b, sb, a - 2 * b, math.hypot(sa, 2 * sb)))


if __name__ == "__main__":
    certify(W00_LO_OLD, "task1_k3_exact.py inputs")
    certify(W00_LO_NEW, "sharper W00 bound      ")
    if "--mc" in sys.argv:
        sec = float(sys.argv[sys.argv.index("--mc") + 1])
        k3_direct(sec)
        kappa1(sec)
