"""Round 15 checks for docs/task_pure_math_derivations_results.md (Tasks M1-M4).

Dependencies: numpy only (fractions from the standard library). If sympy is importable,
Part 0b additionally re-derives the Mellin identity symbolically. Runtime ~3 min.

Parts
  0. [Exact Identity] Mellin proof of the BDG one-point sum rule  X int p4(xi) H0(X xi) dxi = -(1-e^{-X})
     (exact rational-function identity  -s M(s+1) Pi(s) == 1), plus numerical spot checks.
  1. [Exact Identity] closed form of G(L) = int_M e^{-L V_+} dc and of the mean m(L) = int_M phi dc
     (Margulis-Russo), compared with direct quadrature of L^2 I_main(L).
  2. [Exact Identity] ||w||^2 = 4 - 8 G(L) + 2 G(2L) + 2 Q(L); Cauchy-Schwarz threshold X*(L).
  3. [diagnostic] direct Poisson simulation of E[D_c F] versus phi(c) - w(c).
  4. [diagnostic] pointwise scan of r(c) = phi(c)/w(c) (sandwich 0 <= phi <= 2w).
  5. [diagnostic] split-sample MC of int phi^2, int w phi, L^3 kappa_1.
"""
from fractions import Fraction as Fr
import math
import time

import numpy as np

EULER = 0.57721566490153286061
rng = np.random.default_rng(20261127)

# ----------------------------------------------------------------------------- kernels
def H0(t):          # report convention b = (-1, 9, -16, 8)
    return -np.exp(-t) * (1 - 9 * t + 8 * t ** 2 - 4 * t ** 3 / 3)


def H0p(t):         # H0'(t) = H_1(t) - H_0(t)
    return np.exp(-t) * (10 - 25 * t + 12 * t ** 2 - 4 * t ** 3 / 3)


def p4(x):          # density of V_+(c)/vol(M) for c uniform in M
    return 3 * (x ** -0.5 - x ** 0.5) + 3 * np.log(x)


BW = np.array([-1.0, 9, -16, 8] + [0.0] * 600)

XG, WG = np.polynomial.legendre.leggauss(80)


def gl(f, a, b):
    x = 0.5 * (b - a) * XG + 0.5 * (b + a)
    return 0.5 * (b - a) * np.sum(WG * f(x))


def glx(f, a, b, k=140):
    pts = [a] + list(a + (b - a) * np.logspace(-14, 0, k))
    return sum(gl(f, lo, hi) for lo, hi in zip(pts[:-1], pts[1:]))


def int_p4(g):      # int_0^1 p4(xi) g(xi) dxi, substitution xi = x^2
    return glx(lambda x: 2 * x * p4(x * x) * g(x * x), 0.0, 1.0)


def E1(x):
    if x < 1:
        s, term = -EULER - math.log(x), 1.0
        for k in range(1, 60):
            term *= -x / k
            s -= term / k
        return s
    f = 0.0
    for k in range(80, 0, -1):
        f = k / (1 + k / (x + f))
    return math.exp(-x) / (x + f)


def Ghat(L):        # [exact] int_0^1 p4(xi) e^{-L xi} dxi
    sL = math.sqrt(L)
    e = math.erf(sL)
    return (3 * math.sqrt(math.pi / L) * e
            - (3 / L) * (0.5 * math.sqrt(math.pi / L) * e - math.exp(-L))
            - (3 / L) * (EULER + math.log(L) + E1(L)))


def m_exact(L):     # [exact] 1 - G(L) + L G'(L) = 1 - int p4 (1 + L xi) e^{-L xi}
    return 1 - int_p4(lambda x: (1 + L * x) * np.exp(-L * x))


def Q(L, n=160):    # int_M e^{-L(V_- + V_+)} dc, lightcone coordinates, density 6(x-y)^2 on [0,1]^2
    t, wt = np.polynomial.legendre.leggauss(n)
    s = 0.5 * (t + 1)
    ws = 0.5 * wt
    x = (1 - np.cos(np.pi * s)) / 2
    wx = ws * np.pi * np.sin(np.pi * s) / 2
    X, Y = np.meshgrid(x, x, indexing="ij")
    W = np.outer(wx, wx)
    return float(np.sum(W * 6 * (X - Y) ** 2 * np.exp(-L * ((X * Y) ** 2 + ((1 - X) * (1 - Y)) ** 2))))


# ----------------------------------------------------------------------------- geometry
def diamond(n):     # uniform points in {|t| + |x| <= 1/2}
    out, got = [], 0
    while got < n:
        m = int((n - got) * 1.9) + 100
        r = rng.uniform(0, 0.5, m)
        r = r[rng.uniform(0, 1 / 27, m) < r * r * (1 - 2 * r)]
        v = rng.normal(size=(len(r), 3))
        v /= np.linalg.norm(v, axis=1)[:, None]
        t = rng.uniform(-1, 1, len(r)) * (0.5 - r)
        out.append(np.column_stack([t, v * r[:, None]]))
        got += len(r)
    return np.vstack(out)[:n]


def t2(a, b):
    d = b - a
    return d[..., 0] ** 2 - np.sum(d[..., 1:] ** 2, axis=-1)


def boost(n, s):
    n0, nv = n[0], n[1:]
    s0, sv = s[:, 0], s[:, 1:]
    dot = sv @ nv
    return np.column_stack([n0 * s0 + dot, sv + np.outer(s0, nv) + np.outer(dot / (1 + n0), nv)])


def sub(p, q, n):   # uniform points in I(p, q)
    tau = math.sqrt(t2(p, q))
    return (p + q) / 2 + tau * boost((q - p) / tau, diamond(n))


BOT = np.array([-0.5, 0, 0, 0.0])
TOP = np.array([0.5, 0, 0, 0.0])


def prec(a, b):
    d = b - a
    return (d[..., 0] > 0) & (d[..., 0] ** 2 > np.sum(d[..., 1:] ** 2, axis=-1))


def phi_w(c, Ls, nsamp=3_000_000, reps=2):
    Vm, Vp = t2(BOT, c) ** 2, t2(c, TOP) ** 2
    Ls = np.array(Ls, float)
    S, S2, N = np.zeros(len(Ls)), np.zeros(len(Ls)), 0
    for _ in range(reps):
        u = t2(sub(BOT, c, nsamp), sub(c, TOP, nsamp)) ** 2
        for i, L in enumerate(Ls):
            h = H0p(L * u)
            S[i] += h.sum()
            S2[i] += (h * h).sum()
        N += nsamp
    m = S / N
    se = np.sqrt(np.maximum(S2 / N - m * m, 0) / N)
    f = Ls ** 2 * Vm * Vp
    return f * m, f * se, 2 - np.exp(-Ls * Vp) - np.exp(-Ls * Vm)


def DcF_mc(c, L, nreal):
    acc = acc2 = 0.0
    for _ in range(nreal):
        N = rng.poisson(L)
        d = 0.0
        if N > 0:
            X = diamond(N)
            R = prec(X[:, None, :], X[None, :, :])
            n = (R[:, :, None] & R[None, :, :]).sum(1)
            pc, fc = prec(X, c[None, :]), prec(c[None, :], X)
            d += BW[(R & pc[None, :]).sum(1)[pc]].sum()
            d += BW[(fc[:, None] & R).sum(0)[fc]].sum()
            S = pc[:, None] & fc[None, :] & R
            nn = n[S]
            d += (BW[nn + 1] - BW[nn]).sum()
        acc += d
        acc2 += d * d
    m = acc / nreal
    return m, math.sqrt((acc2 / nreal - m * m) / nreal)


# ----------------------------------------------------------------------------- parts
def part0():
    print("=== Part 0: Mellin proof of the BDG one-point sum rule ===")

    def pmul(a, b):
        r = [Fr(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i + j] += x * y
        return r

    def padd(a, b):
        n = max(len(a), len(b))
        a = a + [Fr(0)] * (n - len(a))
        b = b + [Fr(0)] * (n - len(b))
        return [x + y for x, y in zip(a, b)]

    def psc(a, c):
        return [c * x for x in a]

    s1, s2, s3 = [Fr(1), Fr(1)], [Fr(2), Fr(1)], [Fr(3), Fr(1)]
    Pi = padd(padd(padd([Fr(1)], psc(s1, Fr(-9))), psc(pmul(s1, s2), Fr(8))),
              psc(pmul(pmul(s1, s2), s3), Fr(-4, 3)))
    A, B, S2 = [Fr(-1, 2), Fr(-1)], [Fr(1, 2), Fr(-1)], [Fr(0), Fr(0), Fr(1)]
    num = padd(padd(psc(pmul(B, S2), Fr(3)), psc(pmul(A, S2), Fr(-3))), psc(pmul(A, B), Fr(-3)))
    den = pmul(pmul(A, B), S2)
    lhs = psc(pmul(pmul([Fr(0), Fr(1)], num), Pi), Fr(-1))
    while lhs and lhs[-1] == 0:
        lhs.pop()
    while den and den[-1] == 0:
        den.pop()
    assert Pi == [Fr(0), Fr(1, 3), Fr(0), Fr(-4, 3)]
    assert lhs == den, (lhs, den)
    print("  Pi(s) = s/3 - 4 s^3/3 ;  -s M(s+1) Pi(s) == 1 exactly (Fraction polynomial arithmetic): OK")
    for X in [0.1, 1.0, 10.0, 100.0]:
        v = X * int_p4(lambda x: H0(X * x))
        print("  X=%6g  X int p4 H0(X xi) = %.15f   -(1-e^-X) = %.15f" % (X, v, -(1 - math.exp(-X))))
    for s in [-0.3, 0.1, 0.3]:
        num_m = int_p4(lambda x: x ** (-s))
        print("  Mellin p4: s=%5.2f quad=%.13f closed=%.13f" % (s, num_m, 3 / (0.5 - s) - 3 / (1.5 - s) - 3 / (1 - s) ** 2))
    try:
        import sympy as sp
        s = sp.symbols("s")
        Ms = 3 / (sp.Rational(1, 2) - s) - 3 / (sp.Rational(3, 2) - s) - 3 / (1 - s) ** 2
        Pis = 1 - 9 * (s + 1) + 8 * (s + 1) * (s + 2) - sp.Rational(4, 3) * (s + 1) * (s + 2) * (s + 3)
        assert sp.simplify(-s * Ms.subs(s, s + 1) * Pis - 1) == 0
        print("  sympy: identity confirmed symbolically")
    except ImportError:
        print("  sympy not available: Fraction check above is already exact")


def part1():
    print("=== Part 1: closed forms of G(L) and m(L) = int phi ===")
    for L in [1, 10, 25, 100, 1000, 1e4]:
        Gq = int_p4(lambda x: np.exp(-L * x))
        main = L * L * glx(lambda x: 2 * x * (1 / (2 * x) + 14 + 3 * np.log(x * x) + 9 * x * np.log(x * x)
                                              - 14 * x * x + 3 * x * x * np.log(x * x) - x ** 3 / 2)
                           * x * x * H0p(L * x * x), 0.0, 1.0)
        print("  L=%7g G closed=%.12f quad=%.12f | m(L)=%.10f  L^2 I_main=%.10f" % (L, Ghat(L), Gq, m_exact(L), main))


def part2():
    print("=== Part 2: ||w||^2 and the Cauchy-Schwarz threshold X*(L) ===")
    rows = []
    for L in [25, 50, 100, 300, 1000, 1e4, 1e6]:
        G1, G2, q, m = Ghat(L), Ghat(2 * L), Q(L, 220 if L > 1e3 else 160), m_exact(L)
        w2 = 4 - 8 * G1 + 2 * G2 + 2 * q
        Xs = 2 * (math.sqrt(G2 + m) - math.sqrt(G2))
        rows.append((L, m, G1, G2, q, w2, Xs * Xs))
        print("  L=%7g m=%.6f G=%.6f G(2L)=%.6f Q=%.4e ||w||^2=%.6f X*^2=%.4f" % rows[-1])
    return rows


def part3():
    print("=== Part 3: Poisson simulation of E[D_c F] vs phi - w at c = (0.1, 0.2, 0, 0) ===")
    c = np.array([0.1, 0.2, 0, 0.0])
    for L in [5.0, 15.0, 30.0]:
        ph, se, w = phi_w(c, [L])
        d, sd = DcF_mc(c, L, 60000)
        print("  L=%4g  phi-w = %.4f +- %.4f   E[D_c F] = %.4f +- %.4f" % (L, ph[0] - w[0], se[0], d, sd))


def part4():
    print("=== Part 4: pointwise ratio r = phi/w ===")
    Ls = [25, 50, 100, 300, 1000]
    pts = [("centre", 0, 0), ("(0,1/4)", 0, 0.25), ("(1/4,0)", 0.25, 0), ("(0.3,0.15)", 0.3, 0.15),
           ("null d=.1", 0.2, 0.2), ("null d=.03", 0.27, 0.2), ("null d=.01", 0.29, 0.2),
           ("tip d=.05", 0.45, 0), ("tip d=.02", 0.48, 0), ("corner d=.05", 0, 0.45),
           ("corner d=.02", 0, 0.48), ("(-0.2,0.1)", -0.2, 0.1), ("(0.1,0.35)", 0.1, 0.35)]
    rmax = 0.0
    for name, tc, rc in pts:
        ph, se, w = phi_w(np.array([tc, rc, 0, 0.0]), Ls)
        r = ph / w
        rmax = max(rmax, float(np.max(r)))
        print("  %-13s" % name + "".join("  %.4f(%.3f)" % (a, b) for a, b in zip(ph, r)))
    print("  max r over scan = %.3f (sandwich requires r < 2)" % rmax)


def part5():
    print("=== Part 5: split-sample MC of L^3 kappa_1 ===")
    Ls = np.array([25, 50, 100, 300], float)
    C = diamond(400)
    A, B, W = [], [], []
    for c in C:
        Vm, Vp = t2(BOT, c) ** 2, t2(c, TOP) ** 2
        f = Ls ** 2 * Vm * Vp
        u1 = t2(sub(BOT, c, 150_000), sub(c, TOP, 150_000)) ** 2
        u2 = t2(sub(BOT, c, 150_000), sub(c, TOP, 150_000)) ** 2
        A.append(f * np.array([H0p(L * u1).mean() for L in Ls]))
        B.append(f * np.array([H0p(L * u2).mean() for L in Ls]))
        W.append(2 - np.exp(-Ls * Vp) - np.exp(-Ls * Vm))
    A, B, W = map(np.array, (A, B, W))
    k = A * B - (A + B) * W
    n = len(C)
    for i, L in enumerate(Ls):
        print("  L=%4d  int phi^2=%.4f+-%.4f  mean phi=%.4f (exact %.4f)  L^3 kappa_1=%.4f+-%.4f"
              % (L, (A * B)[:, i].mean(), (A * B)[:, i].std() / math.sqrt(n), (0.5 * (A + B))[:, i].mean(),
                 m_exact(L), k[:, i].mean(), k[:, i].std() / math.sqrt(n)))


if __name__ == "__main__":
    t0 = time.time()
    part0()
    part1()
    part2()
    part3()
    part4()
    part5()
    print("total %.1fs" % (time.time() - t0))
