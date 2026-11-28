"""Independent audit of D:/cst_bdg_02 (errata + Task 1 notes).

Uses only the Python standard library (fractions, decimal, math) and numpy.
It does not import the project code in D:/cst_bdg_fluctuations_lambda or the
scripts in D:/cst_bdg_02, and it does not use sympy or mpmath.

Labelling:
  [exact]     rational / polynomial identity checked exactly with Fraction
  [numeric]   high-order Gauss-Legendre quadrature (float64), diagnostic
  [replicate] float64 re-run of a cst_bdg_02 certificate algorithm (checks the
              reported numbers, NOT a rigorous enclosure)
  [MC]        Monte Carlo in the 4D causal diamond, diagnostic only

Run:  python -B audit_cst_bdg_02_numpy.py            (about 1-2 minutes)
      python -B audit_cst_bdg_02_numpy.py --full     (larger MC + K(L) scan)
"""
import math
import sys
from collections import defaultdict
from decimal import Context, Decimal, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction as Fr

import numpy as np

FULL = False  # set from the command line in __main__
RNG = np.random.default_rng(20261122)
FAIL = []


def check(label, ok, detail=""):
    print(("PASS " if ok else "FAIL ") + label + ("  " + detail if detail else ""))
    if not ok:
        FAIL.append(label)


# ---------------------------------------------------------------- [exact]
def P_moment(j):
    """Moment of P(u)=1/(2sqrt u)+14+3ln u+9sqrt(u)ln u-14u+3u ln u-u^{3/2}/2."""
    j, h = Fr(j), Fr(1, 2)
    return (h / (j + h) + 14 / (j + 1) - 3 / (j + 1) ** 2 - 9 / (j + 3 * h) ** 2
            - 14 / (j + 2) - 3 / (j + 2) ** 2 - h / (j + 5 * h))


def Dmul(n):
    return 1 + 9 * n + 8 * n * (n - 1) + Fr(4, 3) * n * (n - 1) * (n - 2)


def exact_checks():
    ok = all(P_moment(j) == Fr(9, (j + 1) ** 2 * (j + 2) ** 2 * (2 * j + 1) * (2 * j + 3) ** 2 * (2 * j + 5))
             and (j + 1) * (j + 2) * Dmul(j) * P_moment(j) == Fr(3, (j + 2) * (2 * j + 3) * (2 * j + 5))
             for j in range(40))
    check("[exact] P moments closed form + response identity (j<40)", ok)
    check("[exact] P moments 0, 1/2, 1 = 1/20, 1/300, 1/2100",
          (P_moment(0), P_moment(Fr(1, 2)), P_moment(1)) == (Fr(1, 20), Fr(1, 300), Fr(1, 2100)))
    ok = all((3 / (Fr(n) + Fr(1, 2)) - 3 / (Fr(n) + Fr(3, 2)) - Fr(3, (n + 1) ** 2)) * Dmul(n) == Fr(1, n + 1)
             for n in range(40))
    check("[exact] p4 moment identity M_n D_n = 1/(n+1) (n<40)", ok)

    b = [-1, 9, -16, 8]

    def f(m):
        poly = defaultdict(int)
        for k in range(m + 1):
            for r in range(m - k + 1):
                poly[k + r] += math.comb(m, k) * math.comb(m - k, r) * (-1) ** r * b[k]
        return dict(poly)

    def mul(p, q):
        out = defaultdict(int)
        for i, x in p.items():
            for j, y in q.items():
                out[i + j] += x * y
        return out

    f0, f1, f2 = f(0), f(1), f(2)
    k0 = defaultdict(int)
    for coef, poly in [(72, mul(f0, f1)), (2, mul(f0, f2)), (2, mul(f1, f1))]:
        for i, x in poly.items():
            k0[i] += coef * x
    k0[0] -= 76
    k0 = {i: x for i, x in k0.items() if x}
    check("[exact] K0/C = -800 eps + 270 eps^2", k0 == {1: -800, 2: 270}, str(k0))
    C = P_moment(0) * P_moment(2)
    check("[exact] chain mass C = 1/705600, int(u1+u2) = 1/21000",
          C == Fr(1, 705600) and 2 * P_moment(0) * P_moment(1) == Fr(1, 21000))
    m1 = 530 * C - Fr(2816) * Fr(1, 21000) / 200
    m2 = Fr(530, 705600) - Fr(3, 25) * (625 * Fr(1, 1455300) + 800 * Fr(529, 72765000))
    check("[exact] margins 3557/44100000 (L<=1/200), 163/97020000 (L<=3/25)",
          m1 == Fr(3557, 44100000) and m2 == Fr(163, 97020000),
          "L<=3/25 margin is %.2f%% of |K0| bound" % (100 * float(m2 / Fr(530, 705600))))

    # geometric moments from null coordinates, own derivation of the tensor moments
    def pm(p, q):
        out = defaultdict(Fr)
        for (i, j), x in p.items():
            for (k, l), y in q.items():
                out[(i + k, j + l)] += x * y
        return dict(out)

    def pa(*terms):
        out = defaultdict(Fr)
        for c, p in terms:
            for k, v in p.items():
                out[k] += c * v
        return dict(out)

    def pw(p, n):
        out = {(0, 0): Fr(1)}
        for _ in range(n):
            out = pm(out, p)
        return out

    X, Y, ONE = {(1, 0): Fr(1)}, {(0, 1): Fr(1)}, {(0, 0): Fr(1)}
    dens = pm({(0, 0): Fr(6)}, pw(pa((1, X), (-1, Y)), 2))

    def avg(p):
        return sum(v / ((i + 1) * (j + 1)) for (i, j), v in pm(dens, p).items())

    Pp = pm(X, Y)
    Ff = pm(pa((1, ONE), (-1, X)), pa((1, ONE), (-1, Y)))
    Hh = pa((Fr(1, 2), ONE), (-Fr(1, 2), Pp), (-Fr(1, 2), Ff))
    tvec = pa((Fr(1, 2), X), (Fr(1, 2), Y))
    EA2, EA4 = avg(Pp), avg(pm(Pp, Pp))
    EA0sq, gam = avg(pm(tvec, tvec)), avg(pm(Pp, tvec))
    beta = (EA2 - EA0sq) / 3
    alpha = EA0sq - beta
    check("[exact] diamond tip moments E[A^2]=1/6, E[(A^2)^2]=1/20, alpha=3/10, beta=-1/30, gamma=1/10",
          (EA2, EA4, alpha, beta, gam) == (Fr(1, 6), Fr(1, 20), Fr(3, 10), Fr(-1, 30), Fr(1, 10)))
    W = pa((EA4, pm(Pp, Pp)), (EA4, pm(Ff, Ff)), (2 * EA2 * EA2, pm(Pp, Ff)),
           (4 * alpha * alpha, pm(Hh, Hh)), (4 * (2 * alpha * beta + 4 * beta * beta), pm(Pp, Ff)),
           (2 * gam, pm(Pp, Hh)), (2 * gam, pm(Ff, Hh)))
    p2f4 = pm(pw(Pp, 2), pw(Ff, 4))
    v_int = avg(pw(pm(Pp, Ff), 4))
    expo = 4 * avg(pm(p2f4, W)) + 4 * avg(pm(p2f4, pw(Ff, 2))) / 20
    check("[exact] int v = 1/1455300 and endpoint exposure = 529/72765000",
          v_int == Fr(1, 1455300) and expo == Fr(529, 72765000), "%s, %s" % (v_int, expo))

    from numpy.polynomial import polynomial as Pn
    g0 = np.array([-3, 27, -24, 4.0])
    p = np.array([2 / 3, 2 / 3, 0, 8 / 9])
    Fpp = Pn.polyadd(Pn.polysub(Pn.polyder(p, 2), 2 * Pn.polyder(p)), p) * 4.5
    check("[exact] corrected primitive F=sqrt6 e^-t[8t^3/9+2(t+1)/3] has F''=g", np.allclose(Fpp, g0))

    lo, hi = [Context(prec=36, rounding=mode) for mode in (ROUND_FLOOR, ROUND_CEILING)]
    same = all(getattr(lo, fn)(Decimal(x)) == getattr(hi, fn)(Decimal(x))
               for fn in ("exp", "ln", "sqrt") for x in (2, 3, 7))
    check("[exact] Decimal exp/ln/sqrt ignore FLOOR/CEILING (errata finding reproduced)", same)


# ---------------------------------------------------------------- [numeric]
XG, WG = np.polynomial.legendre.leggauss(60)


def gl(fun, a, b):
    x = 0.5 * (b - a) * XG + 0.5 * (b + a)
    return 0.5 * (b - a) * np.sum(WG * fun(x))


def glgeo(fun, a, b, k=60):
    pts = [a] + list(a + (b - a) * np.logspace(-12, 0, k))
    return sum(gl(fun, lo, hi) for lo, hi in zip(pts[:-1], pts[1:]))


def numeric_checks():
    gamma = 0.5772156649015329
    worst = 0
    for N in (100, 1000, 10000):
        fun = lambda mu: N * ((1 + mu / N) * np.log(N / mu) - 2 * (1 - mu / N)) * np.exp(-mu) * (4 + 16 * mu + 2 * mu ** 2)
        val = glgeo(fun, 0, min(N, 200.0)) + (sum(gl(fun, a, a + (N - 200) / 50) for a in np.linspace(200, N, 51)[:-1]) if N > 200 else 0)
        worst = max(worst, abs(val - 24 * N * (math.log(N) + gamma - 35 / 12) - 48 * math.log(N) - 22 - 48 * gamma))
    check("[numeric] M1: J1 - two-term form = 48 ln N + 22 + 48 gamma (eps=1)", worst < 1e-6, "max dev %.1e" % worst)
    s6 = math.sqrt(6)
    g = lambda t: (2 * s6 / 9) * np.exp(-t) * (4 * t ** 3 - 24 * t ** 2 + 27 * t - 3)
    p4x = lambda x: 2 * x * (3 * (1 / x - x) + 6 * np.log(x))
    worst = max(abs(L * glgeo(lambda x: p4x(x) * g(L * x * x), 0, 1) + (2 * s6 / 3) * (1 - math.exp(-L)))
                for L in (0.1, 1, 3, 10, 40, 200, 1000))
    check("[numeric] M3: Phi^-(L) = -(2 sqrt6/3)(1-e^-L)", worst < 1e-12, "max dev %.1e" % worst)
    P = lambda u: 1 / (2 * np.sqrt(u)) + 14 + 3 * np.log(u) + 9 * np.sqrt(u) * np.log(u) - 14 * u + 3 * u * np.log(u) - u ** 1.5 / 2
    pp = lambda t: -1 + 9 * t - 8 * t ** 2 + 4 * t ** 3 / 3
    H = lambda L: L + L ** 2 * glgeo(lambda x: 2 * x * P(x * x) * np.exp(-L * x * x) * pp(L * x * x), 0, 1, 120)
    q = lambda L: 3 * glgeo(lambda x: (1 - x) ** 2 * np.exp(-L * x * x), 0, 1)
    worst = 0
    for L in (0.005, 1, 20, 1000):
        h = 1e-5 * max(L, 1)
        worst = max(worst, abs((H(L + h) - H(L - h)) / (2 * h) - q(L)) / q(L))
    check("[numeric] Task1-uniform: H'(L) = 3 int (1-x)^2 exp(-L x^2) dx", worst < 1e-8, "max rel dev %.1e" % worst)


# ---------------------------------------------------------------- [replicate]
def replicate_certificates():
    scale = 2 * math.sqrt(6) / 9
    polys = [np.array([4.0, -24, 27, -3])]
    for _ in range(3):
        polys.append(np.polysub(np.polyder(polys[-1]), polys[-1]))

    def make(k):
        crit = [r.real for r in np.roots(polys[k + 1]) if abs(r.imag) < 1e-12]
        fun = lambda t: scale * np.polyval(polys[k], t) * np.exp(-t)

        def ext(lo, hi):
            vals = [fun(lo), fun(hi)] + [fun(r) for r in crit if lo <= r <= hi]
            return min(vals), max(vals)
        return ext

    kext, f1ext, f2ext = make(0), make(1), make(2)
    gtail = lambda o, x: math.factorial(o - 1) * math.exp(-x) * sum(x ** i / math.factorial(i) for i in range(o))
    V, smin = 2.2, 0.75
    edge_tail = 8 * math.sqrt(6) * gtail(5, smin * 49) / (3 * smin * 7)
    bulk_tail = 16 * math.sqrt(6) * gtail(6, smin * 81) / (3 * math.sqrt(smin))
    wt = lambda y: (y * y - 1) / 2 - y * math.log(y)
    cl = lambda y: (V * V - y * y / V ** 2) / 2 - y * math.log(V * V / y)
    edges = []
    for seg, (a0, b0, cnt) in enumerate([(1, 2.2, 120), (2.2, 4.84, 240), (4.84, 7, 160)]):
        w = (b0 - a0) / cnt
        for i in range(cnt):
            l, r = a0 + i * w, a0 + (i + 1) * w
            full = (min(wt(l), wt(r)), max(wt(l), wt(r)))
            kept, err = [(full, (0, 0)), ((cl(r), cl(l)), (wt(l) - cl(l), wt(r) - cl(r))), ((0, 0), full)][seg]
            edges.append(((l * l, r * r), w, kept, err))
    bulk = []
    for i in range(160):
        l = 1 + i / 80
        dr = l + 1 / 80 - 1
        bulk.append(((l ** 4, (l + 1 / 80) ** 4), (1 / 80) * (l + 1 / 80) * dr ** 6 * (1 / 15 + 11 * dr / 105 + dr * dr / 24)))
    integral, floors = 0.0, []
    for i in range(20):
        sl, sr = 0.75 + i * 0.0125, 0.75 + (i + 1) * 0.0125
        kept_lo = err_hi = 0.0
        for (al, ar), w, kp, er in edges:
            slope = f1ext(sl * al, sr * ar)
            kept_lo += min(w * kp[0] * slope[0], w * kp[0] * slope[1], w * kp[1] * slope[0], w * kp[1] * slope[1])
            err_hi += max(abs(er[0]), abs(er[1])) * w * max(abs(slope[0]), abs(slope[1]))
        berr = sum(wb * max(abs(x) for x in f2ext(sl * al, sr * ar)) for (al, ar), wb in bulk)
        low = (kext(sl, sr)[0] + min(24 * sl * kept_lo, 24 * sr * kept_lo) - 24 * sr * err_hi
               - 2 * edge_tail - 96 * sr ** 2 * berr - bulk_tail)
        floors.append(low)
        integral += low ** 2 * 2 * (math.sqrt(sr) - math.sqrt(sl))
    boost = math.log(0.76 * (1000 / 16) ** 0.25 / 1.7)
    rap = (1 - math.exp(-4 * boost) - 4 * boost * math.exp(-2 * boost)) / 8
    c_tl = 6 * 0.24 ** 4 * 0.76 ** 2 * rap * integral / 1.7 ** 2
    check("[replicate] timelike certificate: min h ~ 0.576309, c_TL ~ 1.575365e-6",
          abs(min(floors) - 0.5763093) < 1e-6 and abs(c_tl / 1.5753647e-6 - 1) < 1e-6,
          "min h=%.9f c_TL=%.9e" % (min(floors), c_tl))

    g2 = lambda t: scale * (((4 * t - 48) * t + 147) * t - 105) * np.exp(-t)

    def finite_bulk(nR, nQ, nS):
        mn, mx, wv = [], [], []
        for i in range(nR):
            rl, rr = 0.5 * i / nR, 0.5 * (i + 1) / nR
            for j in range(nQ):
                ql, qr = j / nQ, (j + 1) / nQ
                geom = (1 + 2 * rr) * (1 + qr + math.sqrt(qr * (qr + 2))) + rr
                mn.append((1 + 2 * rl + ql / 2) ** 2)
                mx.append((1 + rr) ** 4 * (1 + qr / 2) ** 2)
                wv.append((rr ** 4 - rl ** 4) / nQ * (1 + 2 * rl) ** 2 / (6 * geom))
        mn, mx, wv = map(np.array, (mn, mx, wv))
        tot = 0.0
        for k in range(nS):
            sa = 8 + 4 * k / nS
            low = np.minimum(g2(sa * mn), g2((sa + 4 / nS) * mx))
            tot += (4 / nS) * sa ** 3.5 * np.sum(wv * low) ** 2
        return 150 * tot

    c32 = finite_bulk(50, 50, 32)
    check("[replicate] finite-window bulk coefficient ~ 1.2868194e-10", abs(c32 / 1.2868194368e-10 - 1) < 1e-8,
          "32x50x50 -> %.10e; 64x100x100 -> %.4e" % (c32, finite_bulk(100, 100, 64)))


# ---------------------------------------------------------------- [MC]
def diamond(n):
    out = []
    got = 0
    while got < n:
        m = int((n - got) * 1.9) + 100
        r = RNG.uniform(0, 0.5, m)
        r = r[RNG.uniform(0, 1 / 27, m) < r * r * (1 - 2 * r)]
        v = RNG.normal(size=(len(r), 3))
        v /= np.linalg.norm(v, axis=1)[:, None]
        t = RNG.uniform(-1, 1, len(r)) * (0.5 - r)
        out.append(np.column_stack([t, v * r[:, None]]))
        got += len(r)
    return np.vstack(out)[:n]


def prec(a, b):
    d = b - a
    return (d[..., 0] > 0) & (d[..., 0] ** 2 > np.sum(d[..., 1:] ** 2, axis=-1))


def tau2(a, b):
    d = b - a
    return d[..., 0] ** 2 - np.sum(d[..., 1:] ** 2, axis=-1)


def mc_checks():
    rounds = 40 if FULL else 8
    A, B, npairs = [], [], 0
    for _ in range(rounds):
        a, b = diamond(1_000_000), diamond(1_000_000)
        npairs += len(a)
        f, r = prec(a, b), prec(b, a)
        A.append(np.vstack([a[f], b[r]]))
        B.append(np.vstack([b[f], a[r]]))
    A, B = np.vstack(A), np.vstack(B)
    p_ord = len(A) / (2 * npairs)
    check("[MC] P(a<b) = 1/20", abs(p_ord - 0.05) < 4 * math.sqrt(0.05 / npairs / 2), "%.5f" % p_ord)
    n = len(A)
    reps = 12 if FULL else 4
    acc = defaultdict(float)
    tot = 0
    for _ in range(reps):
        perm = RNG.permutation(n)
        for s in range(0, n, 500_000):
            a, b = A[s:s + 500_000], B[s:s + 500_000]
            c, d = A[perm[s:s + 500_000]], B[perm[s:s + 500_000]]
            m1 = (prec(a, c) & prec(c, b)).astype(int) + (prec(a, d) & prec(d, b))
            m2 = (prec(c, a) & prec(a, d)).astype(int) + (prec(c, b) & prec(b, d))
            u12 = tau2(a, b) ** 2 + tau2(c, d) ** 2
            acc["one"] += np.sum(m1 + m2 == 1)
            acc["dbl"] += np.sum(m1 + m2 == 2)
            acc["u"] += np.sum(u12)
            acc["mu"] += np.sum((m1 + m2) * u12)
            z = diamond(len(a))
            acc["v"] += np.sum(prec(a, z) & prec(z, b) & prec(c, z) & prec(z, d))
            tot += len(a)
    C = 1 / 705600
    for key, exact in [("one", 72 * C), ("dbl", 4 * C), ("u", 1 / 21000), ("mu", 529 / 72765000), ("v", 1 / 1455300)]:
        est = acc[key] / tot / 400
        print("      [MC] %-4s  MC/exact = %.4f" % (key, est / exact))


if __name__ == "__main__":
    FULL = "--full" in sys.argv
    exact_checks()
    numeric_checks()
    replicate_certificates()
    mc_checks()
    print("\nFAILED:" if FAIL else "\nALL CHECKS PASSED", FAIL if FAIL else "")
