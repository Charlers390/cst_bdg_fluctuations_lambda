"""Task 1 push on the isolated four-point diagram J6c (flat 4D diamond).

numpy + fractions only (no sympy/mpmath/scipy); does not import project code.

  python -B task1_isolated_diagram_push.py            exact parts + 60 s MC scan
  python -B task1_isolated_diagram_push.py --seconds 600 --csv ../data/task1_isolated_diagram_scan.csv

Parts
  [bridge]  old joint_connected_overlap_kernel (re-typed from src/analytic_kernels.py)
            == a^2 eps^3 x (cst_bdg_02 integrand), and == the Poisson-chaos series.
  [exact]   first-order slope K1(eps) of K(L) = J/(a^2 eps^3 N^4) at L -> 0, from exact
            class-weighted moments (null-coordinate polynomials, Fraction arithmetic).
  [MC]      unbiased estimate of K(L), its bulk part B (shifts ignored) and E = K - B.
            Overlap powers v^k are estimated by U-statistics of M inner points, so the
            estimator is unbiased for the full chaos series (diagnostic, not a proof).
"""
import math
import sys
import time
from collections import defaultdict
from fractions import Fraction as Fr
from math import comb, factorial

import numpy as np

BW = np.array([-1.0, 9.0, -16.0, 8.0])            # local 4D layer weights b_k
A4 = 4 / math.sqrt(6)
C_CHAIN = Fr(1, 705600)


# ----------------------------------------------------------------------------- bridge
def old_conn(mu1, mu2, cap, m1, m2, eps):
    """Re-typed from analytic_kernels.joint_overlap_kernel / W1_poisson_kernel (d=4)."""
    a_loc = A4 * BW
    A = eps * (mu1 - eps * cap); B = eps * (mu2 - eps * cap); C = eps ** 2 * cap
    ps = [comb(m1, p) * (1 - eps) ** (m1 - p) * eps ** p for p in range(m1 + 1)]
    pt = [comb(m2, q) * (1 - eps) ** (m2 - q) * eps ** q for q in range(m2 + 1)]
    tot = 0.0
    for k in range(4):
        for j in range(4):
            cf = 0.0
            for p in range(min(m1, k) + 1):
                for q in range(min(m2, j) + 1):
                    kr, jr = k - p, j - q
                    for r in range(min(kr, jr) + 1):
                        cf += ps[p] * pt[q] * C ** r / factorial(r) * A ** (kr - r) / factorial(kr - r) * B ** (jr - r) / factorial(jr - r)
            tot += a_loc[k] * a_loc[j] * cf
    joint = eps ** 3 * math.exp(-eps * (mu1 + mu2 - eps * cap)) * tot
    w1 = lambda mu: eps ** 1.5 * math.exp(-eps * mu) * sum(a_loc[k] * (eps * mu) ** k / factorial(k) for k in range(4))
    return joint - w1(mu1) * w1(mu2)


def pois(k, lam):
    return math.exp(-lam) * lam ** k / factorial(k)


def new_conn(mu1, mu2, cap, m1, m2, eps):
    """cst_bdg_02 definition: retained marginals eps*mu, shared retained-in-both eps^2*cap,
    independent retention marks for the two factors, endpoint shifts Bin(m, eps)."""
    l1, l2, s = eps * mu1, eps * mu2, eps ** 2 * cap
    joint = 0.0
    for z in range(4):
        for r1 in range(m1 + 1):
            for r2 in range(m2 + 1):
                pr = pois(z, s) * comb(m1, r1) * eps ** r1 * (1 - eps) ** (m1 - r1) * comb(m2, r2) * eps ** r2 * (1 - eps) ** (m2 - r2)
                for x1 in range(4):
                    for x2 in range(4):
                        n1, n2 = x1 + z + r1, x2 + z + r2
                        if n1 < 4 and n2 < 4:
                            joint += pr * pois(x1, l1 - s) * pois(x2, l2 - s) * BW[n1] * BW[n2]
    F = lambda lam: sum(pois(y, lam) * BW[y] for y in range(4))
    return joint - F(l1) * F(l2)


def bridge_check(n=300, seed=7):
    rng = np.random.default_rng(seed)
    worst = 0.0
    for _ in range(n):
        eps = rng.uniform(0.05, 1); mu1 = rng.uniform(0, 30); mu2 = rng.uniform(0, 30)
        cap = rng.uniform(0, min(mu1, mu2)); m1, m2 = (int(x) for x in rng.integers(0, 3, 2))
        worst = max(worst, abs(old_conn(mu1, mu2, cap, m1, m2, eps) / (A4 ** 2 * eps ** 3) - new_conn(mu1, mu2, cap, m1, m2, eps)))
    return worst


# ----------------------------------------------------------------------------- exact K1
def _pm(p, q):
    o = defaultdict(Fr)
    for (i, j), x in p.items():
        for (k, l), y in q.items():
            o[(i + k, j + l)] += x * y
    return dict(o)


def _pa(*terms):
    o = defaultdict(Fr)
    for c, p in terms:
        for k, v in p.items():
            o[k] += c * v
    return dict(o)


def _pw(p, n):
    o = {(0, 0): Fr(1)}
    for _ in range(n):
        o = _pm(o, p)
    return o


def exact_K1():
    X, Y, ONE = {(1, 0): Fr(1)}, {(0, 1): Fr(1)}, {(0, 0): Fr(1)}
    dens = _pm({(0, 0): Fr(6)}, _pw(_pa((1, X), (-1, Y)), 2))       # null coordinates of a uniform point

    def avg(p):
        return sum(v / ((i + 1) * (j + 1)) for (i, j), v in _pm(dens, p).items())

    P = _pm(X, Y)                                                 # past / future volume fractions are P^2, F^2
    F = _pm(_pa((1, ONE), (-1, X)), _pa((1, ONE), (-1, Y)))
    H = _pa((Fr(1, 2), ONE), (-Fr(1, 2), P), (-Fr(1, 2), F))
    mono = lambda p, f: _pm(_pw(P, p), _pw(F, f))
    tvec = _pa((Fr(1, 2), X), (Fr(1, 2), Y))
    EA2, EA4 = avg(P), avg(_pm(P, P))
    beta = (EA2 - avg(_pm(tvec, tvec))) / 3; alpha = avg(_pm(tvec, tvec)) - beta; gam = avg(_pm(P, tvec))
    W = _pa((EA4, _pm(P, P)), (EA4, _pm(F, F)), (2 * EA2 * EA2 + 4 * (2 * alpha * beta + 4 * beta * beta), _pm(P, F)),
            (4 * alpha * alpha, _pm(H, H)), (2 * gam, _pm(P, H)), (2 * gam, _pm(F, H)))
    Exi, Exi2 = avg(_pw(P, 2)), avg(_pw(P, 4))                    # sub-diamond volume moments 1/20, 1/105

    def Mj(j):                                                    # moments of the ordered-pair density
        j, h = Fr(j), Fr(1, 2)
        return h / (j + h) + 14 / (j + 1) - 3 / (j + 1) ** 2 - 9 / (j + 3 * h) ** 2 - 14 / (j + 2) - 3 / (j + 2) ** 2 - h / (j + 5 * h)

    v_tot = avg(mono(4, 4))
    u1_20, u2_20 = Mj(0) * Mj(3), Mj(1) * Mj(3); v_20 = u2_20          # nested
    u1_11 = 2 * avg(mono(6, 2)) * Exi2; u2_11 = u1_11                   # two crossing chains
    v_11 = 2 * avg(mono(2, 2)) * avg(mono(6, 2))
    u1_m1 = 2 * avg(_pm(mono(2, 4), W)); u2_m1 = 2 * avg(mono(2, 6)) * Exi; v_m1 = 2 * avg(_pw(P, 2)) * avg(mono(4, 4))
    u1_10 = u1_m1 - 2 * u1_20 - u1_11; u2_10 = u2_m1 - 2 * u2_20 - u2_11; v_10 = v_m1 - 2 * v_20 - v_11
    v_00 = v_tot - 2 * v_10 - 2 * v_20 - v_11
    checks = {
        "Exi=1/20, Exi2=1/105": (Exi, Exi2) == (Fr(1, 20), Fr(1, 105)),
        "int v = 1/1455300": v_tot == Fr(1, 1455300),
        "exposure 2(u1_m1+u2_m1) = 529/72765000": 2 * (u1_m1 + u2_m1) == Fr(529, 72765000),
        "all class moments > 0": all(x > 0 for x in (u1_10, u2_10, v_10, v_00, v_11, v_20, u1_20, u1_11)),
    }
    mom = {(0, 0): (Fr(0), Fr(0), v_00), (1, 0): (u1_10, u2_10, v_10), (0, 1): (u2_10, u1_10, v_10),
           (2, 0): (u1_20, u2_20, v_20), (0, 2): (u2_20, u1_20, v_20), (1, 1): (u1_11, u2_11, v_11)}

    def padd(*ts):
        o = defaultdict(Fr)
        for c, p in ts:
            for k, v in p.items():
                o[k] += c * v
        return {k: v for k, v in o.items() if v}

    def pmul(p, q):
        o = defaultdict(Fr)
        for i, x in p.items():
            for j, y in q.items():
                o[i + j] += x * y
        return {k: v for k, v in o.items() if v}

    f = {0: {0: Fr(-1)}, 1: {0: Fr(-1), 1: Fr(10)}, 2: {0: Fr(-1), 1: Fr(20), 2: Fr(-35)}}     # E b(S)
    g = {0: {0: Fr(10)}, 1: {0: Fr(10), 1: Fr(-35)}, 2: {0: Fr(10), 1: Fr(-70), 2: Fr(84)}}    # E[b(S+1)-b(S)]
    K1 = {}
    for (a, b), (U1, U2, V) in mom.items():
        K1 = padd((1, K1), (U1, padd((1, pmul(g[a], f[b])), (1, {0: Fr(10)}))),
                  (U2, padd((1, pmul(f[a], g[b])), (1, {0: Fr(10)}))), (V, pmul(pmul(g[a], g[b]), {1: Fr(1)})))
    return {k: v / C_CHAIN for k, v in sorted(K1.items())}, checks, mom


# ----------------------------------------------------------------------------- MC scan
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


class Scan:
    def __init__(self, Ls, eps_list, m_inner=48):
        self.Ls, self.EPS, self.M = np.asarray(Ls, float), np.asarray(eps_list, float), m_inner
        self.kk = np.arange(m_inner + 1); self.lgk = np.array([math.lgamma(k + 1) for k in self.kk])
        self.lgf = np.array([math.lgamma(h + 1) for h in range(m_inner + 1)])
        self.QT = {(m, e): self._qtable(self._pcoef(m, e)) for m in range(3) for e in self.EPS}
        self.acc = np.zeros((len(self.Ls), len(self.EPS), 5)); self.n = 0

    @staticmethod
    def _pcoef(m, eps):                      # E_S F(lam;+S) = e^-lam * P(lam)
        P = np.zeros(4)
        for r in range(m + 1):
            pr = comb(m, r) * eps ** r * (1 - eps) ** (m - r)
            for j in range(4 - r):
                P[j] += pr * BW[j + r] / factorial(j)
        return P

    def _qtable(self, P):                    # k-th lambda-derivative: e^-lam * Q_k(lam)
        Pd = [P]
        for j in range(3):
            Pd.append(np.append(np.polynomial.polynomial.polyder(Pd[-1]), np.zeros(1 + j)))
        T = np.zeros((self.M + 1, 4))
        for k in range(self.M + 1):
            for j in range(min(k, 3) + 1):
                T[k] += comb(k, j) * (-1) ** (k - j) * Pd[j][:4]
        return T

    def _ustat(self, H):                     # unbiased p^k from H ~ Bin(M, p)
        hk = H[:, None] - self.kk[None, :]
        num = np.where(hk >= 0, self.lgf[H][:, None] - self.lgf[np.maximum(hk, 0)], -np.inf)
        return np.exp(num - (self.lgf[self.M] - self.lgf[self.M - self.kk])[None, :])

    def batch(self, size=40_000):
        a, b = ordered_pairs(size); c, d = ordered_pairs(size)
        m1 = (prec(a, c) & prec(c, b)).astype(int) + (prec(a, d) & prec(d, b))
        m2 = (prec(c, a) & prec(a, d)).astype(int) + (prec(c, b) & prec(b, d))
        u1, u2 = tau2(a, b) ** 2, tau2(c, d) ** 2
        cand = np.where(prec(a, d) & prec(c, b))[0]          # v > 0 only here
        H = np.zeros(size, dtype=int)
        if len(cand):
            tau = np.sqrt(tau2(a[cand], b[cand])); nvec = (b[cand] - a[cand]) / tau[:, None]
            zz = (a[cand] + b[cand])[:, None, :] / 2 + tau[:, None, None] * boost_apply(nvec, diamond(len(cand) * self.M).reshape(len(cand), self.M, 4))
            H[cand] = np.sum(prec(c[cand][:, None, :], zz) & prec(zz, d[cand][:, None, :]), axis=1)
        act = np.where((m1 + m2 > 0) | (H > 0))[0]          # every other tuple contributes exactly 0
        U = self._ustat(H[act]); m1a, m2a, u1a, u2a = m1[act], m2[act], u1[act], u2[act]
        for li, L in enumerate(self.Ls):
            l1, l2 = L * u1a, L * u2a
            pw1 = np.stack([l1 ** j for j in range(4)], 1); pw2 = np.stack([l2 ** j for j in range(4)], 1)
            ex = np.exp(-l1 - l2)
            for ei, e in enumerate(self.EPS):
                Wt = np.exp(self.kk[None, :] * np.log(np.maximum(e * L * u1a, 1e-300))[:, None] - self.lgk[None, :]) * U
                Wt[:, 0] = U[:, 0]
                q0 = self.QT[(0, e)]
                base = (pw1 @ q0[0]) * (pw2 @ q0[0]) * ex
                Bv = np.sum(Wt * (pw1 @ q0.T) * (pw2 @ q0.T), 1) * ex - base
                Jv = np.empty(len(act))
                for ma in range(3):
                    A1 = pw1 @ self.QT[(ma, e)].T
                    for mb in range(3):
                        sel = (m1a == ma) & (m2a == mb)
                        if sel.any():
                            Jv[sel] = np.sum(Wt[sel] * A1[sel] * (pw2[sel] @ self.QT[(mb, e)].T), 1) * ex[sel] - base[sel]
                self.acc[li, ei] += [Jv.sum(), (Jv ** 2).sum(), Bv.sum(), (Bv ** 2).sum(), (Jv * Bv).sum()]
        self.n += size

    def table(self):
        C = float(C_CHAIN); rows = []
        for ei, e in enumerate(self.EPS):
            for li, L in enumerate(self.Ls):
                sJ, sJ2, sB, sB2, sJB = self.acc[li, ei] / self.n
                vJ, vB, cJB = sJ2 - sJ ** 2, sB2 - sB ** 2, sJB - sJ * sB
                se = lambda var: math.sqrt(max(var, 0) / self.n) / 400 / C
                rows.append((e, L, sJ / 400 / C, se(vJ), sB / 400 / C, se(vB), (sJ - sB) / 400 / C, se(vJ + vB - 2 * cJB)))
        return rows


def main(argv):
    seconds = float(argv[argv.index("--seconds") + 1]) if "--seconds" in argv else 60.0
    csv = argv[argv.index("--csv") + 1] if "--csv" in argv else None
    print("[bridge] max |old/(a^2 eps^3) - new| over 300 random points: %.2e" % bridge_check())
    K1, checks, _ = exact_K1()
    for k, ok in checks.items():
        print("[exact]", "PASS" if ok else "FAIL", k)
    print("[exact] K1/C =", " + ".join("(%s) eps^%d" % (v, k) for k, v in K1.items()))
    scan = Scan([1, 3, 10, 20, 30, 50, 100, 200, 500], [1.0, 0.75, 0.5, 0.25, 0.1])
    t0 = time.time()
    while time.time() - t0 < seconds:
        scan.batch()
    print("[MC] tuples:", scan.n, " columns: eps, L, K/C, se, B/C, se, E/C, se")
    rows = scan.table()
    for r in rows:
        print("  %.2f %6g  %10.4f %8.4f  %10.4f %8.4f  %10.4f %8.4f" % r)
    if csv:
        with open(csv, "w") as fh:
            fh.write("eps,L,K_over_C,K_se,B_over_C,B_se,E_over_C,E_se,n_tuples\n")
            for r in rows:
                fh.write(",".join(str(x) for x in r) + ",%d\n" % scan.n)


if __name__ == "__main__":
    main(sys.argv[1:])
