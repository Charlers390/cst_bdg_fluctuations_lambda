"""Lemma S programme: exact null-frame reduction and boundary-layer profile of phi (Task 1, Round 16).

Companion of docs/task1_lemma_S_results.md. Dependencies: numpy only (math, json from stdlib).
Runtime ~4 min. Parts:
  0. closed-form kernels Q, T, T1 (erfc + Gaussian polynomials); exact checks T(0)=1/2, T1(0)=0, int T = 0
  1. boundary-layer profile Phi_bl(pi0, rho) (Theorem L2), small-pi0 limit, quadrature convergence
  2. validation of Phi_bl against direct pair Monte Carlo at L = 1e3, 1e4
  3. validation of the exact finite-L reduction (Theorem L1 + Prop. L4) against direct Monte Carlo
  4. scan of Phi_bl and r_bl = Phi_bl / (2 - exp(-pi0^2)); refined maximum
  5. corner profile Psi_c(kappa) and the three sum rules; reconstruction of -(9/2) sqrt(pi)
  6. asymptotic coefficients of L^3 kappa_1 (formal matched asymptotics)
"""
import json
import math
import time

import numpy as np

SQPI = math.sqrt(math.pi)
rng = np.random.default_rng(20261127)
COEF = {0: 10.0, 2: -25.0, 4: 12.0, 6: -4.0 / 3.0}   # H0'(x^2) = e^{-x^2} sum_k c_k x^k


# ----------------------------------------------------------------------------- kernels (Part 0)
def Jk(k, x):
    """J_k(x) = int_x^inf t^k e^{-t^2} dt (exact recursion)."""
    if k == 0:
        return SQPI / 2 * math.erfc(x)
    if k == 1:
        return math.exp(-x * x) / 2
    return (k - 1) / 2 * Jk(k - 2, x) + x ** (k - 1) * math.exp(-x * x) / 2


def Q_exact(x):          # int_x^inf H0'(t^2) dt
    return sum(c * Jk(k, x) for k, c in COEF.items())


def T_exact(x):          # int_x^inf (t-x) H0'(t^2) dt
    return sum(c * (Jk(k + 1, x) - x * Jk(k, x)) for k, c in COEF.items())


def T1_exact(y):         # int_0^y T = -1/2 int_y^inf (t-y)^2 H0'(t^2) dt
    return -0.5 * sum(c * (Jk(k + 2, y) - 2 * y * Jk(k + 1, y) + y * y * Jk(k, y)) for k, c in COEF.items())


YMAX = 14.0
YG = np.linspace(0, YMAX, 280001)
T1TAB = np.array([T1_exact(y) for y in YG])
QTAB = np.array([Q_exact(y) for y in YG])


def T1(y):
    y = np.asarray(y)
    return np.where(y >= YMAX, 0.0, np.interp(np.minimum(y, YMAX), YG, T1TAB))


def Qf(x):
    x = np.asarray(x)
    return np.where(x >= YMAX, 0.0, np.interp(np.minimum(x, YMAX), YG, QTAB))


def H0p(t):
    return np.exp(-t) * (10 - 25 * t + 12 * t ** 2 - 4 * t ** 3 / 3)


# ----------------------------------------------------------------------------- Phi_bl (Part 1)
def _panels(a, b, n, k=12, ratio=1e-6):
    edges = [a] + list(a + (b - a) * np.logspace(np.log10(ratio), 0, k))
    x, w = np.polynomial.legendre.leggauss(n)
    X, W = [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        X += list(lo + (hi - lo) * 0.5 * (x + 1))
        W += list((hi - lo) * 0.5 * w)
    return np.array(X), np.array(W)


def Phi_bl(pi0, rho, n=10, k=12, nmu=24):
    """Theorem L2: 144 pi0 int ds dt int_1^{1+rho/s} (lam-1)/lam^2 [T1(lam pi0 s t) - T1(lam pi0 max(0,s+t-1))] dlam."""
    s, ws = _panels(0.0, 1.0, n, k)
    xm, wm = np.polynomial.legendre.leggauss(nmu)
    tot = 0.0
    for si, wi in zip(s, ws):
        mumax = math.log1p(rho / si)
        mu = 0.5 * mumax * (xm + 1)
        wmu = 0.5 * mumax * wm
        lam = np.exp(mu)
        fac = (1 - 1 / lam) * wmu                       # (lam-1)/lam^2 dlam = (1-1/lam) dmu
        for ta, tb in [(0.0, 1 - si), (1 - si, 1.0)]:
            if tb - ta < 1e-15:
                continue
            tt, wtt = _panels(ta, tb, n, k) if ta == 0 else _panels(ta, tb, n, 6, 1e-3)
            slo = np.maximum(0.0, si + tt - 1.0)
            D = T1(np.outer(lam, pi0 * si * tt)) - T1(np.outer(lam, pi0 * slo))
            tot += wi * np.sum(fac[:, None] * D * wtt[None, :])
    return 144 * pi0 * tot


def E_small(rho):        # Phi_bl = 6 pi0^2 E(rho) + O(pi0^3)
    x, w = np.polynomial.legendre.leggauss(200)
    s = 0.5 * (x + 1)
    return float(np.sum(0.5 * w * 6 * s * (1 - s) * (rho / s - np.log1p(rho / s))))


# ----------------------------------------------------------------------------- geometry for MC
def diamond(n):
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


def sub(p, q, n):
    tau = math.sqrt(t2(p, q))
    return (p + q) / 2 + tau * boost((q - p) / tau, diamond(n))


BOT = np.array([-0.5, 0, 0, 0.0])
TOP = np.array([0.5, 0, 0, 0.0])


def c_of(u, v):
    return np.array([(u + v) / 2 - 0.5, (u - v) / 2, 0, 0.0])


def phi_mc(c, L, nsamp=3_000_000):
    Vm, Vp = t2(BOT, c) ** 2, t2(c, TOP) ** 2
    u = t2(sub(BOT, c, nsamp), sub(c, TOP, nsamp)) ** 2
    h = H0p(L * u)
    f = L * L * Vm * Vp
    return f * h.mean(), f * h.std() / math.sqrt(nsamp)


def phi_finite_reduction(u, v, L, na=3000, nb=3000):
    """MC evaluation of the exact finite-L reduction (Prop. L4)."""
    A, e, B, Bp = u / 2, v * math.sqrt(L) / 2, (1 - u) / 2, (1 - v) * math.sqrt(L) / 2
    Y = sub(np.zeros(4), np.array([A + e, 0, 0, A - e]), na)
    al, be, xi = (Y[:, 0] + Y[:, 3]) / 2, (Y[:, 0] - Y[:, 3]) / 2, Y[:, 1:3]
    p2 = 4 * al * be - np.sum(xi ** 2, 1)
    f2 = 4 * (B + al) * (Bp + be) - np.sum(xi ** 2, 1)
    gs = np.zeros(na)
    for i in range(na):
        b1 = rng.uniform(0, B, nb)
        R = np.sqrt(4 * Bp * b1 * (B - b1) / B)
        r = R * np.sqrt(rng.uniform(0, 1, nb))
        th = rng.uniform(0, 2 * np.pi, nb)
        eta = np.column_stack([r * np.cos(th), r * np.sin(th)])
        a_, x_ = al[i], xi[i]
        x0 = (a_ / b1) * np.sum((eta - (b1 / a_)[:, None] * x_) ** 2, 1) + (1 + b1 / a_) * p2[i]
        x1 = ((b1 + a_) / (B + a_)) * f2[i] - ((B + a_) / (B - b1)) * np.sum((eta + ((B - b1) / (B + a_))[:, None] * x_) ** 2, 1)
        gs[i] = (12 / math.pi) * np.mean(B * math.pi * R ** 2 / (b1 + a_) * (Qf(x0) - Qf(x1)))
    X = (u * v) ** 2 * L
    return X * gs.mean(), X * gs.std() / math.sqrt(na)


# ----------------------------------------------------------------------------- parts
def part0():
    print("=== Part 0: kernels ===")
    print("  T(0) = %.15f (exact 1/2)   T1(0) = %.2e (exact 0)   Q(0) = %.12f (exact 2 sqrt(pi) = %.12f)"
          % (T_exact(0), T1_exact(0), Q_exact(0), 2 * SQPI))
    i = 20000
    print("  dT1/dy - T at y=%.2f: %.1e" % (YG[i], (T1TAB[i + 1] - T1TAB[i - 1]) / (2 * YG[1]) - T_exact(YG[i])))
    print("  min/max T1 = %.6f / %.6f ;  T1(14) = %.1e" % (T1TAB.min(), T1TAB.max(), T1TAB[-1]))


def part1():
    print("=== Part 1: Phi_bl small-pi0 limit and quadrature convergence ===")
    rho = 7 / 3
    for p0 in [0.01, 0.03]:
        print("  pi0=%.2f  Phi_bl=%.6e   6 pi0^2 E(rho)=%.6e" % (p0, Phi_bl(p0, rho), 6 * p0 ** 2 * E_small(rho)))
    for n, k in [(8, 10), (10, 12), (12, 16)]:
        print("  n=%d k=%d : Phi_bl(0.45,1)=%.9f  Phi_bl(1.05,1)=%.9f" % (n, k, Phi_bl(0.45, 1.0, n, k), Phi_bl(1.05, 1.0, n, k)))


def part2():
    print("=== Part 2: Phi_bl vs direct MC ===")
    for u in [0.3, 0.6]:
        for L in [1000.0, 10000.0]:
            for p0 in [0.1, 0.3, 0.6, 1.0]:
                v = p0 / (u * math.sqrt(L))
                ph, se = phi_mc(c_of(u, v), L)
                print("  u=%.1f L=%6g pi0=%.2f  MC=%.4f+-%.4f  Phi_bl=%.4f" % (u, L, p0, ph, se, Phi_bl(p0, (1 - u) / u)))


def part3():
    print("=== Part 3: exact finite-L reduction vs direct MC ===")
    for u, v, L in [(0.3, 0.1, 100.0), (0.5, 0.25, 40.0), (0.15, 0.05, 400.0)]:
        f, fe = phi_finite_reduction(u, v, L)
        ph, se = phi_mc(c_of(u, v), L)
        print("  u=%.2f v=%.2f L=%g  reduction=%.4f+-%.4f  direct=%.4f+-%.4f" % (u, v, L, f, fe, ph, se))


def part4():
    print("=== Part 4: scan of Phi_bl and r_bl ===")
    rhos = [0.01, 0.05, 0.2, 0.5, 1, 2, 4, 10, 1e5]
    p0s = [0.05, 0.1, 0.2, 0.45, 0.75, 1.05, 1.4, 2.0, 3.0]
    rmax, pmin = 0.0, 1e9
    for rho in rhos:
        row = [Phi_bl(p, rho) for p in p0s]
        rmax = max(rmax, max(x / (2 - math.exp(-p * p)) for x, p in zip(row, p0s)))
        pmin = min(pmin, min(row))
        print("  rho=%7g " % rho + " ".join("%.4f" % x for x in row))
    best = (0.0, None)
    for rho in np.linspace(1.0, 4.0, 13):
        for p0 in np.linspace(0.3, 0.7, 17):
            r = Phi_bl(p0, rho) / (2 - math.exp(-p0 * p0))
            if r > best[0]:
                best = (r, (rho, p0))
    print("  coarse: max r_bl=%.4f, min Phi_bl=%.3e ; refined max r_bl=%.5f at rho=%.3f pi0=%.3f"
          % (rmax, pmin, best[0], best[1][0], best[1][1]))


def part5():
    print("=== Part 5: corner profile and sum rules ===")
    pan = [(0, 0.02), (0.02, 0.1), (0.1, 0.4), (0.4, 1.0), (1.0, 2.0), (2.0, 3.5), (3.5, 6)]
    xp, wp = np.polynomial.legendre.leggauss(12)
    rho_c = 0.002
    I0 = I1 = I2 = 0.0
    psmax = 0.0
    for a, b in pan:
        for x, w in zip(a + (b - a) * 0.5 * (xp + 1), (b - a) * 0.5 * wp):
            ps = Phi_bl(x / rho_c, rho_c, n=10, k=14)
            psmax = max(psmax, ps)
            I0 += w * (ps - 1)
            I1 += w * (ps - 1) * math.log(x)
            I2 += w * (ps - 1) ** 2
    print("  max Psi_c=%.4f ; int(Psi_c-1)=%.5f (conj. 0) ; int(Psi_c-1)ln k=%.5f (conj. sqrt(pi)/4=%.5f) ; int(Psi_c-1)^2=%.5f"
          % (psmax, I0, I1, SQPI / 4, I2))
    xq, wq = np.polynomial.legendre.leggauss(16)
    for rho in [0.25, 1.0, 4.0]:
        J = 0.0
        for a, b in [(0, 0.2), (0.2, 0.6), (0.6, 1.2), (1.2, 2.2), (2.2, 4.0), (4.0, 7.0)]:
            sc = 1 / rho if rho < 1 else 1.0
            for x, w in zip(a + (b - a) * 0.5 * (xq + 1), (b - a) * 0.5 * wq):
                J += w * sc * (Phi_bl(x * sc, rho, n=12, k=14, nmu=32) - 1)
        print("  J(rho=%.2f) = %.7f   (conj. -sqrt(pi)/8 = %.7f)" % (rho, J, -SQPI / 8))
    print("  reconstruction: -(3/2)sqrt(pi) - 12*int(Psi_c-1)ln k = %.5f ; exact -(9/2)sqrt(pi) = %.5f"
          % (-1.5 * SQPI - 12 * I1, -4.5 * SQPI))
    return I0, I1, I2


def part6(I0, I1, I2):
    print("=== Part 6: L^-1/2 coefficients of L^3 kappa_1 (formal) ===")
    xu, wu = np.polynomial.legendre.leggauss(16)
    uu, wuu = 0.5 * (xu + 1), 0.5 * wu
    xp, wp = np.polynomial.legendre.leggauss(10)
    pan = [(0, 0.1), (0.1, 0.4), (0.4, 1.0), (1.0, 2.0), (2.0, 3.5), (3.5, 6)]
    A = I2 - 2 * I0
    reg = 0.0
    for u, wu_ in zip(uu, wuu):
        rho = (1 - u) / u
        sc = 1 / rho if rho < 1 else 1.0
        K2 = 0.0
        for a, b in pan:
            for x, w in zip(a + (b - a) * 0.5 * (xp + 1), (b - a) * 0.5 * wp):
                p0 = x * sc
                f = Phi_bl(p0, rho, n=8, k=12)
                K2 += w * sc * ((f - 1) ** 2 - 2 * (f - 1) + 2 * math.exp(-p0 * p0) * f)
        reg += 24 * wu_ * u * (K2 - A / rho)
    # int f_k ln k with f_k = (Psi-1)^2 - 2(Psi-1): recompute quickly
    pan2 = [(0, 0.02), (0.02, 0.1), (0.1, 0.4), (0.4, 1.0), (1.0, 2.0), (2.0, 3.5), (3.5, 6)]
    xq, wq = np.polynomial.legendre.leggauss(12)
    B = 0.0
    for a, b in pan2:
        for x, w in zip(a + (b - a) * 0.5 * (xq + 1), (b - a) * 0.5 * wq):
            ps = Phi_bl(x / 0.002, 0.002, n=10, k=14)
            B += w * ((ps - 1) ** 2 - 2 * (ps - 1)) * math.log(x)
    clog, c0 = 6 * A, reg - 36 * A - 12 * B
    print("  c_log = %.4f   c_0 = %.3f" % (clog, c0))
    for L in [100, 300, 1e3, 1e4, 1e6]:
        print("  L=%g : -3 + (c_log ln L + c_0)/sqrt(L) = %.4f" % (L, -3 + (clog * math.log(L) + c0) / math.sqrt(L)))


if __name__ == "__main__":
    t0 = time.time()
    part0()
    part1()
    part2()
    part3()
    part4()
    I0, I1, I2 = part5()
    part6(I0, I1, I2)
    print("total %.1fs" % (time.time() - t0))
