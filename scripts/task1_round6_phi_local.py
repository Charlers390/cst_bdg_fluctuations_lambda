"""Task 1, round 6: proof ingredients and numerical verification of  L^2 Psi'(c) -> 1  (numpy only).

    python -B task1_round6_phi_local.py            # exact/quadrature checks (~2-3 min)
    python -B task1_round6_phi_local.py --mc 120   # + direct Monte Carlo of the local density at c=(0,1/4)

Units: diamond M = {|t|+|x| <= 1/2} (tau_M = 1); volume fractions u = (X^2)^2; c = (t_c, r_c e_x).
P = c - q_-, F = q_+ - c; V_- = (P^2)^2, V_+ = (F^2)^2.

Exact reduction (report Sec. 4.6): with a in I(q_-,c), b in I(c,q_+), X = b - a = tau*n (n in H^3),
    rho_c(u) = (6/pi) u S(tau),  S(tau) = int_{H^3} w(tau,n) dmu(n),  u = tau^4,
    phi(c) = L^2 Psi'(c) = (6/pi) int_0^oo t H0'(t) S((t/L)^{1/4}) dt,
w = allowed fraction of I(0,X).  In hyperbolic polar coordinates about o = (1,0):  X = y k + (tau^2/4y) kbar,
    S(tau) = int dOmega int_{tau/2}^oo (y^2/tau^2 - 1/2 + tau^2/(16 y^2)) w dy/y.
Null-needle limit: w -> omega(y) = int_0^1 6s(1-s) 1[s y < alpha] 1[(1-s) y < beta] ds,
alpha = P^2/(2 P.k), beta = F^2/(2 F.k).  Then
    S(tau) = Abar/tau^2 + 2 pi ln tau + Bbar + b tau^2 + O(tau^4),   Bbar = B_omega + D0,
and the BDG sum rules give phi(c) = 1 + O(1/L).
"""
import math
import sys
import time

import numpy as np


def gl_nodes(a, b, n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


class Geo:
    def __init__(s, tc, rc):
        s.P0 = tc + 0.5; s.F0 = 0.5 - tc; s.r = rc
        s.P2 = s.P0 ** 2 - rc ** 2; s.F2 = s.F0 ** 2 - rc ** 2
        s.VV = (s.P2 * s.F2) ** 2

    def dirs(s, ct):
        st = math.sqrt(max(0.0, 1 - ct * ct))
        return s.P0 - s.r * ct, s.P0 + s.r * ct, s.F0 + s.r * ct, s.F0 - s.r * ct, s.r * st


def omega(y, al, be):
    G = lambda s: 3 * s * s - 2 * s ** 3
    return G(min(1.0, al / y)) - G(max(0.0, 1 - be / y))


# ------------------------------------------------------------------ tau^2 coefficient of w (analytic)
def _M2(level, kappa, c0f, c2, nt=24):
    if not (0 < level < 1):
        return 0.0
    tn, tw = gl_nodes(0, 1 - level, nt); tn2, tw2 = gl_nodes(1 - level, 1, nt)
    t = np.concatenate([tn, tn2]); wt = np.concatenate([tw, tw2])
    R2 = 4 * np.minimum(t * level, (1 - t) * (1 - level))
    vol = 2 * np.pi * np.sum(wt * (c0f(t) * R2 / 2 + c2 * R2 ** 2 / 4))
    lev = 4 * np.pi * kappa ** 2 * (level * (1 - level) ** 3 - (1 - level) * level ** 3) / 3
    return (3 / np.pi) * (vol + lev)


def omega1(y, Pk, Pkb, Fk, Fkb, rs, P2, F2):
    """lim (w - omega)/tau^2 away from the crossing set alpha'+beta' = 1."""
    al = P2 / (2 * y * Pk); be = F2 / (2 * y * Fk)
    if al + be <= 1:
        return 0.0
    mP = _M2(al, rs / (2 * y * Pk), lambda t: al * t / (2 * y * Pk) - t * Pkb / (4 * y * y * Pk), -1 / (8 * y * Pk))
    mF = _M2(1 - be, rs / (2 * y * Fk), lambda t: -(be * (1 - t) / (2 * y * Fk) - (1 - t) * Fkb / (4 * y * y * Fk)), 1 / (8 * y * Fk))
    return mP - mF


def local_coefficients(geo, nct=48, ny=24):
    """Abar, B_omega, D0 = (regular part) + (crossing layer)."""
    ct, wct = gl_nodes(-1, 1, nct)
    A = Bo = reg = lay = 0.0
    for c_, wc in zip(ct, wct):
        Pk, Pkb, Fk, Fkb, rs = geo.dirs(c_)
        al = geo.P2 / (2 * Pk); be = geo.F2 / (2 * Fk); y0 = min(al, be); s0 = al / (al + be)
        A += 2 * np.pi * wc * (3 * be ** 2 * (-s0 - math.log1p(-s0)) + 3 * al ** 2 * (-math.log(s0) - (1 - s0)))
        acc = 0.0
        for a_, b_ in [(y0, max(al, be)), (max(al, be), al + be)]:
            if b_ > a_:
                yn, yw = gl_nodes(a_, b_, 24)
                acc += sum(wy * omega(y, al, be) / y for y, wy in zip(yn, yw))
        Bo += 2 * np.pi * wc * (-0.5) * (math.log(2 * y0) + acc)
        acc = 0.0
        for a_, b_ in [(min(al, be), max(al, be)), (max(al, be), al + be)]:
            yn, yw = gl_nodes(a_, b_, ny)
            acc += sum(wy * y * omega1(y, Pk, Pkb, Fk, Fkb, rs, geo.P2, geo.F2) for y, wy in zip(yn, yw))
        reg += 2 * np.pi * wc * acc
        Y0 = al + be; kap = rs / (2 * Y0 * Pk) + rs / (2 * Y0 * Fk)
        lay += 2 * np.pi * wc * 2 * Y0 ** 2 * kap ** 2 * s0 ** 2 * (1 - s0) ** 2
    return A, Bo, reg, lay


def b_omega(geo, nct=64):
    """tau^2 coefficient of S_omega(tau)."""
    ct, wct = gl_nodes(-1, 1, nct); tot = 0.0
    for c_, wc in zip(ct, wct):
        Pk, Pkb, Fk, Fkb, rs = geo.dirs(c_)
        al = geo.P2 / (2 * Pk); be = geo.F2 / (2 * Fk); y0 = min(al, be); acc = 0.0
        for a_, b_ in [(y0, max(al, be)), (max(al, be), al + be)]:
            if b_ > a_:
                yn, yw = gl_nodes(a_, b_, 40)
                acc += sum(wy * omega(y, al, be) / y ** 3 for y, wy in zip(yn, yw))
        tot += 2 * np.pi * wc * (acc - 1 / (2 * y0 * y0)) / 16
    return tot


# ------------------------------------------------------------------ finite-tau allowed fraction (exact in rho)
X2, W2 = np.polynomial.legendre.leggauss(2)


def _quad_roots(a, b, c):
    out = np.full(a.shape + (2,), np.nan)
    lin = np.abs(c) < 1e-300
    with np.errstate(all='ignore'):
        disc = b * b - 4 * a * c
        sq = np.sqrt(np.where(disc >= 0, disc, np.nan))
        out[..., 0] = np.where(lin, -a / b, (-b + sq) / (2 * c)); out[..., 1] = np.where(lin, np.nan, (-b - sq) / (2 * c))
    return out


def _make_tp(nt=96, nphi=64):
    t, wt = gl_nodes(0, 1, nt); ph, wph = gl_nodes(0, np.pi, nphi)
    T, PH = np.meshgrid(t, ph, indexing="ij")
    return T.ravel(), np.cos(PH).ravel(), (np.outer(wt, wph) * 2).ravel()


TP = _make_tp()


def w_exact(tau, y, Pk, Pkb, Fk, Fkb, rs, P2, F2):
    T, CPh, Wtp = TP
    t = T; tp = 1 - t; rmax = 2 * np.sqrt(t * tp)
    AP = 2 * y * Pk - t * tau ** 2; AF = 2 * y * Fk - tp * tau ** 2
    hi = (np.ones_like(t), np.zeros_like(t), -1 / (4 * tp)); lo = (np.zeros_like(t), np.zeros_like(t), 1 / (4 * t))
    sP = ((P2 - t * tau ** 2 * Pkb / (2 * y)) / AP, tau * rs * CPh / AP, -tau ** 2 / 4 / AP)
    sF = (1 - (F2 - tp * tau ** 2 * Fkb / (2 * y)) / AF, -tau * rs * CPh / AF, tau ** 2 / 4 / AF)
    R = [np.zeros_like(t)[:, None], rmax[:, None]]
    for A, B in [(hi, sP), (lo, sF), (sP, lo), (sP, sF), (hi, sF), (hi, lo)]:
        rr = _quad_roots(A[0] - B[0], A[1] - B[1], A[2] - B[2])
        R.append(np.where((rr > 0) & (rr < rmax[:, None]), rr, rmax[:, None]))
    br = np.sort(np.concatenate(R, axis=1), axis=1)
    a_ = br[:, :-1]; b_ = br[:, 1:]; mid = 0.5 * (a_ + b_); half = 0.5 * (b_ - a_)
    tot = np.zeros_like(t)
    for xg, wg in zip(X2, W2):
        rho = mid + half * xg
        ev = lambda Q: Q[0][:, None] + Q[1][:, None] * rho + Q[2][:, None] * rho ** 2
        tot += np.sum(half * wg * rho * np.clip(np.minimum(ev(hi), ev(sP)) - np.maximum(ev(lo), ev(sF)), 0, None), axis=1)
    return (3 / np.pi) * np.sum(Wtp * tot)


def D_finite(geo, tau, nct=24, ny=20):
    """S(tau) - S_omega(tau), with validity guard (w = 1 at y_lo and w = 0 at y_hi)."""
    ct, wct = gl_nodes(-1, 1, nct); tot = 0.0; ok = True
    for c_, wc in zip(ct, wct):
        Pk, Pkb, Fk, Fkb, rs = geo.dirs(c_)
        al = geo.P2 / (2 * Pk); be = geo.F2 / (2 * Fk); ylo = 0.5 * min(al, be); yhi = al + be + 0.15
        ok &= abs(w_exact(tau, ylo, Pk, Pkb, Fk, Fkb, rs, geo.P2, geo.F2) - 1) < 1e-9
        ok &= w_exact(tau, yhi, Pk, Pkb, Fk, Fkb, rs, geo.P2, geo.F2) < 1e-12
        acc = 0.0
        for a_, b_ in zip([ylo, min(al, be), max(al, be), al + be], [min(al, be), max(al, be), al + be, yhi]):
            yn, yw = gl_nodes(a_, b_, ny)
            for y, wy in zip(yn, yw):
                d = w_exact(tau, y, Pk, Pkb, Fk, Fkb, rs, geo.P2, geo.F2) - w_exact(0.0, y, Pk, Pkb, Fk, Fkb, rs, geo.P2, geo.F2)
                acc += wy * (y * y / tau ** 2 - 0.5 + tau ** 2 / (16 * y * y)) * d / y
        tot += 2 * np.pi * wc * acc
    return tot, ok


# ------------------------------------------------------------------ checks
def check_global_a():
    tot = 0.0
    tn, tw = gl_nodes(-0.5, 0.5, 80)
    for t, wt in zip(tn, tw):
        rn, rw = gl_nodes(0, 0.5 - abs(t), 48)
        for r, wr in zip(rn, rw):
            g = Geo(t, r); ct, wct = gl_nodes(-1, 1, 96)
            P0, F0 = g.P0, g.F0
            al = g.P2 / (2 * (P0 - r * ct)); be = g.F2 / (2 * (F0 + r * ct)); s0 = al / (al + be)
            A = 2 * np.pi * np.sum(wct * (3 * be ** 2 * (-s0 - np.log1p(-s0)) + 3 * al ** 2 * (-np.log(s0) - (1 - s0))))
            tot += wt * wr * 4 * np.pi * r * r * A
    val = (6 / np.pi) * tot / (np.pi / 24)
    print("[numeric] int_M a(c) dc = %.8f   (global density coefficient 1/2)" % val)


def check_beta():
    print("[numeric] local u-coefficient beta(c) = (6/pi)(B_omega + D0) vs  -3 ln(V_- V_+) - 14:")
    for tc, rc in [(0, 0), (0.25, 0), (0, 0.25), (0.3, 0.15), (-0.2, 0.1), (0.4, 0.05)]:
        g = Geo(tc, rc); A, Bo, reg, lay = local_coefficients(g)
        beta = 6 / np.pi * (Bo + reg + lay)
        print("   c=(%5.2f,%4.2f)  a=%.6f  beta=%.10f  residual=%+.1e   (crossing layer %.6f)"
              % (tc, rc, 6 / np.pi * A, beta, beta + 3 * math.log(g.VV) + 14, lay))


def check_D(tc=0.0, rc=0.25):
    g = Geo(tc, rc); A, Bo, reg, lay = local_coefficients(g); D0 = reg + lay
    print("[numeric] c=(%.2f,%.2f): D0 (analytic limit) = %.6f ; finite-tau D(tau) and (D-D0)/tau^2:" % (tc, rc, D0))
    for tau in (0.06, 0.09, 0.12, 0.15):
        d, ok = D_finite(g, tau)
        print("   tau=%.2f  D=%.6f  (D-D0)/tau^2=%.4f  valid=%s" % (tau, d, (d - D0) / tau ** 2, ok))
    print("   b_omega = %.4f" % b_omega(g))


def mc_density(seconds, tc=0.0, rc=0.25):
    rng = np.random.default_rng()

    def diamond(n):
        out, got = [], 0
        while got < n:
            m = int((n - got) * 1.9) + 100
            r = rng.uniform(0, 0.5, m); r = r[rng.uniform(0, 1 / 27, m) < r * r * (1 - 2 * r)]
            v = rng.normal(size=(len(r), 3)); v /= np.linalg.norm(v, axis=1)[:, None]
            t = rng.uniform(-1, 1, len(r)) * (0.5 - r)
            out.append(np.column_stack([t, v * r[:, None]])); got += len(r)
        return np.vstack(out)[:n]

    def t2(a, b):
        d = b - a
        return d[..., 0] ** 2 - np.sum(d[..., 1:] ** 2, axis=-1)

    def boost(n, s):
        n0 = n[0]; nv = n[1:]; s0 = s[:, 0]; sv = s[:, 1:]; dot = sv @ nv
        return np.column_stack([n0 * s0 + dot, sv + np.outer(s0, nv) + np.outer(dot / (1 + n0), nv)])

    def sub(p, q, n):
        tau = math.sqrt(t2(p, q)); return (p + q) / 2 + tau * boost((q - p) / tau, diamond(n))

    bot = np.array([-0.5, 0, 0, 0.]); top = np.array([0.5, 0, 0, 0.]); c = np.array([tc, rc, 0, 0.])
    g = Geo(tc, rc); A, Bo, reg, lay = local_coefficients(g)
    a = 6 / np.pi * A; beta = 6 / np.pi * (Bo + reg + lay)
    d1, _ = D_finite(g, 0.06); d2, _ = D_finite(g, 0.12); b = b_omega(g) + (d2 - d1) / (0.12 ** 2 - 0.06 ** 2)
    xs = np.array([3e-4, 1e-3, 3e-3, 1e-2]); cnt = np.zeros(len(xs)); N = 0; t0 = time.time()
    while time.time() - t0 < seconds:
        u = t2(sub(bot, c, 2_000_000), sub(c, top, 2_000_000)) ** 2
        cnt += (u[:, None] <= xs[None, :]).sum(0); N += 2_000_000
    print("[diagnostic] MC of the local density at c=(%.2f,%.2f), N=%.2e:" % (tc, rc, N))
    for x, k in zip(xs, cnt):
        G = g.VV * k / N; se = g.VV * math.sqrt(k) / N
        R = (G - (2 / 3) * a * x ** 1.5 - 1.5 * x * x * math.log(x)) / x ** 2
        th = beta / 2 - 0.75 + 12 / (5 * np.pi) * b * math.sqrt(x)
        print("   x=%.0e  R_MC=%.4f +- %.4f   R_theory=%.4f" % (x, R, se / x ** 2, th))


if __name__ == "__main__":
    check_global_a()
    check_beta()
    check_D()
    if "--mc" in sys.argv:
        mc_density(float(sys.argv[sys.argv.index("--mc") + 1]))
