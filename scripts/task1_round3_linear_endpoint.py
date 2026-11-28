"""Task 1, round 3: exact epsilon-linear endpoint term of the isolated diagram J6c (flat 4D diamond).

numpy + fractions only. Does not import project code.
    python -B task1_round3_linear_endpoint.py          (about 1 minute)
    python -B task1_round3_linear_endpoint.py --mc     (adds the boundary-layer and Psi' Monte Carlo checks)

Notation (as in cst_bdg_02 and task1_isolated_diagram_push.py): unit-volume diamond, L = eps*Nbar,
K = J6c / (a^2 eps^3 Nbar^4), C = 1/705600, H0(t) = E b(Pois(t)) = e^-t (-1 + 9t - 8t^2 + 4t^3/3).

Claim A (exact representation). dK/d(eps) at eps = 0 is
    E1(L) = -(4/L) * [ I_main(L) - I_bdry(L) ],
    I_main(L) = int_0^1 P(u) u H0'(L u) du          (P = ordered-pair volume density, int P = 1/20)
    I_bdry(L) = int dc exp(-L V+(c)) Psi'(c),  Psi'(c) = int_{a<c<b} H0'(L vol I(a,b)).
  Steps: H_m = H0 + m eps H0' + O(eps^2); pair-swap and time-reversal symmetry give the factor 4;
  Fubini over the inner endpoint c; the exact finite-diamond identity
  int_{d>c} H0(L vol I(c,d)) dd = -(1 - exp(-L V+(c))) / L.
Claim B (exact asymptotics of the main term), from the BDG sum rules
    int t^{-1/2} H0 = int t^{1/2} H0 = int H0 = 0,  int t H0 = 1,
    int ln t H0 = -1/3,  int t^{1/2} ln t H0 = sqrt(pi)/3,  int t ln t H0 = 14/3 - gamma:
    L^2 I_main(L) = 1 - (9 sqrt(pi)/2) L^{-1/2} + (6 ln L - 3 + 6 gamma) L^{-1} + O(L^{-3/2} ln L).
Claim C (boundary layer). If L^2 |Psi'(c)| <= C_Psi uniformly (Theorem 3.7 in the project; numerically
  sup ~ 1.03), then I_bdry(L) <= C_Psi L^{-2} int exp(-L V+) dc = O(L^{-5/2}).
Consequence: E1(L) = -4 L^{-3} (1 + O(L^{-1/2})), i.e. the epsilon-linear Endpt coefficient is
  -4 a^2 eps Nbar = -(32/3) eps Nbar asymptotically (project bound: 2704.27 eps Nbar).
"""
import math
import sys
from fractions import Fraction as Fr

import numpy as np

B = [-1, 9, -16, 8]
GAMMA = 0.57721566490153286
XG, WG = np.polynomial.legendre.leggauss(80)


def gl(f, a, b):
    x = 0.5 * (b - a) * XG + 0.5 * (b + a)
    return 0.5 * (b - a) * np.sum(WG * f(x))


def glx(f, a, b, k=120):
    pts = [a] + list(a + (b - a) * np.logspace(-14, 0, k))
    return sum(gl(f, lo, hi) for lo, hi in zip(pts[:-1], pts[1:]))


P = lambda u: 1 / (2 * np.sqrt(u)) + 14 + 3 * np.log(u) + 9 * np.sqrt(u) * np.log(u) - 14 * u + 3 * u * np.log(u) - u ** 1.5 / 2
H0 = lambda t: np.exp(-t) * (-1 + 9 * t - 8 * t ** 2 + 4 * t ** 3 / 3)
H0p = lambda t: np.exp(-t) * (10 - 25 * t + 12 * t ** 2 - 4 * t ** 3 / 3)


def I_main(L):
    return glx(lambda x: 2 * x * P(x * x) * x * x * H0p(L * x * x), 0, 1)


def exact_sum_rules():
    # Gamma(k+3/2)/k! = sqrt(pi) * c_k ; Gamma(k+1/2)/k! = sqrt(pi) * d_k ; digamma differences are rational
    c = [Fr(1, 2), Fr(3, 4), Fr(15, 16), Fr(35, 32)]
    d = [Fr(1), Fr(1, 2), Fr(3, 8), Fr(5, 16)]
    harm_half = [Fr(0), Fr(2, 3), Fr(2, 3) + Fr(2, 5), Fr(2, 3) + Fr(2, 5) + Fr(2, 7)]   # psi(k+3/2) - psi(3/2)
    harm_int = [Fr(0), Fr(1, 2), Fr(1, 2) + Fr(1, 3), Fr(1, 2) + Fr(1, 3) + Fr(1, 4)]   # psi(k+2) - psi(2)
    harm1 = [Fr(0), Fr(1), Fr(3, 2), Fr(11, 6)]                                          # psi(k+1) + gamma
    out = {
        "int t^-1/2 H0 / sqrt(pi)": sum(b * x for b, x in zip(B, d)),
        "int t^1/2 H0 / sqrt(pi)": sum(b * x for b, x in zip(B, c)),
        "int H0": sum(B),
        "int t H0": sum(b * (k + 1) for k, b in enumerate(B)),
        "int ln t H0 (gamma part cancels)": sum(b * h for b, h in zip(B, harm1)),
        "int t^1/2 ln t H0 / sqrt(pi)": sum(b * x * h for b, x, h in zip(B, c, harm_half)),
        "int t ln t H0 + gamma": sum(b * (k + 1) * (1 + h) for k, (b, h) in enumerate(zip(B, harm_int))),
    }
    expect = {"int t^-1/2 H0 / sqrt(pi)": 0, "int t^1/2 H0 / sqrt(pi)": 0, "int H0": 0, "int t H0": 1,
              "int ln t H0 (gamma part cancels)": Fr(-1, 3), "int t^1/2 ln t H0 / sqrt(pi)": Fr(1, 3),
              "int t ln t H0 + gamma": Fr(14, 3)}
    ok = True
    for k, v in out.items():
        good = v == expect[k]
        ok &= good
        print("[exact] %-34s = %-6s %s" % (k, v, "PASS" if good else "FAIL"))
    return ok


def expansion_check():
    c_half = -4.5 * math.sqrt(math.pi)
    c_one = -3 + 6 * GAMMA
    print("[numeric] L, L^2 I_main (quadrature), 3-term expansion, L^3 * (-4 I_main / L)")
    for L in [10, 100, 1e3, 1e4, 1e5, 1e6]:
        q = L * L * I_main(L)
        ap = 1 + c_half / math.sqrt(L) + (6 * math.log(L) + c_one) / L
        print("   %8g  %.9f  %.9f  %8.4f" % (L, q, ap, -4 * q))


# ------------------------------------------------------------------ optional Monte Carlo checks
RNG = np.random.default_rng(11)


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


def mc_boundary(rounds=40):
    Ls = [10, 20, 30, 50, 100]
    acc = np.zeros(len(Ls)); acc2 = np.zeros(len(Ls)); n = 0
    top = np.array([0.5, 0, 0, 0.0])
    for _ in range(rounds):
        a, b, c = diamond(400_000), diamond(400_000), diamond(400_000)
        ok = prec(a, c) & prec(c, b)
        u = tau2(a[ok], b[ok]) ** 2; vp = tau2(c[ok], top[None]) ** 2
        for i, L in enumerate(Ls):
            h = np.exp(-L * vp) * H0p(L * u); acc[i] += h.sum(); acc2[i] += (h * h).sum()
        n += 400_000
    C = 1 / 705600
    print("[MC] L, I_bdry +- se, E1/C = -4(I_main - I_bdry)/(L C)")
    for i, L in enumerate(Ls):
        m = acc[i] / n; se = math.sqrt(max(acc2[i] / n - m * m, 0) / n)
        print("   %4g  %.4e +- %.1e   %10.4f" % (L, m, se, -4 * (I_main(L) - m) / L / C))


if __name__ == "__main__":
    ok = exact_sum_rules()
    expansion_check()
    if "--mc" in sys.argv:
        mc_boundary()
    print("ALL EXACT CHECKS PASSED" if ok else "EXACT CHECK FAILED")
