"""Independent ordered-pair Monte Carlo with paired finite differences and block SE."""
import argparse
import math
from pathlib import Path

import numpy as np
from task1_isolated_diagram_push import Scan, boost_apply, prec, tau2

CLASSES = [(0, 0), (1, 0), (0, 1), (2, 0), (0, 2), (1, 1)]
EPS = [1., .5, .1]
LS = np.array([.03, .06, .15, .3])
EXTRAP = np.array([np.prod(-np.delete(LS, i) / (L - np.delete(LS, i)))
                   for i, L in enumerate(LS)])


def tip(n, rng, power=0):
    # Sorted null coordinates x,y=x*r with density proportional to (xy)^power.
    x = rng.random(n) ** (1 / (4 + 2 * power))
    r = rng.beta(power + 1, 3, n)
    v = rng.normal(size=(n, 3))
    v /= np.linalg.norm(v, axis=1)[:, None]
    return np.column_stack((x * (1 + r) / 2, (x * (1 - r) / 2)[:, None] * v))


def pairs(n, rng):
    top = np.array([1., 0, 0, 0])
    span = tip(n, rng, 2)
    a = top - span
    return a, a + transform(span, tip(n, rng)[:, None])[:, 0]


def transform(span, points):
    tau = np.sqrt(span[:, 0] ** 2 - np.sum(span[:, 1:] ** 2, axis=1))
    return tau[:, None, None] * boost_apply(span / tau[:, None], points)


def block(n, rng, scan, inner):
    a, b = pairs(n, rng)
    c, d = pairs(n, rng)
    u, w = tau2(a, b) ** 2, tau2(c, d) ** 2
    m = (prec(a, c) & prec(c, b)).astype(int) + (prec(a, d) & prec(d, b))
    h = (prec(c, a) & prec(a, d)).astype(int) + (prec(c, b) & prec(b, d))
    use = prec(a, d) & prec(c, b)
    # Probe the smaller interval. Factorial powers remove the binomial noise bias.
    start, end, other, upper = [np.where((u < w)[:, None], x, y)[use]
                                for x, y in [(a, c), (b, d), (c, a), (d, b)]]
    zz = start[:, None] + transform(end - start, tip(len(end)*inner, rng).reshape(-1, inner, 4))
    hits = (prec(other[:, None], zz) & prec(zz, upper[:, None])).sum(axis=1)
    vpow = np.ones((sum(use), inner+1))
    for k in range(1, inner+1):
        vpow[:, k] = (vpow[:, k-1] * np.minimum(u,w)[use] *
                      (hits-k+1) / (inner-k+1))
    v, vv = np.zeros(n), np.zeros(n)
    v[use], vv[use] = vpow[:, 1], vpow[:, 2]
    weights = np.array([u*u, u*w, w*w, v*u, v*w, vv]).T
    moments = [weights[(m == i) & (h == j)].sum(axis=0) / (400*n) for i,j in CLASSES]
    u,w,m,h = u[use],w[use],m[use],h[use]
    out = []
    for e in EPS:
        Q = np.array([scan.QT[i,e] for i in range(3)])
        f, g = Q[:,0,0], Q[:,1,0]
        zero = f[m]*f[h] - f[0]**2
        first = (u*(g[m]*f[h]-g[0]*f[0]) + w*(f[m]*g[h]-g[0]*f[0])
                 + e*vpow[:,1]*g[m]*g[h])
        values = []
        for L in LS:
            def derivatives(idx, arg):
                return sum(Q[idx,:,j]*(L*arg[:,None])**j for j in range(4))
            a1, a2 = derivatives(m,u), derivatives(h,w)
            base = (np.polynomial.polynomial.polyval(L*u, Q[0,0])
                    * np.polynomial.polynomial.polyval(L*w, Q[0,0]))
            coeff = np.array([(e*L)**k/math.factorial(k) for k in range(inner+1)])
            joint = np.exp(-L*(u+w))*((vpow*a1*a2) @ coeff - base)
            values.append(np.sum(joint-zero-L*first) * 1764/(n*L**2))
        out.extend(values + [EXTRAP @ values])
    return np.r_[np.ravel(moments), out]


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--blocks', type=int, default=4096)
    p.add_argument('--size', type=int, default=8192)
    p.add_argument('--seed', type=int, default=305914)
    p.add_argument('--inner', type=int, default=12)
    args = p.parse_args()
    assert args.blocks >= 2 and args.size > 0 and args.inner >= 2
    scan = Scan(LS, EPS, args.inner)
    rng = np.random.default_rng(args.seed)
    blocks = np.array([block(args.size, rng, scan, args.inner) for _ in range(args.blocks)])
    mean, se = blocks.mean(axis=0), blocks.std(axis=0, ddof=1)/np.sqrt(len(blocks))
    print('N', args.size*args.blocks, 'seed', args.seed, 'blocks', args.blocks, 'inner', args.inner)
    for i, case in enumerate(CLASSES):
        print(case, ' '.join('%.10g+/-%.4g' % r for r in zip(mean[6*i:6*i+6], se[6*i:6*i+6])))
    for i, e in enumerate(EPS):
        s = slice(36+5*i,41+5*i)
        print('D/C',e,' '.join('%.8g+/-%.4g'%r for r in zip(mean[s],se[s])))
    csv = Path(__file__).resolve().parents[1] / 'data/task1_k2_moments.csv'
    if csv.exists():
        import csv as csvlib
        with csv.open(encoding='utf-8') as f:
            exact = {(int(r['m1']),int(r['m2']),r['moment']):float(r['value'])
                     for r in csvlib.DictReader(f)}
        z = [(abs(mean[6*i+j] - exact[a,b,k])/se[6*i+j], (a,b,k))
             for i,(a,b) in enumerate(CLASSES)
             for j,k in enumerate(('U11','U12','U22','VU1','VU2','VV'))]
        print('max moment |z|', max(z))
        assert max(z)[0] < 3


if __name__ == '__main__':
    main()
