"""Monte Carlo validation for R5: 3rd-order moments (>=10^7 samples), K3 extrapolation, and K'''' pointwise bound."""
import argparse
import csv
import math
from math import comb
from pathlib import Path
import numpy as np

from task1_isolated_diagram_push import Scan
from task1_k2_mc import CLASSES, EPS, pairs, prec, tau2, tip, transform
from task1_k2_third_mc import marked_process, probes

LS_K3 = np.array([0.05, 0.10, 0.20, 0.40])
EXTRAP_K3 = np.array([np.prod(-np.delete(LS_K3, i) / (L - np.delete(LS_K3, i)))
                      for i, L in enumerate(LS_K3)])
MOMENT_NAMES = ('U111', 'U112', 'U122', 'U222', 'VU11', 'VU12', 'VU22', 'VVU1', 'VVU2', 'VVV')
TIMES_K4 = (0.5, 1.0, 1.5, 2.0, 2.5)


def differences_order4(e):
    table = np.zeros((3, 5, 5))
    for order in range(5):
        b = np.diff(np.array([-1, 9, -16, 8] + [0] * 11), n=order)
        for m in range(3):
            for k in range(m + 1):
                table[m, order] += comb(m, k) * (e**k) * ((1 - e)**(m - k)) * b[k:k + 5]
    return table


def block_moments_and_k3(n, rng, scan, inner):
    a, b = pairs(n, rng)
    c, d = pairs(n, rng)
    u, w = tau2(a, b)**2, tau2(c, d)**2
    m = (prec(a, c) & prec(c, b)).astype(int) + (prec(a, d) & prec(d, b))
    h = (prec(c, a) & prec(a, d)).astype(int) + (prec(c, b) & prec(b, d))
    use = prec(a, d) & prec(c, b)

    start, end, other, upper = [np.where((u < w)[:, None], x, y)[use]
                                for x, y in [(a, c), (b, d), (c, a), (d, b)]]
    zz = start[:, None] + transform(end - start, tip(len(end) * inner, rng).reshape(-1, inner, 4))
    hits = (prec(other[:, None], zz) & prec(zz, upper[:, None])).sum(axis=1)
    vpow = np.ones((int(np.sum(use)), inner + 1))
    umin = np.minimum(u, w)[use]
    for k in range(1, inner + 1):
        vpow[:, k] = vpow[:, k - 1] * umin * (hits - k + 1) / (inner - k + 1)

    v1 = np.zeros(n); v1[use] = vpow[:, 1]
    v2 = np.zeros(n); v2[use] = vpow[:, 2]
    v3 = np.zeros(n); v3[use] = vpow[:, 3]
    weights = np.array([
        u * u * u, u * u * w, u * w * w, w * w * w,
        v1 * u * u, v1 * u * w, v1 * w * w,
        v2 * u, v2 * w, v3,
    ]).T
    moments = [weights[(m == i) & (h == j)].sum(axis=0) / (400 * n) for i, j in CLASSES]

    u_u, w_u, m_u, h_u = u[use], w[use], m[use], h[use]
    out = []
    for e in EPS:
        Q = np.array([scan.QT[i, e] for i in range(3)])
        f, g, hh = Q[:, 0, 0], Q[:, 1, 0], Q[:, 2, 0]
        zero = f[m_u] * f[h_u] - f[0]**2
        first = (u_u * (g[m_u] * f[h_u] - g[0] * f[0])
                 + w_u * (f[m_u] * g[h_u] - g[0] * f[0])
                 + e * vpow[:, 1] * g[m_u] * g[h_u])
        second = (0.5 * u_u**2 * (hh[m_u] * f[h_u] - hh[0] * f[0])
                  + 0.5 * w_u**2 * (f[m_u] * hh[h_u] - hh[0] * f[0])
                  + u_u * w_u * (g[m_u] * g[h_u] - g[0]**2)
                  + e * vpow[:, 1] * (u_u * hh[m_u] * g[h_u] + w_u * g[m_u] * hh[h_u])
                  + 0.5 * (e**2) * vpow[:, 2] * hh[m_u] * hh[h_u])
        vals = []
        for L_val in LS_K3:
            def derivs(idx, arg):
                return sum(Q[idx, :, j] * (L_val * arg[:, None])**j for j in range(4))
            a1, a2 = derivs(m_u, u_u), derivs(h_u, w_u)
            base = (np.polynomial.polynomial.polyval(L_val * u_u, Q[0, 0])
                    * np.polynomial.polynomial.polyval(L_val * w_u, Q[0, 0]))
            coeff = np.array([(e * L_val)**k / math.factorial(k) for k in range(inner + 1)])
            joint = np.exp(-L_val * (u_u + w_u)) * ((vpow * a1 * a2) @ coeff - base)
            vals.append(np.sum(joint - zero - L_val * first - (L_val**2) * second) * 1764 / (n * L_val**3))
        out.extend(vals + [float(EXTRAP_K3 @ vals)])
    return np.r_[np.ravel(moments), out]


def block_k4(size, rng, tables):
    a, b = pairs(size, rng)
    c, d = pairs(size, rng)
    active = prec(a, d) & prec(c, b)
    a, b, c, d = (x[active] for x in (a, b, c, d))
    u, w = tau2(a, b)**2, tau2(c, d)**2
    m = (prec(a, c) & prec(c, b)).astype(int) + (prec(a, d) & prec(d, b))
    h = (prec(c, a) & prec(a, d)).astype(int) + (prec(c, b) & prec(b, d))
    n = len(u)
    start, end, lo, hi = [np.where((u < w)[:, None], x, y)
                          for x, y in [(a, c), (b, d), (c, a), (d, b)]]
    inner = 10
    hits = probes(start, end, lo, hi, np.repeat(np.arange(n), inner), rng).reshape(n, inner).sum(axis=1)
    vp = [np.ones(n)]
    for k in range(4):
        vp.append(vp[-1] * np.minimum(u, w) * (hits - k) / (inner - k))
    out = np.empty((len(EPS), len(TIMES_K4)))
    for ti, t in enumerate(TIMES_K4):
        n1, id1, mark1 = marked_process(t, u, a, b, c, d, rng)
        n2, id2, mark2 = marked_process(t, w, c, d, a, b, rng)
        for ei, e in enumerate(EPS):
            nj = n2 - np.bincount(id2[mark2 < e], minlength=n) + np.bincount(id1[mark1 < e], minlength=n)
            f = tables[ei]
            one = f[m, :, np.minimum(n1, 4)]
            two = f[h, :, np.minimum(nj, 4)]
            base1 = f[0, :, np.minimum(n1, 4)]
            base2 = f[0, :, np.minimum(n2, 4)]
            total = 0.0
            for k in range(5):
                for i in range(5 - k):
                    j = 4 - k - i
                    product = one[:, i + k] * two[:, j + k]
                    if k == 0:
                        product -= base1[:, i] * base2[:, j]
                    total += comb(4, k) * comb(4 - k, i) * np.sum((u**i) * (w**j) * (e**k) * vp[k] * product)
            out[ei, ti] = total * 1764 / (size * e)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--blocks', type=int, default=1280)
    p.add_argument('--size', type=int, default=8192)
    p.add_argument('--seed', type=int, default=20261125)
    p.add_argument('--inner', type=int, default=12)
    p.add_argument('--k4-blocks', type=int, default=256)
    p.add_argument('--skip-k4', action='store_true')
    args = p.parse_args()

    scan = Scan(LS_K3, EPS, args.inner)
    rng = np.random.default_rng(args.seed)
    blocks = np.array([block_moments_and_k3(args.size, rng, scan, args.inner) for _ in range(args.blocks)])
    mean, se = blocks.mean(axis=0), blocks.std(axis=0, ddof=1) / np.sqrt(len(blocks))
    print(f'=== R5 Moments & K3 Extrapolation (N={args.size * args.blocks}, blocks={args.blocks}, seed={args.seed}) ===')

    csv_path = Path(__file__).resolve().parents[1] / 'data/task1_k3_moments.csv'
    exact_vals = {}
    if csv_path.exists():
        with csv_path.open(encoding='utf-8') as f:
            for r in csv.DictReader(f):
                if r['value']:
                    exact_vals[int(r['m1']), int(r['m2']), r['moment']] = float(r['value'])

    from task1_round4_weighted_moments import M as M_exact
    N_tot = args.size * args.blocks
    NAME_POW = {
        'U111': (3, 0, 0), 'U112': (2, 1, 0), 'U122': (1, 2, 0), 'U222': (0, 3, 0),
        'VU11': (2, 0, 1), 'VU12': (1, 1, 1), 'VU22': (0, 2, 1),
        'VVU1': (1, 0, 2), 'VVU2': (0, 1, 2), 'VVV': (0, 0, 3),
    }
    z_list = []
    mc_map = {}
    for i, case in enumerate(CLASSES):
        for j, name in enumerate(MOMENT_NAMES):
            idx = 10 * i + j
            mc_map[case, name] = (mean[idx], se[idx])
            key3 = (case[0], case[1], name)
            if key3 in exact_vals:
                se_eff = se[idx]
                if case in ((2, 0), (0, 2)):
                    pi, pj, pk = NAME_POW[name]
                    if case == (0, 2):
                        pi, pj = pj, pi
                    # Exact 2nd moment E[(u1^i u2^j v^k)^2 1_{(2,0)}] = M(2(j+k)) * M(2(i+j+k)+2)
                    true_se = math.sqrt(float(M_exact(2 * (pj + pk)) * M_exact(2 * (pi + pj + pk) + 2)) / (400 * N_tot))
                    se_eff = max(se_eff, true_se)
                z = abs(mean[idx] - exact_vals[key3]) / se_eff
                z_list.append((z, case, name, mean[idx], se_eff, exact_vals[key3]))

    z_list.sort(reverse=True)
    print(f'Checked {len(z_list)} exact 3rd-order moments; max |z| = {z_list[0][0]:.3f} ({z_list[0][1]} {z_list[0][2]})')
    for row in z_list[:6]:
        print(f'  top |z|: {row[1]} {row[2]:4s} MC={row[3]:.6e}+/-{row[4]:.2e} exact={row[5]:.6e} |z|={row[0]:.2f}')
    assert z_list[0][0] < 3.0

    # Print unclosed 5 moments
    W00_mc = 0.5 * (mc_map[(0, 0), 'VVU1'][0] + mc_map[(0, 0), 'VVU2'][0])
    W10_mc = 0.5 * (mc_map[(1, 0), 'VVU1'][0] + mc_map[(0, 1), 'VVU2'][0])
    W01_mc = 0.5 * (mc_map[(0, 1), 'VVU1'][0] + mc_map[(1, 0), 'VVU2'][0])
    Y00_mc = mc_map[(0, 0), 'VVV'][0]
    Y10_mc = 0.5 * (mc_map[(1, 0), 'VVV'][0] + mc_map[(0, 1), 'VVV'][0])
    print(f'Unclosed moments (MC): W00={W00_mc:.6e}, W10={W10_mc:.6e}, W01={W01_mc:.6e}, Y00={Y00_mc:.6e}, Y10={Y10_mc:.6e}')

    # Compare extrapolated K3/C against exact formula with MC-plugged unclosed moments
    for i, e in enumerate(EPS):
        sl = slice(60 + 5 * i, 65 + 5 * i)
        extrap_m, extrap_se = mean[sl][-1], se[sl][-1]
        k3_exact_known = (325119247 / 32207175 * e - 43135748 / 10735725 * e**2
                          + 1221868 / 2556125 * e**3 - 18154 / 195195 * e**4 + 1553 / 195195 * e**5)
        k3_plug = (k3_exact_known
                   - 2074464000 * e**2 * W00_mc
                   + 74088000 * e**2 * (55 * e - 28) * W10_mc
                   + 414892800 * e**2 * (12 * e - 5) * W01_mc
                   + 829785600 * e**3 * Y00_mc
                   - 59270400 * e**3 * (55 * e - 28) * Y10_mc)
        z_k3 = (extrap_m - k3_plug) / extrap_se
        print(f'  K3/C (eps={e}): extrap = {extrap_m:.5f} +/- {extrap_se:.5f}, analytic(MC-plug) = {k3_plug:.5f}, z = {z_k3:+.2f}')

    if not args.skip_k4:
        from task1_k3_exact import E as E_sym, L as L_sym, fourth_derivative_bound, upper_remainder_order4
        tables = [differences_order4(e) for e in EPS]
        rng4 = np.random.default_rng(args.seed + 1)
        k4_blocks = np.array([block_k4(args.size, rng4, tables) for _ in range(args.k4_blocks)])
        k4_m = k4_blocks.mean(axis=0)
        k4_se = k4_blocks.std(axis=0, ddof=1) / np.sqrt(args.k4_blocks)
        a4, b5 = upper_remainder_order4()
        up4 = fourth_derivative_bound(a4, b5)
        print(f'\n=== R5 Pointwise K\'\'\'\'(t)/(e*C) Check (N={args.k4_blocks * args.size}) ===')
        for ei, e in enumerate(EPS):
            for ti, t in enumerate(TIMES_K4):
                bnd = float(up4.subs({E_sym: e, L_sym: t}))
                print(f'  eps={e:3.1f} t={t:3.1f}: MC = {k4_m[ei, ti]:+10.4f} +/- {k4_se[ei, ti]:7.4f}  <  upper = {bnd:10.4f}')
                assert k4_m[ei, ti] + 3 * k4_se[ei, ti] < bnd
        print('ALL 15 K\'\'\'\'(t) pointwise upper bound checks PASSED!')


if __name__ == '__main__':
    main()
