"""[diagnostic] Converged full-range s in (0, oo) evaluation of the k=2 spacelike asymptotic prefactor C_SL_k2_true.

Uses the exact 4D-diamond collapse:
  C_SL_k2_true = (24^5 / 8) * int_0^1 (1-y)^2 * [int_0^oo 2*(s^2 * I(s; rho(y), 1))^2 d(sqrt(s))] dy
with rho(y) = (1+y)/(1-y), log-clustered b-quadrature resolving b ~ 1/w as w -> oo, and exact
small-s asymptotic cap I(s) ~ -(sqrt(6)/3) * C_inf(rho) * s^{-2} (where M_rho(w) ~ C_inf(rho) * w^3).

Strictly [diagnostic] (quadrature estimate, NOT a certified interval bound).
"""
import math
import numpy as np
from numpy.polynomial.legendre import leggauss

SCALE = 2.0 * math.sqrt(6.0) / 9.0


def g2_np(t):
    return SCALE * (((4.0 * t - 48.0) * t + 147.0) * t - 105.0) * np.exp(-t)


def W_rho(h1, h2, Q, rho):
    h1, h2, Q = np.broadcast_arrays(h1, h2, Q)
    c = h1 / (rho * h2)
    sq = np.sqrt(np.maximum(0.0, Q * (Q + 2.0)))
    em = 1.0 + Q - sq
    ep = 1.0 + Q + sq
    res = np.empty_like(c, dtype=float)
    m_lo = (c <= em)
    m_hi = (c >= ep)
    m_mid = ~(m_lo | m_hi)
    res[m_lo] = (1.0 / h2)[m_lo]
    res[m_hi] = (rho / h1)[m_hi]
    if np.any(m_mid):
        cm = c[m_mid]; Qm = Q[m_mid]; sqm = sq[m_mid]; emm = em[m_mid]
        cos_p = np.clip((cm - 1.0 - Qm) / sqm, -1.0, 1.0)
        s_m = np.sqrt(np.maximum(0.0, 1.0 - cos_p))
        s_p = np.sqrt(np.maximum(0.0, 1.0 + cos_p))
        phi_s = 2.0 * np.arctan2(s_m, s_p)
        res[m_mid] = (rho / h1)[m_mid] * (math.pi - phi_s) / math.pi + (1.0 / h2)[m_mid] * (2.0 / math.pi) * np.arctan2(emm * s_m, s_p)
    return res


def M_rho_logb(w, rho, n=16):
    a = (np.arange(n) + 0.5) / n * 2.0
    da = 2.0 / n
    x = (np.arange(n) + 0.5) / n
    dx = 1.0 / n
    pw = (1.0 + w) ** x
    b = 2.0 * (pw - 1.0) / w
    db = 2.0 * (math.log(1.0 + w) / w) * pw * dx
    xi = (np.arange(n) + 0.5) / n
    dxi = 1.0 / n
    A = a[:, None, None]
    B = b[None, :, None]
    XI = xi[None, None, :]
    dB = db[None, :, None]
    cb = B - 0.25 * B * B
    Smax = (w - 1.0) / (1.0 + np.sqrt(1.0 + (w - 1.0) * cb))
    S = XI * Smax
    t = A / 4.0
    h1 = 0.5 + S * t
    h2 = 0.5 + S * (1.0 - t)
    Q = (1.0 - XI) * Smax * (2.0 + cb * (1.0 + XI) * Smax) / (2.0 * h1 * h2)
    W_avg = 0.5 * (W_rho(h1, h2, Q, rho) + W_rho(h2, h1, Q, rho))
    return float(np.sum(0.125 * (Smax ** 4) * (XI ** 3) * np.minimum(A, B) * da * dB * dxi * h1 * h2 * W_avg))


def eval_full_range(n_y, n_m, n_w_tab, n_t):
    yn, yw = leggauss(n_y)
    ys = 0.5 * (yn + 1.0)
    ywts = 0.5 * yw
    u_grid = np.concatenate([
        np.linspace(0.002, 0.10, 28),   # Reg 0: s in [4e-6, 0.01]
        np.linspace(0.10, 0.53, 28),    # Reg I: s in [0.01, 0.2809]
        np.linspace(0.53, 1.36, 20),    # Reg II: s in [0.2809, 1.8496]
        np.linspace(1.36, 3.20, 14),    # Reg III: s in [1.8496, 10.24]
    ])
    u_mid = 0.5 * (u_grid[:-1] + u_grid[1:])
    du = np.diff(u_grid)
    s_mid = u_mid ** 2
    tu = np.linspace(0.0, 1.0, n_t + 1)

    tot = r0 = r1 = r2 = r3 = r_cap = 0.0
    for y_v, y_w in zip(ys, ywts):
        rho = (1.0 + y_v) / (1.0 - y_v)
        fac = (24 ** 5 / 8.0) * y_w * ((1.0 - y_v) ** 2)
        w_tab = 1.0 + np.exp(np.linspace(math.log(1e-4), math.log(8000.0), n_w_tab))
        M_tab = np.array([M_rho_logb(w, rho, n=n_m) for w in w_tab])
        lw_tab = np.log(w_tab - 1.0)
        C_inf = M_tab[-1] / (w_tab[-1] ** 3)
        s2I_0 = -(math.sqrt(6.0) / 3.0) * C_inf
        r_cap += fac * 2.0 * (s2I_0 ** 2) * u_grid[0]

        s2I = np.zeros_like(s_mid)
        for idx, s in enumerate(s_mid):
            t_ed = s + (28.0 - s) * (tu ** 2)
            t_m = 0.5 * (t_ed[:-1] + t_ed[1:])
            dt = np.diff(t_ed)
            w_m = np.sqrt(t_m / s)
            Mw = np.where(
                w_m <= w_tab[-1],
                np.exp(np.interp(np.log(np.maximum(1e-8, w_m - 1.0)), lw_tab, np.log(np.maximum(1e-300, M_tab)))),
                C_inf * (w_m ** 3),
            )
            Is = float(np.sum(Mw * g2_np(t_m) * dt / (2.0 * s * w_m)))
            s2I[idx] = (s ** 2) * Is

        dens = 2.0 * (s2I ** 2) * du
        tot += fac * np.sum(dens)
        r0 += fac * np.sum(dens[s_mid < 0.01])
        r1 += fac * np.sum(dens[(s_mid >= 0.01) & (s_mid < 0.28)])
        r2 += fac * np.sum(dens[(s_mid >= 0.28) & (s_mid < 1.85)])
        r3 += fac * np.sum(dens[s_mid >= 1.85])
    return tot + r_cap, r0 + r_cap, r1, r2, r3, r_cap


def main():
    print("=== [diagnostic] Converged Full-Range (0, oo) k=2 Spacelike Asymptotic Prefactor ===")
    for cfg in [(8, 16, 120, 60), (12, 20, 160, 80)]:
        tot, r0, r1, r2, r3, cap = eval_full_range(*cfg)
        print(f"[diagnostic] GL-{cfg[0]:2d}, n_M={cfg[1]:2d}, n_w={cfg[2]:3d}, n_t={cfg[3]:2d}: "
              f"C_SL_k2_true ~ {tot:.5f}  (Reg0={r0:.5f} [cap={cap:.5f}], RegI={r1:.5f}, RegII={r2:.5f}, RegIII={r3:.5f})")


if __name__ == '__main__':
    main()
