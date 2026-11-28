"""Certify the §3.4 boundary-layer bound |I_bdry(L)| <= 3*sqrt(pi)*C_Psi / L^{5/2} via Theorem 3.7.

Upgrades §3.4 (epsilon-linear Endpt -> -(32/3)*Lambda) from [conditional] to [bound]:
1. Verifies the exact normalization identity:
       Psi_int_Lambda(c) = a * L^2 * Psi'(c),   a = 4 / sqrt(6),
   connecting Theorem 3.7 (`analytic_psi_int_l2_bound_4d`) to `task1_round3_linear_endpoint.py`.
2. Uses Theorem 3.7's certified 36-digit Decimal uniform bound |Psi_int_Lambda(c)| <= C_Psi_int
   (computed with 46-50 digit internal precision + 1e-36 safety margin + ROUND_CEILING).
3. Proves int_M exp(-L V+(c)) dc = int_0^1 p_4(xi) exp(-L xi) dxi < 3*sqrt(pi) / sqrt(L)
   for all L > 0 (since p_4(xi) = 3*(xi^{-1/2} - xi^{1/2}) + 3*ln(xi) <= 3*xi^{-1/2} on (0, 1]).
4. Certifies explicit constants in 45-digit mpmath.iv.
"""
import sys
from pathlib import Path
import mpmath as mp
from mpmath import iv

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'src'))
import analytic_kernels as ak

iv.dps = 45
mp.mp.dps = 45


def verify_normalization_bridge():
    """Check g'(t) == a * H0'(t) identically on random t > 0."""
    a = mp.mpf(4) / mp.sqrt(6)
    max_diff = mp.mpf(0)
    for t_val in ('0.01', '0.5', '1.0', '3.7', '12.5'):
        t = mp.mpf(t_val)
        # g(t) = (2*sqrt(6)/9) * (4t^3 - 24t^2 + 27t - 3) * exp(-t)
        # g'(t) = (2*sqrt(6)/9) * (-4t^3 + 36t^2 - 75t + 30) * exp(-t)
        gp = (2 * mp.sqrt(6) / 9) * (-4 * t**3 + 36 * t**2 - 75 * t + 30) * mp.exp(-t)
        # H0'(t) = (10 - 25t + 12t^2 - 4t^3/3) * exp(-t)
        h0p = (10 - 25 * t + 12 * t**2 - mp.mpf(4) / 3 * t**3) * mp.exp(-t)
        max_diff = max(max_diff, abs(gp - a * h0p))
    assert max_diff < mp.mpf('1e-40')
    print(f'[exact] Normalization bridge g\'(t) == (4/sqrt(6)) * H0\'(t): max_diff = {mp.nstr(max_diff, 4)}')


def verify_p4_envelope_and_laplace():
    """Verify p_4(xi) <= 3*xi^{-1/2} on (0,1] and int_0^1 p_4(xi) exp(-L xi) dxi < 3*sqrt(pi)/sqrt(L)."""
    # Analytic proof: for xi in (0, 1], -3*xi^{1/2} < 0 and 3*ln(xi) <= 0, so p_4(xi) < 3*xi^{-1/2}.
    # Integrating against exp(-L xi) > 0 on (0, 1] < integral on (0, oo) = 3*sqrt(pi)/sqrt(L).
    for L_int in (1, 10, 100, 1000):
        exact_int = mp.quad(lambda s: 2 * s * (3 * (1 / s - s) + 6 * mp.log(s)) * mp.exp(-L_int * s * s),
                            [0, mp.mpf('0.01'), mp.mpf('0.1'), 1])
        ub = 3 * mp.sqrt(mp.pi) / mp.sqrt(L_int)
        assert exact_int < ub
        print(f'  L={L_int:4d}: int exp(-L V+) = {mp.nstr(exact_int, 10)} < 3*sqrt(pi)/sqrt(L) = {mp.nstr(ub, 10)}')


def main():
    verify_normalization_bridge()
    verify_p4_envelope_and_laplace()

    thm37 = ak.analytic_psi_int_l2_bound_4d()
    assert thm37['certified'] is True
    c_psi_int_ub = iv.mpf(str(thm37['C_Psi_int_uniform']))
    a_iv = iv.mpf(4) / iv.sqrt(6)
    c_psi_ub = c_psi_int_ub / a_iv
    c_bdry_ub = 3 * iv.sqrt(iv.pi) * c_psi_ub

    print(f"\n[bound] Theorem 3.7 C_Psi_int_uniform <= {float(c_psi_int_ub.b):.9f}")
    print(f"[bound] Uniform bound L^2 |Psi'(c)| <= C_Psi <= {float(c_psi_ub.b):.9f}  (for all c in M, L > 0)")
    print(f"[bound] Boundary layer |I_bdry(L)| <= {float(c_bdry_ub.b):.6f} * L^(-5/2)  (for all L > 0)")
    print(f"[bound] Consequently E1(L) = -4 L^(-3) (1 + O(L^(-1/2))), Endpt_lin = -(32/3)*Lambda*(1 + O(Lambda^(-1/2))).")


if __name__ == '__main__':
    main()
