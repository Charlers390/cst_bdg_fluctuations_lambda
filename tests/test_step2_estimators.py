"""Regression tests for Step 2 sprinkling, interval counters, MYZ estimators, and Mecke quadrature."""

import unittest
import numpy as np
from scipy.integrate import quad

from src.sprinkling_engine import (
    sprinkle_2d_diamond,
    sprinkle_4d_diamond,
    sprinkle_4d_cone,
    build_causal_matrix,
    count_intervals_bitset_uint64,
    count_intervals_sgemm,
    compute_interval_abundances,
)
from src.sparse_bdg import sparse_bdg_2d_diamond_top3, sparse_bdg_4d_proper_time
from src.myz_estimators import (
    decompose_single_sprinkling_myz,
    decompose_single_sprinkling_multi_eps,
    compute_ensemble_myz_statistics,
)
from src.analytic_kernels import f_smeared, f_smeared_uniform_abs_bound, j1_diamond_asymptotic_coefficients, j1_asymptotic_4d, b2_exact, W1_poisson_kernel, W2_poisson_kernel
from src.mecke_tail_bounds import mecke_outer_cutoff_tail_bounds
from src.mecke_integrator import (
    P_interval_2d_diamond,
    P_interval_4d_diamond,
    P_interval_4d_cone,
    exact_mecke_2d_diamond,
    exact_mecke_4d_diamond,
    exact_mecke_4d_cone,
    exact_mecke_4d_flrw_cone,
)


class TestStep2Estimators(unittest.TestCase):
    def test_exact_sprinkling_volumes_and_time_order(self):
        rng = np.random.default_rng(20261027)
        s2 = sprinkle_2d_diamond(256, L=2.0, rng=rng, fixed_n=True)
        self.assertEqual(s2.N, 256)
        self.assertAlmostEqual(s2.volume, 2.0)
        self.assertTrue(np.all(np.diff(s2.coords[:, 0]) >= 0.0))
        s4 = sprinkle_4d_diamond(256, L=2.0, rng=rng, fixed_n=True)
        self.assertEqual(s4.N, 256)
        self.assertAlmostEqual(s4.volume, np.pi / 24.0 * 16.0)
        self.assertTrue(np.all(np.diff(s4.coords[:, 0]) >= 0.0))
        cone = sprinkle_4d_cone(256, L=1.0, alpha=2.0, rng=rng, fixed_n=True)
        self.assertEqual(cone.N, 256)
        self.assertTrue(np.all(np.diff(cone.coords[:, 0]) >= 0.0))

    def test_uint64_bitset_matches_blas_interval_cardinalities(self):
        rng = np.random.default_rng(1234)
        for sample in (
            sprinkle_2d_diamond(180, rng=rng, fixed_n=True),
            sprinkle_4d_diamond(180, rng=rng, fixed_n=True),
        ):
            C = build_causal_matrix(sample.coords)
            rb, cb, nb = count_intervals_bitset_uint64(C)
            rs, cs, ns = count_intervals_sgemm(C)
            np.testing.assert_array_equal(rb, rs)
            np.testing.assert_array_equal(cb, cs)
            np.testing.assert_array_equal(nb, ns)
            # Every interval cardinality equals (C^2)_{ij} and is nonnegative.
            self.assertTrue(np.all(ns >= 0))
            counts, _, _, _ = compute_interval_abundances(C, method="bitset")
            self.assertEqual(int(np.sum(counts)), int(np.count_nonzero(C)))

    def test_sparse_2d_top3_is_exact_against_full_matrix(self):
        rng = np.random.default_rng(95)
        sample = sprinkle_2d_diamond(240, rng=rng, fixed_n=True)
        C = build_causal_matrix(sample.coords)
        rows, cols, nvals = count_intervals_sgemm(C)
        dense = decompose_single_sprinkling_myz(sample.N, rows, cols, nvals, d=2, eps=1.0)
        counts, sparse = sparse_bdg_2d_diamond_top3(sample)
        np.testing.assert_array_equal(counts, np.bincount(nvals[nvals <= 2], minlength=3))
        for name in ("F_val", "S_val", "S1", "S2", "S3", "S4", "S6"):
            self.assertAlmostEqual(getattr(dense, name), getattr(sparse, name), places=8, msg=name)
        self.assertAlmostEqual(sparse.sum_all_classes, sparse.F_val ** 2, places=7)

    def test_4d_dense_bitset_and_proper_time_match_same_medium_samples(self):
        for seed in (1101, 2202, 3303):
            sample = sprinkle_4d_diamond(180, rng=np.random.default_rng(seed), fixed_n=True)
            C = build_causal_matrix(sample.coords)
            rd, cd, nd = count_intervals_sgemm(C)
            rb, cb, nb = count_intervals_bitset_uint64(C)
            dense = decompose_single_sprinkling_myz(sample.N, rd, cd, nd, d=4, eps=1.0)
            bitset = decompose_single_sprinkling_myz(sample.N, rb, cb, nb, d=4, eps=1.0)
            _, proper = sparse_bdg_4d_proper_time(sample, mu_cut=40.0)
            for field in ("F_val", "S_val", "S1", "S2", "S3", "S4", "S6"):
                self.assertAlmostEqual(getattr(dense, field), getattr(bitset, field), places=7, msg=f"{seed} bitset {field}")
                self.assertAlmostEqual(getattr(dense, field), getattr(proper, field), places=7, msg=f"{seed} proper-time {field}")

    def test_sparse_4d_bitset_is_exact_against_full_matrix(self):
        rng = np.random.default_rng(789)
        sample = sprinkle_4d_diamond(160, rng=rng, fixed_n=True)
        C = build_causal_matrix(sample.coords)
        rows, cols, nvals = count_intervals_sgemm(C)
        dense = decompose_single_sprinkling_myz(sample.N, rows, cols, nvals, d=4, eps=1.0)
        counts, sparse = sparse_bdg_4d_proper_time(sample, mu_cut=40.0)
        expected = np.bincount(nvals[nvals <= 3], minlength=4)
        np.testing.assert_array_equal(counts, expected)
        for name in ("F_val", "S_val", "S1", "S2", "S3", "S4", "S6"):
            self.assertAlmostEqual(getattr(dense, name), getattr(sparse, name), places=7, msg=name)
        self.assertAlmostEqual(sparse.sum_all_classes, sparse.F_val ** 2, places=6)

    def test_multi_eps_decomposition_is_an_exact_partition(self):
        rng = np.random.default_rng(244)
        sample = sprinkle_4d_diamond(200, rng=rng, fixed_n=True)
        C = build_causal_matrix(sample.coords)
        rows, cols, nvals = count_intervals_sgemm(C)
        results = decompose_single_sprinkling_multi_eps(
            sample.N, rows, cols, nvals, d=4, eps_list=[1.0, 0.5, 0.2, 0.1, 0.05]
        )
        for eps, value in results.items():
            self.assertAlmostEqual(value.sum_all_classes, value.F_val ** 2, places=6)
            self.assertGreaterEqual(value.S1, 0.0)

    def test_zero_interior_pair_weight_is_nonzero_in_2d_and_4d(self):
        for d, eps, expected in (
            (2, 0.25, -2.0 * 0.25 ** 2),
            (2, 1.0, -2.0),
            (4, 0.25, -(4.0 / np.sqrt(6.0)) * 0.25 ** 1.5),
            (4, 1.0, -(4.0 / np.sqrt(6.0))),
        ):
            value = f_smeared(0, d=d, eps=eps)
            self.assertAlmostEqual(value, expected, places=13)
            self.assertNotEqual(value, 0.0)

    def test_analytic_pair_weight_envelope_bounds_finite_scan(self):
        n = np.arange(0, 2001, dtype=np.int64)
        for d in (2, 4):
            for eps in (0.05, 0.5, 0.95, 0.999, 1.0):
                bound = f_smeared_uniform_abs_bound(d, eps)
                values = np.asarray(f_smeared(n, d=d, eps=eps), dtype=float)
                self.assertTrue(np.all(np.isfinite(values)))
                self.assertGreaterEqual(bound, float(np.max(np.abs(values))))

    def test_mecke_outer_cutoff_tail_bounds_are_finite_and_zero_without_tail(self):
        for geometry in ("diamond_2d", "diamond_4d", "cone_4d"):
            b = mecke_outer_cutoff_tail_bounds(geometry, 1.0e8, 1.0, t_cut=3.1)
            self.assertTrue(np.isfinite(b["F_mean_abs_tail_bound"]))
            self.assertTrue(np.isfinite(b["J1_abs_tail_bound"]))
            self.assertGreaterEqual(b["F_mean_abs_tail_bound"], 0.0)
            self.assertGreaterEqual(b["J1_abs_tail_bound"], 0.0)
        no_tail = mecke_outer_cutoff_tail_bounds("diamond_2d", 10.0, 0.05, t_cut=3.1)
        self.assertEqual(no_tail["F_mean_abs_tail_bound"], 0.0)
        self.assertEqual(no_tail["J1_abs_tail_bound"], 0.0)

    def test_diamond_j1_asymptotic_leading_coefficients_match_closed_forms(self):
        for eps in (0.05, 0.2, 0.5, 1.0):
            c2 = j1_diamond_asymptotic_coefficients(2, eps)
            c4 = j1_diamond_asymptotic_coefficients(4, eps)
            self.assertAlmostEqual(c2["A_lambda_log_lambda"], b2_exact(eps), delta=1e-11 * max(1.0, b2_exact(eps)))
            b2_expected = b2_exact(eps) * (np.log(eps * (2.0 - eps)) + np.euler_gamma - (17.0 + 20.0 * eps - 2.0 * eps ** 2) / 12.0)
            self.assertAlmostEqual(c2["B_lambda"], b2_expected, delta=1e-11 * max(1.0, abs(b2_expected)))
            self.assertAlmostEqual(c4["A_lambda_3_2"], j1_asymptotic_4d(1.0, eps, geometry="diamond"), delta=1e-10 * max(1.0, abs(j1_asymptotic_4d(1.0, eps, geometry="diamond"))))
            self.assertLess(c4["B_lambda_log_lambda"], 0.0)

    def test_mecke_tail_bound_dominates_independent_diamond_integrals(self):
        for geometry, d, u_max, pfun in (
            ("diamond_2d", 2, 1.0, P_interval_2d_diamond),
            ("diamond_4d", 4, 1.0, P_interval_4d_diamond),
        ):
            lam, eps, T = 250.0, 0.4, 1.0
            mu0 = T ** 4 / eps
            upper = lam * u_max
            def pval(mu):
                return float(pfun(np.array([mu / lam]))[0])
            Ftail = lam * quad(lambda mu: abs(pval(mu) * W1_poisson_kernel(mu, d=d, eps=eps)), mu0, upper, epsabs=1e-12, epsrel=1e-10)[0]
            Jtail = lam * quad(lambda mu: pval(mu) * W2_poisson_kernel(mu, d=d, eps=eps), mu0, upper, epsabs=1e-12, epsrel=1e-10)[0]
            bound = mecke_outer_cutoff_tail_bounds(geometry, lam, eps, T)
            self.assertLessEqual(Ftail, bound["F_mean_abs_tail_bound"] * (1.0 + 1e-10))
            self.assertLessEqual(Jtail, bound["J1_abs_tail_bound"] * (1.0 + 1e-10))

    def test_mecke_interval_probability_normalizations(self):
        i2, _ = quad(lambda u: float(P_interval_2d_diamond(np.array([u]))[0]), 0.0, 1.0, epsabs=2e-12, epsrel=2e-12)
        i4, _ = quad(lambda u: float(P_interval_4d_diamond(np.array([u]))[0]), 0.0, 1.0, epsabs=2e-12, epsrel=2e-12, points=[0.0])
        ic, _ = quad(lambda u: float(P_interval_4d_cone(np.array([u]))[0]), 0.0, 0.125, epsabs=2e-10, epsrel=2e-9, limit=300)
        self.assertAlmostEqual(i2, 0.25, places=10)
        self.assertAlmostEqual(i4, 0.05, places=9)
        self.assertAlmostEqual(ic, 1.0 / 70.0, places=8)

    def test_exact_mecke_j1_and_effective_exponents(self):
        r2 = exact_mecke_2d_diamond(1.0e5, eps=1.0)
        r4 = exact_mecke_4d_diamond(1.0e8, eps=1.0)
        rc = exact_mecke_4d_cone(1.0e5, eps=1.0)
        self.assertGreater(r2["J1"], 0.0)
        self.assertGreater(r4["J1"], 0.0)
        self.assertGreater(rc["J1"], 0.0)
        self.assertTrue(0.50 < r2["p_eff"] < 0.60)
        self.assertTrue(0.70 < r4["p_eff"] < 0.85)
        self.assertTrue(0.70 < rc["p_eff"] < 0.85)
        self.assertAlmostEqual(r4["J1_ratio_to_asymp"], 1.0, delta=0.03)

    def test_flrw_mecke_quadrature_and_nonnegative_variance_ratio(self):
        r1 = exact_mecke_4d_flrw_cone(2.0e4, alpha=1, eps=0.5)
        r2 = exact_mecke_4d_flrw_cone(2.0e4, alpha=2, eps=0.5)
        for result in (r1, r2):
            self.assertGreater(result["J1"], 0.0)
            self.assertGreater(result["J1_asymp"], 0.0)
            self.assertTrue(np.isfinite(result["p_eff"]))
            self.assertGreater(result["J1_ratio_to_asymp"], 0.0)

    def test_ensemble_estimator_bootstrap_and_1_plus_r(self):
        samples = []
        for seed in range(32):
            rng = np.random.default_rng(4000 + seed)
            sample = sprinkle_2d_diamond(40, rng=rng, fixed_n=False)
            C = build_causal_matrix(sample.coords)
            rows, cols, nvals = count_intervals_sgemm(C)
            samples.append(decompose_single_sprinkling_myz(sample.N, rows, cols, nvals, d=2, eps=1.0))
        stats = compute_ensemble_myz_statistics(samples, n_boot=300, seed=991)
        self.assertGreater(stats["var_F"], 0.0)
        self.assertGreater(stats["one_plus_r"], 0.0)
        self.assertGreaterEqual(stats["partition_residual"], 0.0)
        self.assertTrue(np.isfinite(stats["r_ratio_se"]))
        self.assertTrue(np.isfinite(stats["one_plus_r_ci95_low"]))


if __name__ == "__main__":
    unittest.main()
