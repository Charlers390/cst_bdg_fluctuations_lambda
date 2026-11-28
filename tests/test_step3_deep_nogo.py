"""Regression & consistency unit tests for Deep Step 3 No-Go Theorems (3.2, 3.3),
4D de Sitter inverse-CDF sprinkler, and Region III observational exclusion."""

import json
import math
import pathlib

import numpy as np

from scripts.step3_curved_4d_sparse_myz import sprinkle_4d_desitter_cone
from scripts.step3_deep_nogo_theorems import (
    observational_exclusion_region_iii,
    theorem_3_2_unconditional_bound,
    theorem_3_3_dynamical_weighting_audit,
)

ROOT = pathlib.Path(__file__).resolve().parents[1]


def test_theorem_3_2_unconditional_bounds():
    res = theorem_3_2_unconditional_bound()
    assert res["log10_unconditional_dLambda_local_over_obs_lb"] > 58.0
    assert res["unconditional_lk_star_over_lp_lb"] > 4.0e11
    assert res["unconditional_lk_star_over_lp_lb"] < 1.33e12


def test_theorem_3_3_dynamical_weighting_and_decoherence():
    res = theorem_3_3_dynamical_weighting_audit()
    assert res["log10_lorentzian_phase_coherence_scale_over_lp"] > 35.0
    assert res["log10_dLambda_over_EP_at_phase_coherence"] < -119.0
    for row in res["empirical_reweight_audit"]:
        for t in row["reweight_tests"]:
            # Linear Euclidean reweighting preserves Gaussian variance to within ~5% finite-sample error
            assert 0.90 < t["var_ratio_weighted_over_raw"] < 1.10
            assert 0.90 < t["mean_shift_actual_over_predicted"] < 1.10


def test_desitter_4d_inverse_cdf_sprinkler():
    rng = np.random.default_rng(42)
    sample = sprinkle_4d_desitter_cone(n_bar=20000, eta_ratio=3.0, rng=rng)
    assert sample.d == 4 and sample.geometry == "ds4_cone"
    eta = sample.coords[:, 0]
    r = np.linalg.norm(sample.coords[:, 1:], axis=1)
    assert np.all(eta >= -3.0) and np.all(eta <= -1.0)
    assert np.all(np.diff(eta) >= 0.0)
    assert np.all(r <= (-eta) - 1.0 + 1e-12)
    # Exact analytical E[u] for p(u) propto (u-1)^3 / u^4 on [1, 3]:
    #   int_1^3 (u-1)^3 / u^3 du = [u - 3 ln u - 3/u + 1/(2 u^2)]_1^3
    u0 = 3.0
    num = (u0 - 1.0) - 3.0 * math.log(u0) - 3.0 * (1.0 / u0 - 1.0) + 0.5 * (1.0 / (u0 ** 2) - 1.0)
    den = math.log(u0) + 3.0 * (1.0 / u0 - 1.0) - 1.5 * (1.0 / (u0 ** 2) - 1.0) + (1.0 / 3.0) * (1.0 / (u0 ** 3) - 1.0)
    exact_Eu = num / den
    assert abs(float(np.mean(-eta)) - exact_Eu) < 0.01


def test_observational_exclusion_region_iii():
    res = observational_exclusion_region_iii()
    assert res["fixed_point_converged_rel_err"] < 1e-11
    assert abs(res["lcdm_observables"]["R_cmb"] - 1.750) < 0.005
    assert res["delta_chi2_total"] > 500.0
    assert res["sigma_exclusion_combined_sqrt_dchi2"] > 20.0
    # Profiled free (H0, Om) exclusion must still exceed 15 sigma!
    p_no = res["profiled_likelihood"]["free_no_omh2"]
    p_wi = res["profiled_likelihood"]["free_with_omh2"]
    assert p_no["delta_chi2"] > 220.0 and p_no["sigma_exclusion"] > 15.0
    assert p_wi["delta_chi2"] > 230.0 and p_wi["sigma_exclusion"] > 15.0


def test_global_ds4_s3_slab_sprinkler_and_mecke():
    from scripts.step2_global_ds4_s3_slab import compute_global_ds4_exact_mecke, sprinkle_global_ds4_s3_slab

    rng = np.random.default_rng(123)
    tau, n_vec, vol = sprinkle_global_ds4_s3_slab(n_bar=15000, tau0=0.55, rng=rng)
    assert np.all(tau >= -0.55) and np.all(tau <= 0.55)
    assert np.all(np.diff(tau) >= 0.0)
    assert np.allclose(np.linalg.norm(n_vec, axis=1), 1.0, atol=1e-12)
    # Exact symmetry: E[tau] == 0 on [-0.55, 0.55]
    assert abs(float(np.mean(tau))) < 0.015

    mecke = compute_global_ds4_exact_mecke(tau0=0.55)
    assert 0.35 < mecke["g_geom_global_ds4_s3"] < 0.40
    assert abs(mecke["p_eff_at_1e8"] - 0.75) < 0.01
