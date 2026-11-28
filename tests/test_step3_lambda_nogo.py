"""
Unit tests for Step 3: Phase Diagram, Smearing Scale No-Go Identities,
Coarse-Grained Rescaling, Flat Lambda-CDM Past-Cone Scaling, and Nested-Cone
Stem Invariance.
"""

from __future__ import annotations

import math
import numpy as np
import pytest

from src.lambda_phase_diagram import (
    L_PLANCK_REDUCED,
    L_PLANCK_UNREDUCED,
    classify_phase_point,
    compute_lcdm_past_cone_evolution,
    critical_smearing_scale,
    evaluate_phase_plane,
    summarize_cosmic_benchmark,
)
from src.sprinkling_engine import (
    build_causal_matrix,
    count_intervals_sgemm,
    sprinkle_4d_cone,
)


def test_lockstep_algebraic_identity():
    """Verify exact lock-step ratio (delta Lambda / Lambda_EP) / (Delta S / <S>) == c_R."""
    c_R = 6.0
    n_grid = np.array([1e10, 1e100, 1e240])
    lk_grid = np.array([1.0, 1e6, 1e14])
    res = evaluate_phase_plane(n_grid, lk_grid, one_plus_r=1.25, curvature_scale_factor=c_R)
    assert np.allclose(res["lockstep_ratio"], c_R, rtol=1e-12)


def test_three_phase_regions_and_critical_scale():
    """Verify Region I, II, III classification and exact critical boundary scaling l_k^* ~ N^{1/20}."""
    N0 = 1.0e240
    lk_crit, lk_m = critical_smearing_scale(N0, one_plus_r=1.25, geometry="cone_4d")
    assert 1.0e11 < lk_crit < 1.0e13
    assert 1.0e-23 < lk_m < 1.0e-21

    # N^{1/20} scaling check: multiplying N by 10^20 multiplies lk_crit by exactly 10
    lk_crit_2, _ = critical_smearing_scale(N0 * 1.0e20, one_plus_r=1.25, geometry="cone_4d")
    assert math.isclose(lk_crit_2 / lk_crit, 10.0, rel_tol=1e-12)

    p1 = classify_phase_point(N0, 1.0)
    p2 = classify_phase_point(N0, lk_crit * 1.0e3)
    p3 = classify_phase_point(N0, lk_crit)
    assert p1.regime == "Region_I_Local_Catastrophe"
    assert p2.regime == "Region_II_Continuum_Lambda_Killed"
    assert p3.regime == "Region_III_Fine_Tuned_Boundary"
    assert p1.delta_Lambda_over_Lambda_obs > 1.0e60
    assert p2.delta_S_over_S_mean < 1.0e-12
    assert p2.delta_Lambda_over_Lambda_obs < 1.0e-12
    assert math.isclose(p3.delta_Lambda_over_Lambda_obs, 1.0, rel_tol=1e-3)
    assert p3.coarse_delta_Lambda_over_Lambda_obs < 1.0e-23


def test_planck_length_ratio():
    """Verify exact ratio l_p / l_Pl = sqrt(8 pi)."""
    assert math.isclose(L_PLANCK_REDUCED / L_PLANCK_UNREDUCED, math.sqrt(8.0 * math.pi), rel_tol=1e-12)


def test_lcdm_matter_era_equation_of_state():
    """Verify w_eff_BDG -> -1/2 and w_eff_EP -> 0 during matter domination (z ~ 10-50)."""
    evo = compute_lcdm_past_cone_evolution(z_grid=np.array([0.0, 5.0, 10.0, 20.0, 50.0]))
    # At z = 10-20 (deep matter domination before radiation equality z ~ 3400):
    assert abs(evo["w_eff_BDG"][2] - (-0.5)) < 0.03
    assert abs(evo["w_eff_EP"][2] - 0.0) < 0.03
    # Omega_L_BDG must decay steeply with redshift (non-tracking), whereas Omega_L_EP stays O(1)
    assert evo["Omega_L_BDG"][-1] < 1.0e-2
    assert evo["Omega_L_EP"][-1] > 0.1


def test_nested_cone_stem_invariance():
    """Verify that interval cardinalities inside a nested past sub-cone equal full-cone cardinalities."""
    rng = np.random.default_rng(12345)
    sample = sprinkle_4d_cone(n_bar=300.0, L=1.0, alpha=2.0, rng=rng, fixed_n=True)
    coords = sample.coords
    C_full = build_causal_matrix(coords)
    r_f, c_f, n_f = count_intervals_sgemm(C_full)

    r_norm = np.sqrt(coords[:, 1] ** 2 + coords[:, 2] ** 2 + coords[:, 3] ** 2)
    tau_arr = coords[:, 0] + r_norm
    eta_cut = 0.92
    sub_mask = tau_arr <= eta_cut
    sub_coords = coords[sub_mask]

    C_sub = build_causal_matrix(sub_coords)
    r_s, c_s, n_s = count_intervals_sgemm(C_sub)

    # Compare full-cone pairs whose future endpoint is in sub_mask
    full_map = {(int(i), int(j)): int(n) for i, j, n in zip(r_f, c_f, n_f) if sub_mask[j]}
    orig_idx = np.nonzero(sub_mask)[0]
    sub_map = {(int(orig_idx[i]), int(orig_idx[j])): int(n) for i, j, n in zip(r_s, c_s, n_s)}
    assert full_map == sub_map
