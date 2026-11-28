"""
Step 3: Cosmological Phase Diagram, Smearing Scale l_k Analysis, and
Dual-Crisis No-Go Theorem for Action-Sourced Everpresent Lambda.

Imports exact Step 1 analytical kernels (Phi_4(eps), C4_STRONG_SMEARING,
exact 4D boost integrals G_4 / V^{3/2}) and evaluates:
  1. Relative BDG action fluctuation Delta S / <S> across (N_bar, l_k / l_p).
  2. Action-sourced cosmological constant fluctuation delta Lambda / Lambda_obs
     across (N_bar, l_k / l_p), parameterized over the O(1) variance-ratio band
     (1 + r) in [0.1, 10.0].
  3. Exact classification of the three regimes (Region I: UV/cosmological
     catastrophe; Region II: continuum limit with suppressed delta Lambda;
     Region III: fine-tuned boundary line l_k ~ l * N_bar^{1/20}).
  4. Coarse-grained single-point rescaling check (N_eff = V / l_k^4 = eps * N_bar).
  5. Exact flat Lambda-CDM background past-lightcone 4-volume V(z), Hubble
     parameter H(z), effective Omega_Lambda(z), and equation of state w_eff(z)
     for z in [0, 10^4].
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Dict, Tuple

import numpy as np
from scipy import integrate

from src.analytic_kernels import (
    C4_STRONG_SMEARING,
    C_4,
    boost_factor_4d_exact,
    phi4_exact,
)

# ---------------------------------------------------------------------------
# Physical & Cosmological Constants (SI units; Planck 2018 flat Lambda-CDM)
# ---------------------------------------------------------------------------
C_LIGHT: float = 2.99792458e8            # m / s
HBAR: float = 1.054571817e-34            # J * s
G_NEWTON: float = 6.67430e-11            # m^3 / (kg * s^2)

# Unreduced and reduced Planck lengths:
#   l_Pl  = sqrt(hbar * G / c^3)        = 1.616255e-35 m
#   l_p   = sqrt(8 * pi * hbar * G / c^3) = 8.102631e-35 m  (BDG convention: S_EH = (l^2 / l_p^2) * tilde{S})
L_PLANCK_UNREDUCED: float = math.sqrt(HBAR * G_NEWTON / (C_LIGHT ** 3))
L_PLANCK_REDUCED: float = math.sqrt(8.0 * math.pi * HBAR * G_NEWTON / (C_LIGHT ** 3))

# Planck 2018 flat Lambda-CDM parameters
H0_KM_S_MPC: float = 67.4
MPC_IN_M: float = 3.085677581491367e22
H0_SI: float = (H0_KM_S_MPC * 1.0e3) / MPC_IN_M          # s^-1 (~2.184e-18 s^-1)
H0_INV_M: float = H0_SI / C_LIGHT                         # m^-1 (~7.286e-27 m^-1)
R_HUBBLE_M: float = 1.0 / H0_INV_M                        # c / H0 (~1.372e26 m)

OMEGA_M0: float = 0.315
OMEGA_R0: float = 9.15e-5                                 # photons + 3 massless neutrinos
OMEGA_L0: float = 1.0 - OMEGA_M0 - OMEGA_R0               # ~0.6849

# Observed cosmological constant Lambda_obs = 3 * Omega_L0 * (H0 / c)^2  [m^-2]
LAMBDA_OBS_M2: float = 3.0 * OMEGA_L0 * (H0_INV_M ** 2)   # ~1.091e-52 m^-2

# Exact 4D geometric boost prefactors g_geom = (G_4 / V^{3/2}) / (8 * sqrt(C_4)),
# matching j1_asymptotic_4d(N_bar, eps, geometry) == g_geom * Phi_4(eps) * N_bar^{3/2} identically!
#   4D diamond: (sqrt(6 pi)/3) / (8 sqrt(pi/24)) = 1/2 = 0.500000000000
#   4D cone:    (4 sqrt(3 pi)/15) / (8 sqrt(pi/24)) = sqrt(2)/5 = 0.282842712475
G4_NORM_DIAMOND: float = float(boost_factor_4d_exact("diamond")["G4_over_V32"]) / (8.0 * math.sqrt(C_4))
G4_NORM_CONE: float = float(boost_factor_4d_exact("cone")["G4_over_V32"]) / (8.0 * math.sqrt(C_4))


@dataclass(frozen=True)
class PhasePoint:
    """Evaluated BDG fluctuation & Everpresent-Lambda diagnostics at (N_bar, l_k / l)."""
    n_bar: float
    lk_over_l: float
    eps: float
    one_plus_r: float
    delta_S_over_S_mean: float
    delta_Lambda_over_Lambda_obs: float
    coarse_delta_Lambda_over_Lambda_obs: float
    regime: str


def bdg_fluctuation_prefactor_4d(
    eps: np.ndarray | float,
    one_plus_r: float = 1.25,
    geometry: str = "cone_4d",
    use_strong_smearing_asymp: bool = False,
) -> np.ndarray | float:
    """
    Compute the dimensionless 4D BDG fluctuation amplitude prefactor A_S(eps):
        Delta tilde{S}_eps^{(4)} = A_S(eps) * N_bar^{3/4},
    where
        A_S(eps) = sqrt((1 + r) * g_geom * Phi_4(eps)),
    with g_geom = G_4 / V^{3/2} and Phi_4(eps) exact (or C_4 * eps^{5/2} for eps << 1).
    """
    g_geom = G4_NORM_CONE if geometry == "cone_4d" else G4_NORM_DIAMOND
    eps_arr = np.asarray(eps, dtype=float)
    if use_strong_smearing_asymp:
        phi4 = C4_STRONG_SMEARING * (eps_arr ** 2.5)
    else:
        # Use exact closed-form Phi_4(eps) for eps >= 1e-4 and exact leading asymptote
        # C_4 * eps^{5/2} below 1e-4 to avoid catastrophic cancellation in float64.
        phi4 = np.where(
            eps_arr >= 1.0e-4,
            phi4_exact(np.maximum(eps_arr, 1.0e-4)),
            C4_STRONG_SMEARING * (eps_arr ** 2.5),
        )
    pref = np.sqrt(one_plus_r * g_geom * phi4)
    return float(pref) if np.ndim(eps) == 0 else pref


def evaluate_phase_plane(
    n_bar: np.ndarray | float,
    lk_over_l: np.ndarray | float,
    one_plus_r: float = 1.25,
    geometry: str = "cone_4d",
    curvature_scale_factor: float = 6.0,
) -> Dict[str, np.ndarray]:
    """
    Evaluate relative action fluctuation Delta S / <S> and cosmological constant
    fluctuation ratio delta Lambda / Lambda_obs across (N_bar, l_k / l).

    Conventions (with l = l_p = sqrt(8 pi G), rho = l^{-4}, V = N_bar * l^4):
      1. Mean Hubble-scale action:
             <tilde{S}> ~ (1/2) * l^2 * R * V = (c_R / 2) * N_bar^{1/2},
         where R * V^{1/2} = c_R ~ O(1) (for flat FLRW Hubble volume, R ~ 6 H^2 ~ 6 V^{-1/2},
         so c_R / 2 ~ 3.0; default curvature_scale_factor = 6.0).
      2. Action fluctuation:
             Delta tilde{S}_eps = A_S(eps) * N_bar^{3/4},  eps = (l / l_k)^4.
         Hence:
             Delta S / <S> = (2 / c_R) * A_S(eps) * N_bar^{1/4}.
      3. Action-sourced cosmological constant fluctuation via
             delta S_EH = (1 / (16 pi G)) * delta Lambda * V = (delta Lambda * V) / (2 l_p^2):
             delta Lambda = (2 l^2 / V) * Delta tilde{S}_eps = 2 * A_S(eps) * l^{-2} * N_bar^{-1/4}.
         Comparing against the Everpresent-Lambda benchmark Lambda_EP = l^{-2} * N_bar^{-1/2}
         (~ V^{-1/2} ~ H^2 ~ Lambda_obs):
             delta Lambda / Lambda_EP = 2 * A_S(eps) * N_bar^{1/4}.
      4. Coarse-grained single-point rescaling check:
         Replacing elementary cells l^4 by smeared cells l_k^4 gives N_eff = V / l_k^4 = eps * N_bar.
         A Poisson fluctuation delta N_eff ~ sqrt(N_eff) produces
             delta Lambda_coarse / Lambda_EP = sqrt(N_eff) / sqrt(N_bar) = eps^{1/2} = (l / l_k)^2.
    """
    nb = np.asarray(n_bar, dtype=float)
    lk = np.asarray(lk_over_l, dtype=float)
    eps = lk ** (-4.0)
    a_s = bdg_fluctuation_prefactor_4d(eps, one_plus_r=one_plus_r, geometry=geometry)

    rel_fluct = (2.0 / curvature_scale_factor) * a_s * (nb ** 0.25)
    lambda_ratio = 2.0 * a_s * (nb ** 0.25)
    coarse_ratio = lk ** (-2.0)

    # Exact algebraic lock-step ratio between the two quantities:
    #   (delta Lambda / Lambda_EP) / (Delta S / <S>) = c_R  (independent of N_bar and l_k!)
    lockstep_ratio = lambda_ratio / np.maximum(rel_fluct, 1e-300)

    return {
        "eps": eps,
        "A_S": a_s,
        "delta_S_over_S_mean": rel_fluct,
        "delta_Lambda_over_Lambda_obs": lambda_ratio,
        "coarse_delta_Lambda_over_Lambda_obs": coarse_ratio,
        "lockstep_ratio": lockstep_ratio,
    }


def critical_smearing_scale(
    n_bar: float,
    one_plus_r: float = 1.25,
    geometry: str = "cone_4d",
    target_lambda_ratio: float = 1.0,
) -> Tuple[float, float]:
    """
    Compute the fine-tuned boundary smearing scale l_k^* / l_p (and in meters)
    at which delta Lambda / Lambda_obs = target_lambda_ratio in the strong-smearing regime:
        2 * sqrt((1 + r) * g_geom * C_4) * (l / l_k^*)^5 * N_bar^{1/4} = target_lambda_ratio
    ==> l_k^* / l = [2 * sqrt((1 + r) * g_geom * C_4) / target_lambda_ratio]^{1/5} * N_bar^{1/20}.
    """
    g_geom = G4_NORM_CONE if geometry == "cone_4d" else G4_NORM_DIAMOND
    c_pref = 2.0 * math.sqrt(one_plus_r * g_geom * C4_STRONG_SMEARING)
    lk_over_l = ((c_pref / target_lambda_ratio) ** 0.2) * (n_bar ** 0.05)
    return lk_over_l, lk_over_l * L_PLANCK_REDUCED


def classify_phase_point(
    n_bar: float,
    lk_over_l: float,
    one_plus_r: float = 1.25,
    geometry: str = "cone_4d",
    continuum_tol: float = 1.0e-2,
) -> PhasePoint:
    """Classify a single (N_bar, l_k / l) point into Region I, II, or III."""
    res = evaluate_phase_plane(n_bar, lk_over_l, one_plus_r=one_plus_r, geometry=geometry)
    rel = float(res["delta_S_over_S_mean"])
    lam = float(res["delta_Lambda_over_Lambda_obs"])
    crs = float(res["coarse_delta_Lambda_over_Lambda_obs"])
    if rel < continuum_tol and lam < continuum_tol * 10.0:
        regime = "Region_II_Continuum_Lambda_Killed"
    elif 0.1 <= lam <= 10.0:
        regime = "Region_III_Fine_Tuned_Boundary"
    else:
        regime = "Region_I_Local_Catastrophe"
    return PhasePoint(
        n_bar=float(n_bar),
        lk_over_l=float(lk_over_l),
        eps=float(res["eps"]),
        one_plus_r=float(one_plus_r),
        delta_S_over_S_mean=rel,
        delta_Lambda_over_Lambda_obs=lam,
        coarse_delta_Lambda_over_Lambda_obs=crs,
        regime=regime,
    )


# ---------------------------------------------------------------------------
# Exact Flat Lambda-CDM Past-Lightcone 4-Volume V(z) & Cosmological Evolution
# ---------------------------------------------------------------------------
def hubble_E(z: np.ndarray | float) -> np.ndarray | float:
    """Dimensionless Hubble expansion rate E(z) = H(z) / H_0."""
    zp1 = 1.0 + np.asarray(z, dtype=float)
    val = np.sqrt(OMEGA_R0 * (zp1 ** 4) + OMEGA_M0 * (zp1 ** 3) + OMEGA_L0)
    return float(val) if np.ndim(z) == 0 else val


def compute_lcdm_past_cone_evolution(
    z_grid: np.ndarray | None = None,
    lk_over_l: float | None = None,
    one_plus_r: float = 1.25,
) -> Dict[str, np.ndarray]:
    """
    Compute exact flat Lambda-CDM past-lightcone 4-volume V(z) for an observer at
    redshift z, together with:
      - N_bar(z) = V(z) / l_p^4
      - Standard Everpresent-Lambda scaling:
            Omega_L_EP(z) ~ (V(z)^{-1/2}) / (3 (H(z)/c)^2), normalized to Omega_L0 at z=0
      - BDG action-sourced scaling (fine-tuned to match Omega_L0 at z=0):
            Omega_L_BDG(z) ~ (V(z)^{-1/4}) / (3 (H(z)/c)^2), normalized to Omega_L0 at z=0
      - Effective dark-energy equation of state:
            w_eff(z) = -1 + (1/3) * d ln(rho_DE) / d ln(1 + z)
        where rho_DE_EP(z) ~ V(z)^{-1/2} and rho_DE_BDG(z) ~ V(z)^{-1/4}.

    Past-lightcone 4-volume in flat FLRW:
        chi(z1, z2) = (c / H_0) * int_{z1}^{z2} dz' / E(z')  (comoving distance)
        V(z_obs) = (4 pi / 3) * (c / H_0) * int_{z_obs}^{inf} [chi(z_obs, z')^3 / ((1 + z')^4 * E(z'))] dz'.
    """
    if z_grid is None:
        z_grid = np.concatenate([[0.0], np.geomspace(1.0e-3, 1.0e4, 160)])
    z_grid = np.asarray(z_grid, dtype=float)

    # Precompute comoving distance chi(0, z) on a dense log-spaced table in x = ln(1 + z)
    x_max = math.log(1.0 + 1.0e8)
    x_tab = np.linspace(0.0, x_max, 6000)
    z_tab = np.expm1(x_tab)
    E_tab = hubble_E(z_tab)
    # d chi / dx = (c / H_0) * (1 + z) / E(z)
    dchi_dx = R_HUBBLE_M * np.exp(x_tab) / E_tab
    chi_0_tab = integrate.cumulative_trapezoid(dchi_dx, x_tab, initial=0.0)

    # Factor in V(z_obs): dt' = dz' / ((1+z') H(z')) = dx' / H(z'), a(t')^3 = (1+z')^{-3}
    # So a(t')^3 * c dt' = (c / H_0) * exp(-3 x') / E(x') dx'
    weight_x = (4.0 * math.pi / 3.0) * R_HUBBLE_M * np.exp(-3.0 * x_tab) / E_tab

    V_arr = np.empty_like(z_grid)
    for i, z_obs in enumerate(z_grid):
        x_obs = math.log1p(z_obs)
        chi_obs = float(np.interp(x_obs, x_tab, chi_0_tab))
        mask = x_tab >= x_obs
        dchi = chi_0_tab[mask] - chi_obs
        integrand = weight_x[mask] * (dchi ** 3)
        V_arr[i] = float(np.trapz(integrand, x_tab[mask]))

    N_bar_arr = V_arr / (L_PLANCK_REDUCED ** 4)
    E_arr = hubble_E(z_grid)
    H_inv_m = H0_INV_M * E_arr

    # Unnormalized scaling laws
    rho_EP_raw = V_arr ** (-0.5)
    rho_BDG_raw = V_arr ** (-0.25)

    # Normalized to match Omega_L0 at z = 0 (fine-tuned at today's epoch)
    omega_EP = OMEGA_L0 * (rho_EP_raw / rho_EP_raw[0]) / (E_arr ** 2)
    omega_BDG = OMEGA_L0 * (rho_BDG_raw / rho_BDG_raw[0]) / (E_arr ** 2)

    # Effective equation of state w_eff(z) = -1 + (1/3) * d ln(rho_DE) / d ln(1 + z)
    ln_zp1 = np.log1p(z_grid)
    w_eff_EP = -1.0 + (1.0 / 3.0) * np.gradient(np.log(rho_EP_raw), ln_zp1)
    w_eff_BDG = -1.0 + (1.0 / 3.0) * np.gradient(np.log(rho_BDG_raw), ln_zp1)

    # Absolute BDG fluctuation if lk_over_l is provided (default: fine-tuned to today)
    if lk_over_l is None:
        lk_over_l, _ = critical_smearing_scale(float(N_bar_arr[0]), one_plus_r=one_plus_r)
    eps = lk_over_l ** (-4.0)
    a_s = float(bdg_fluctuation_prefactor_4d(eps, one_plus_r=one_plus_r, geometry="cone_4d"))
    delta_Lambda_m2 = 2.0 * a_s * (L_PLANCK_REDUCED ** (-2.0)) * (N_bar_arr ** (-0.25))

    return {
        "z": z_grid,
        "E_z": E_arr,
        "H_inv_m": H_inv_m,
        "V_m4": V_arr,
        "N_bar": N_bar_arr,
        "Omega_L_EP": omega_EP,
        "Omega_L_BDG": omega_BDG,
        "w_eff_EP": w_eff_EP,
        "w_eff_BDG": w_eff_BDG,
        "delta_Lambda_BDG_m2": delta_Lambda_m2,
        "lk_over_l_tuned": np.full_like(z_grid, lk_over_l),
    }


def summarize_cosmic_benchmark(one_plus_r: float = 1.25) -> Dict[str, float]:
    """Compute exact benchmark numbers at today's cosmic past lightcone (z = 0)."""
    evo = compute_lcdm_past_cone_evolution(z_grid=np.array([0.0, 0.5, 1.0, 10.0, 1100.0]), one_plus_r=one_plus_r)
    V0 = float(evo["V_m4"][0])
    N0_reduced = float(evo["N_bar"][0])
    N0_unreduced = V0 / (L_PLANCK_UNREDUCED ** 4)

    lk_crit_over_lp, lk_crit_m = critical_smearing_scale(N0_reduced, one_plus_r=one_plus_r, geometry="cone_4d")
    lk_crit_lo, _ = critical_smearing_scale(N0_reduced, one_plus_r=0.1, geometry="cone_4d")
    lk_crit_hi, _ = critical_smearing_scale(N0_reduced, one_plus_r=10.0, geometry="cone_4d")

    local_eval = evaluate_phase_plane(N0_reduced, 1.0, one_plus_r=one_plus_r, geometry="cone_4d")
    tuned_eval = evaluate_phase_plane(N0_reduced, lk_crit_over_lp, one_plus_r=one_plus_r, geometry="cone_4d")

    return {
        "V0_m4": V0,
        "N0_reduced_lp": N0_reduced,
        "log10_N0_reduced_lp": math.log10(N0_reduced),
        "N0_unreduced_lPl": N0_unreduced,
        "log10_N0_unreduced_lPl": math.log10(N0_unreduced),
        "local_delta_Lambda_over_Lambda_obs": float(local_eval["delta_Lambda_over_Lambda_obs"]),
        "log10_local_delta_Lambda_over_Lambda_obs": math.log10(float(local_eval["delta_Lambda_over_Lambda_obs"])),
        "local_delta_S_over_S_mean": float(local_eval["delta_S_over_S_mean"]),
        "lk_crit_over_lp": lk_crit_over_lp,
        "lk_crit_over_lp_band_low": lk_crit_lo,
        "lk_crit_over_lp_band_high": lk_crit_hi,
        "lk_crit_m": lk_crit_m,
        "tuned_delta_S_over_S_mean": float(tuned_eval["delta_S_over_S_mean"]),
        "tuned_coarse_delta_Lambda_over_Lambda_obs": float(tuned_eval["coarse_delta_Lambda_over_Lambda_obs"]),
        "w_eff_BDG_z10": float(evo["w_eff_BDG"][3]),
        "w_eff_EP_z10": float(evo["w_eff_EP"][3]),
    }
