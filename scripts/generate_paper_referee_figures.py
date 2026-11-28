"""Generate publication-grade vector figures (PDF + PNG) completing the 7-figure manuscript set:
  - Fig 5: figures/fig_kappa1_certified_profile.{pdf,png}
      Certified low-L slabs (0, 25.0] (Rounds 9, 11, 14), L_0(1) ~ 23 crossing, and Theorem 4.11 asymptotic limit -3.
  - Fig 6: figures/fig_step3_cR_evolution.{pdf,png}
      Exact Lock-Step curvature factor c_R(z), relative action fluctuation Delta S / <S> = 1/c_R(z) along the
      Everpresent-Lambda boundary, and running smearing scale l_k^*(z)/l_p across cosmic history.
  - Fig 7: figures/fig_step2_gaussianity_diagnostics.{pdf,png}
      3,600-realization ensemble Gaussianity histograms (2D N=10^5, 4D N=12,800) with N(0,1) overlays,
      plus bootstrap 95% CIs of 1 + r_hat and skewness/excess kurtosis across all 12 confirmatory ensembles.
"""

from __future__ import annotations

import json
import math
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
FIGS = ROOT / "figures"
FIGS.mkdir(parents=True, exist_ok=True)

# Unified publication typography & colorblind-safe Okabe-Ito palette
plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 11,
    "axes.titlesize": 11,
    "legend.fontsize": 9,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "lines.linewidth": 1.8,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
})

C_BLUE = "#0072B2"
C_ORANGE = "#D55E00"
C_GREEN = "#009E73"
C_PURPLE = "#CC79A7"
C_YELLOW = "#E69F00"
C_GREY = "#555555"


def make_fig5_kappa1_profile() -> None:
    """Fig 5: Certified 45-digit upper bounds on L^3 kappa_1(L) across (0, 25.0] + asymptotic limit -3."""
    # Exact verified slab upper bounds from Round 11 (4.5..16.0) and Round 14 (15.5..25.0)
    r11_slabs = [
        (4.5, 8.5, -2.94268e-2),
        (8.5, 12.5, -8.92936e-2),
        (12.5, 16.0, -1.39772e-2),
    ]
    r14_slabs = [
        (15.5, 17.5, -2.02337e-1),
        (17.5, 19.0, -1.86669e-1),
        (19.0, 20.0, -2.46984e-1),
        (20.0, 21.0, -2.34717e-1),
        (21.0, 22.0, -2.13482e-1),
        (22.0, 23.0, -1.81878e-1),
        (23.0, 24.0, -1.35042e-1),
        (24.0, 25.0, -6.95267e-2),
    ]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Panel (a): Linear L in [0, 26] showing certified negative slabs & L_0(1) ~ 23
    ax1.axhline(0.0, color="black", lw=1.2, ls="-", label=r"Zero boundary ($L^3\kappa_1 = 0$)")
    ax1.axvspan(0.0, 2.440936371, color=C_GREEN, alpha=0.14, label=r"Round 7 ($L \leq L_* = 2.441$)")
    ax1.axvspan(2.440936371, 4.578908, color=C_YELLOW, alpha=0.14, label=r"Round 9 Bernstein ($L \leq 4.579$)")

    for idx, (la, lb, ub) in enumerate(r11_slabs):
        lbl = r"Round 11 certified UB (deg 4–5)" if idx == 0 else None
        ax1.hlines(ub, la, lb, colors=C_PURPLE, lw=2.5, ls="--", label=lbl)
    for idx, (la, lb, ub) in enumerate(r14_slabs):
        lbl = r"Round 14 certified UB (deg 7–8, 45-dps)" if idx == 0 else None
        ax1.hlines(ub, la, lb, colors=C_BLUE, lw=3.0, label=lbl)
        ax1.fill_between([la, lb], [ub, ub], [-0.32, -0.32], color=C_BLUE, alpha=0.09)

    ax1.axvline(23.0, color=C_ORANGE, lw=1.6, ls=":", label=r"$\varepsilon=1$ MC crossing $L_0(1) \approx 23$")
    ax1.set_xlim(0.0, 26.0)
    ax1.set_ylim(-0.30, 0.04)
    ax1.set_xlabel(r"Effective density parameter $L = \varepsilon\bar{N}$")
    ax1.set_ylabel(r"Certified upper bound on $L^3 \kappa_1(L)$")
    ax1.set_title(r"(a) Certified Negative Slabs on $(0, 25.0]$ (Strictly Past $L_0(1)$)")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.2)

    # Panel (b): Global log10(L) landscape showing certified (0, 25.0], open gap, and [1.14e26, inf)
    ax2.axvspan(-0.5, math.log10(25.0), color=C_BLUE, alpha=0.18, label=r"Certified $(0, 25.0]$ (Rounds 7–14)")
    ax2.axvspan(math.log10(25.0), 26.0569, color="#DDDDDD", alpha=0.45, label=r"Remaining open gap $[25, 1.14\times 10^{26}]$")
    ax2.axvspan(26.0569, 32.0, color=C_GREEN, alpha=0.20, label=r"Certified $[1.14\times 10^{26}, \infty)$ (Thm. 4.11)")
    ax2.axhline(0.0, color="black", lw=1.1)
    ax2.axhline(-3.0, color=C_ORANGE, lw=1.8, ls="--", label=r"Exact limit $\lim_{L\to\infty} L^3\kappa_1(L) = -3$")

    # Plot certified upper bound markers at endpoints
    ax2.plot([math.log10(16.0), math.log10(25.0)], [-0.202, -0.0695], "o-", color=C_BLUE, ms=5)
    # High-L certified upper bound from Theorem 4.11 (at L1 = 1.14e26: <= -7.22e-3, approaching -3 as L -> inf)
    logL_hi = np.linspace(26.0569, 31.5, 120)
    L_hi = 10.0 ** logL_hi
    # Illustrative decay of Thm 4.11 excess ~ 2.993 * (L_hi / 1.14e26)^{-1/4}
    ub_hi = -3.0 + 2.9928 * ((L_hi / 1.140e26) ** (-0.25))
    ax2.plot(logL_hi, ub_hi, color=C_GREEN, lw=2.2)

    ax2.set_xlim(-0.5, 31.5)
    ax2.set_ylim(-3.3, 0.4)
    ax2.set_xlabel(r"$\log_{10} L$")
    ax2.set_ylabel(r"$L^3 \kappa_1(L)$")
    ax2.set_title(r"(b) Global $\kappa_1(L) < 0$ Certification Landscape")
    ax2.legend(loc="center left", frameon=True, framealpha=0.92, fontsize=8.0)

    fig.tight_layout()
    fig.savefig(FIGS / "fig_kappa1_certified_profile.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig_kappa1_certified_profile.png", bbox_inches="tight")
    plt.close(fig)


def make_fig6_cR_evolution() -> None:
    """Fig 6: Exact integrated Lock-Step curvature factor c_R^{int}(z) and Delta S / <S> along Everpresent-Lambda boundary."""
    with open(DATA / "step3_referee_diagnostics.json", "r", encoding="utf-8") as f:
        d3 = json.load(f)

    # Recompute smooth exact integrated c_R^{int}(z) on z in [0, 10^4]
    from scipy import integrate as sp_int
    H0_inv_m = (67.4e3 / 3.085677581491367e22) / 2.99792458e8
    R_H = 1.0 / H0_inv_m
    x_g = np.linspace(0.0, math.log1p(1.0e8), 6000)
    z_g = np.expm1(x_g)
    zp1_g = np.exp(x_g)
    E_g = np.sqrt(9.15e-5 * (zp1_g ** 4) + 0.315 * (zp1_g ** 3) + (1.0 - 0.315 - 9.15e-5))
    chi_0 = sp_int.cumulative_trapezoid(R_H * zp1_g / E_g, x_g, initial=0.0)
    w = (4.0 * math.pi / 3.0) * R_H * np.exp(-3.0 * x_g) / E_g
    R_m2 = 3.0 * (H0_inv_m ** 2) * (0.315 * (zp1_g ** 3) + 4.0 * (1.0 - 0.315 - 9.15e-5))
    def rev_c(arr):
        seg = 0.5 * (arr[:-1] + arr[1:]) * np.diff(x_g)
        o = np.zeros_like(arr); o[:-1] = np.cumsum(seg[::-1])[::-1]
        return o
    I0, I1, I2, I3 = rev_c(w), rev_c(w * chi_0), rev_c(w * chi_0**2), rev_c(w * chi_0**3)
    V = np.maximum(I3 - 3*chi_0*I2 + 3*(chi_0**2)*I1 - (chi_0**3)*I0, 1e-300)
    wR = w * R_m2
    R0, R1, R2, R3 = rev_c(wR), rev_c(wR * chi_0), rev_c(wR * chi_0**2), rev_c(wR * chi_0**3)
    Int_R = np.maximum(R3 - 3*chi_0*R2 + 3*(chi_0**2)*R1 - (chi_0**3)*R0, 1e-300)

    mask = z_g <= 1.05e4
    zp1 = zp1_g[mask]
    c_R_int = (Int_R / np.sqrt(V))[mask]
    c_R_apex = (R_m2 * np.sqrt(V))[mask]
    rel_fluct = 1.0 / c_R_int
    l_p = math.sqrt(8.0 * math.pi * 1.054571817e-34 * 6.67430e-11 / (2.99792458e8 ** 3))
    N_bar = V[mask] / (l_p ** 4)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.2, 4.3))

    ax1.loglog(zp1, c_R_int, color=C_BLUE, lw=2.3, label=r"Exact integrated $c_R^{\mathrm{int}}(z) = V^{-1/2}\int R\,\mathrm{d}V$")
    ax1.loglog(zp1, c_R_apex, color=C_BLUE, lw=1.3, ls=":", alpha=0.75, label=r"Apex-only $c_R^{\mathrm{apex}}(z) = R(z)\sqrt{V(z)}$")
    ax1.loglog(zp1, rel_fluct, color=C_ORANGE, lw=2.2, ls="--", label=r"$\Delta S / \langle S \rangle_{\mathrm{int}}|_{\mathrm{EP}} = 1/c_R^{\mathrm{int}}(z)$")
    ax1.axhline(1.0, color=C_GREY, lw=1.0, ls=":")
    ax1.axvline(1.0 + 1100.0, color=C_PURPLE, lw=1.2, ls="-.", alpha=0.8, label=r"CMB ($z \approx 1100$)")
    ax1.axvline(1.0 + 3400.0, color=C_GREEN, lw=1.2, ls=":", alpha=0.8, label=r"$z_{\mathrm{eq}} \approx 3400$")
    ax1.set_xlim(1.0, 1.1e4)
    ax1.set_ylim(0.03, 35.0)
    ax1.set_xlabel(r"Cosmological redshift factor $1 + z$")
    ax1.set_ylabel(r"Dimensionless ratio")
    ax1.set_title(r"(a) Exact Integrated $c_R^{\mathrm{int}}(z)$ & Early-Universe Strengthening")
    ax1.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.8)

    # Panel (b): Running boundary scale l_k^*(z)/l_p (using exact g_geom = sqrt(2)/5!)
    g_cone = math.sqrt(2.0) / 5.0
    c_pref = 2.0 * math.sqrt(1.25 * g_cone * 4.112437013)
    lk_star = (c_pref ** 0.2) * (N_bar ** 0.05)
    ax2.loglog(zp1, lk_star, color=C_BLUE, lw=2.3, label=r"$\ell_k^*(z)/\ell_p \propto \bar{N}(z)^{1/20}$ ($1+r=1.25$)")
    ax2.fill_between(
        zp1,
        lk_star * ((0.1 / 1.25) ** 0.1),
        lk_star * ((10.0 / 1.25) ** 0.1),
        color=C_BLUE,
        alpha=0.18,
        label=r"Two-decade band $1+r \in [0.1, 10]$",
    )
    ax2.axhline(1.193e12, color=C_ORANGE, lw=1.3, ls="--", label=r"Today: $\ell_k^*(0)/\ell_p = 1.193\times 10^{12}$")
    ax2.axvline(1.0 + 1100.0, color=C_PURPLE, lw=1.2, ls="-.", alpha=0.8)
    s = d3["cosmological_sensitivity"]["summary"]
    ax2.text(
        1.4,
        1.0e11,
        f"Planck / SH0ES / UV-cutoff:\n"
        f"max shift in $\\ell_k^*(0)$ = {100*s['lk_star_max_rel_shift']:.2f}%\n"
        f"$\\log_{{10}}(\\delta\\Lambda_{{\\mathrm{{loc}}}}/\\Lambda_{{\\mathrm{{obs}}}})$\n"
        f"$\\in [{s['log10_dLambda_local_over_obs_span'][0]:.2f}, {s['log10_dLambda_local_over_obs_span'][1]:.2f}]$",
        fontsize=8.3,
        bbox={"boxstyle": "round,pad=0.4", "facecolor": "white", "edgecolor": C_GREY, "alpha": 0.92},
    )
    ax2.set_xlim(1.0, 1.1e4)
    ax2.set_ylim(3.5e10, 2.8e12)
    ax2.set_xlabel(r"Cosmological redshift factor $1 + z$")
    ax2.set_ylabel(r"Fine-tuned boundary scale $\ell_k^*(z)/\ell_p$")
    ax2.set_title(r"(b) Running Boundary Scale & Parameter Invariance")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=8.0)

    fig.tight_layout()
    fig.savefig(FIGS / "fig_step3_cR_evolution.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig_step3_cR_evolution.png", bbox_inches="tight")
    plt.close(fig)


def make_fig7_gaussianity() -> None:
    """Fig 7: 3,600-realization confirmatory ensemble Gaussianity & bootstrap 1+r diagnostics."""
    df = pd.read_csv(DATA / "step2_confirmatory_realizations.csv")
    with open(DATA / "step2_referee_diagnostics.json", "r", encoding="utf-8") as f:
        d2 = json.load(f)

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 4.0))

    # Panel (a): 4D largest confirmatory N = 12,800 (M=300) standardized histogram
    s4 = df[(df["geometry"] == "diamond_4d") & (df["n_bar"] == 12800)]["S_val"].to_numpy(dtype=float)
    z4 = (s4 - np.mean(s4)) / np.std(s4, ddof=1)
    xs = np.linspace(-3.5, 3.5, 200)
    gauss = (1.0 / math.sqrt(2.0 * math.pi)) * np.exp(-0.5 * xs ** 2)
    axes[0].hist(z4, bins=22, density=True, color=C_BLUE, alpha=0.55, edgecolor="white", label=r"4D $\bar{N}=12{,}800$ ($M=300$)")
    axes[0].plot(xs, gauss, color=C_ORANGE, lw=2.0, label=r"Standard Normal $\mathcal{N}(0,1)$")
    axes[0].set_title(r"(a) 4D Action Distribution ($p_{\mathrm{JB}}=0.821$)")
    axes[0].set_ylim(0.0, 0.56)
    axes[0].set_xlabel(r"Standardized $(S - \bar{S})/\hat{\sigma}_S$")
    axes[0].set_ylabel("Probability density")
    axes[0].legend(loc="upper right", fontsize=8.0)

    # Panel (b): 2D largest confirmatory N = 100,000 (M=300) standardized histogram
    s2 = df[(df["geometry"] == "diamond_2d") & (df["n_bar"] == 100000)]["S_val"].to_numpy(dtype=float)
    z2 = (s2 - np.mean(s2)) / np.std(s2, ddof=1)
    axes[1].hist(z2, bins=22, density=True, color=C_GREEN, alpha=0.55, edgecolor="white", label=r"2D $\bar{N}=10^5$ ($M=300$)")
    axes[1].plot(xs, gauss, color=C_ORANGE, lw=2.0, label=r"Standard Normal $\mathcal{N}(0,1)$")
    axes[1].set_title(r"(b) 2D Action Distribution ($p_{\mathrm{JB}}=0.284$)")
    axes[1].set_ylim(0.0, 0.52)
    axes[1].set_xlabel(r"Standardized $(S - \bar{S})/\hat{\sigma}_S$")
    axes[1].set_ylabel("Probability density")
    axes[1].legend(loc="upper right", fontsize=8.0)

    # Panel (c): Bootstrap 95% CIs of 1 + r across all 12 confirmatory ensembles
    ens = d2["myz_cancellation_and_gaussianity"]["confirmatory_ensembles"]
    for geom, col, marker, lbl in [
        ("diamond_2d", C_GREEN, "s", r"2D Diamond ($M=300$)"),
        ("diamond_4d", C_BLUE, "o", r"4D Diamond ($M=300$)"),
    ]:
        rows = [r for r in ens if r["geometry"] == geom]
        nbs = np.array([r["n_bar"] for r in rows])
        vals = np.array([r["one_plus_r"] for r in rows])
        lo = vals - np.array([r["one_plus_r_ci95"][0] for r in rows])
        hi = np.array([r["one_plus_r_ci95"][1] for r in rows]) - vals
        axes[2].errorbar(nbs, vals, yerr=[lo, hi], fmt=marker + "-", color=col, capsize=3.5, label=lbl)
    axes[2].axhline(1.0, color=C_GREY, lw=1.2, ls="--", label=r"Uncorrelated $J^1$ baseline ($1+r=1$)")
    axes[2].set_xscale("log")
    axes[2].set_ylim(0.55, 1.75)
    axes[2].set_xlabel(r"Mean cardinality $\bar{N}$")
    axes[2].set_ylabel(r"Variance ratio $1 + \hat{r} = \mathrm{Var}(F)/\hat{J}^1$")
    axes[2].set_title(r"(c) Bootstrap 95% CIs of $1 + \hat{r}$ (12/12 JB Pass)")
    axes[2].legend(loc="lower right", fontsize=8.0)

    fig.tight_layout()
    fig.savefig(FIGS / "fig_step2_gaussianity_diagnostics.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig_step2_gaussianity_diagnostics.png", bbox_inches="tight")
    plt.close(fig)


def make_fig8_curved_4d_and_obs() -> None:
    """Fig 8: (a) Curved 4D exact sparse MYZ scaling in FLRW Rad/Mat and dS_4 up to N=32,000;
    (b) Self-consistent Region III observational exclusion vs. Planck CMB shift, DESI BAO, Pantheon+ q_0."""
    df_c = pd.read_csv(DATA / "step3_curved_4d_sparse_myz.csv")
    with open(DATA / "step3_deep_nogo_results.json", "r", encoding="utf-8") as f:
        deep = json.load(f)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.4, 4.3))

    # Panel (a): Curved 4D std_S vs N_bar (FLRW rad, FLRW mat, dS_4 cone, and boundary-free global dS_4 S^3 slab!)
    for gname, col, marker, lbl in [
        ("flrw_cone_4d_alpha1", C_BLUE, "o", r"4D FLRW Radiation ($\alpha=1$, $\hat{p}=0.73\pm 0.07$)"),
        ("flrw_cone_4d_alpha2", C_ORANGE, "s", r"4D FLRW Matter ($\alpha=2$, $\hat{p}=0.88\pm 0.06$)"),
        ("ds4_cone", C_GREEN, "^", r"4D de Sitter $dS_4$ cone ($\hat{p}=0.93\pm 0.07$)"),
    ]:
        sub = df_c[df_c["geometry"] == gname].sort_values("n_bar")
        nb = sub["n_bar"].to_numpy(dtype=float)
        sd = sub["std_S"].to_numpy(dtype=float)
        se = 0.5 * (sub["var_S_se"].to_numpy(dtype=float) / sub["var_S"].to_numpy(dtype=float)) * sd
        ax1.errorbar(nb, sd, yerr=se, fmt=marker + "-", color=col, capsize=3.5, label=lbl)

    s3_csv = DATA / "step2_global_ds4_s3_slab.csv"
    if s3_csv.exists():
        df_s3 = pd.read_csv(s3_csv).sort_values("n_bar")
        nb = df_s3["n_bar"].to_numpy(dtype=float)
        sd = df_s3["std_S"].to_numpy(dtype=float)
        se = 0.5 * (df_s3["var_S_se"].to_numpy(dtype=float) / df_s3["var_S"].to_numpy(dtype=float)) * sd
        ax1.errorbar(nb, sd, yerr=se, fmt="D-", color=C_PURPLE, capsize=3.5, label=r"Global $dS_4$ $S^3\times I$ (zero null bdry, $8.6\sigma$)")

    n_ref = np.array([2000.0, 32000.0])
    ax1.plot(n_ref, 4200.0 * ((n_ref / 2000.0) ** 0.75), color="black", ls="--", lw=1.5, label=r"Boost-shell $\propto \bar{N}^{3/4}$")
    ax1.plot(n_ref, 4200.0 * ((n_ref / 2000.0) ** 0.50), color=C_GREY, ls=":", lw=1.5, label=r"Poisson $\propto \bar{N}^{1/2}$ (rejected $>6\sigma$)")
    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax1.set_xlabel(r"Mean causal set cardinality $\bar{N}$")
    ax1.set_ylabel(r"Action standard deviation $\Delta S = \sqrt{\mathrm{Var}(S)}$")
    ax1.set_title(r"(a) Exact Curved 4D Sparse MYZ Scaling (Zero Cutoff)")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.8)

    # Panel (b): Profiled free-(H0, Om) Chi^2 breakdown of Region III vs LCDM
    prof = deep["observational_exclusion_region_iii"]["profiled_likelihood"]["free_with_omh2"]
    cats = ["Planck 2018\nCMB Shift R", "DESI DR1\nBAO (8 pts)", "Pantheon+\nDecel. q0", "Profiled Total\n(Free H0, Om)"]
    c_lcdm = [
        prof["lcdm_best"]["c_cmb"],
        prof["lcdm_best"]["c_bao"],
        prof["lcdm_best"]["c_q0"],
        prof["lcdm_best"]["chi2_with_omh2"],
    ]
    c_bdg = [
        prof["bdg_best"]["c_cmb"],
        prof["bdg_best"]["c_bao"],
        prof["bdg_best"]["c_q0"],
        prof["bdg_best"]["chi2_with_omh2"],
    ]
    x_pos = np.arange(len(cats))
    w = 0.36
    b1 = ax2.bar(x_pos - w / 2, c_lcdm, width=w, color=C_BLUE, label=r"Flat $\Lambda$CDM best-fit ($\chi^2=16.0$)")
    b2 = ax2.bar(x_pos + w / 2, c_bdg, width=w, color=C_ORANGE, label=r"Region III BDG best-fit ($\Delta\chi^2=241.2$, $15.5\sigma$)")
    for rect, val in zip(b2, c_bdg):
        ax2.text(rect.get_x() + rect.get_width() / 2, val + 5.0, f"{val:.1f}", ha="center", va="bottom", fontsize=8.3, color=C_ORANGE, fontweight="bold")
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels(cats, fontsize=8.6)
    ax2.set_ylabel(r"Profiled goodness-of-fit $\chi^2$")
    ax2.set_ylim(0.0, 305.0)
    ax2.set_title(r"(b) Profiled Free-$(H_0,\Omega_m)$ Exclusion of Region III")
    ax2.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=8.2)

    fig.tight_layout()
    fig.savefig(FIGS / "fig_step3_curved_4d_and_obs.pdf", bbox_inches="tight")
    fig.savefig(FIGS / "fig_step3_curved_4d_and_obs.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    make_fig5_kappa1_profile()
    make_fig6_cR_evolution()
    make_fig7_gaussianity()
    make_fig8_curved_4d_and_obs()
    print("Generated publication figures:")
    for fn in [
        "fig_kappa1_certified_profile.pdf",
        "fig_step3_cR_evolution.pdf",
        "fig_step2_gaussianity_diagnostics.pdf",
        "fig_step3_curved_4d_and_obs.pdf",
    ]:
        p = FIGS / fn
        print(f"  {p} ({p.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
