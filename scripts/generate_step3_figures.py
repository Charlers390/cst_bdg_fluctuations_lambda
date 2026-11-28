"""
Generate publication-grade Step 3 figures:
  1. figures/fig_phase_diagram_lk.{pdf,png}
     - Panel (a): (log10 N_bar, log10(l_k / l_p)) phase diagram showing Region I
       (UV & cosmological catastrophe), Region II (classical continuum limit recovered,
       Everpresent Lambda killed), and Region III (fine-tuned boundary line l_k^* ~ N_bar^{1/20}
       with 1+r in [0.1, 10] band), plus vertical marker at today's cosmic volume N_0.
     - Panel (b): Slice at today's cosmic past-lightcone volume N_0 showing the lock-step
       scaling of Delta S / <S> and delta Lambda / Lambda_obs vs l_k / l_p, together with
       the coarse-grained single-point suppression (l / l_k)^2.
  2. figures/fig_lambda_evolution.{pdf,png}
     - Panel (a): Nested past-lightcone temporal autocorrelation Corr(S_i, S_j) vs
       variance ratio Var(S_i) / Var(S_j) across eps in {1.0, 0.5, 0.2} for 4D Minkowski
       (alpha=0) and FLRW matter-dominated (alpha=2) cones, with fitted memory exponent beta.
     - Panel (b): Cosmological redshift evolution (z in [0, 10^4]) of Omega_Lambda,eff(z)
       and w_eff(z) comparing standard Everpresent Lambda (V^{-1/2} ~ H^2) against
       fine-tuned BDG action-sourced fluctuations (V^{-1/4} ~ H, w_eff ~ -1/2 in matter era).
"""

from __future__ import annotations

import csv
import json
import math
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from src.lambda_phase_diagram import (
    critical_smearing_scale,
    evaluate_phase_plane,
)

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.0,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "figure.dpi": 300,
    "savefig.dpi": 300,
    "axes.grid": True,
    "grid.alpha": 0.28,
    "grid.linestyle": "--",
})


def load_csv(path: pathlib.Path):
    with path.open("r", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main() -> None:
    fig_dir = ROOT / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    summary = json.loads((ROOT / "data" / "step3_lambda_nogo_summary.json").read_text(encoding="utf-8"))
    bench = summary["cosmic_benchmark"]
    N0 = float(bench["N0_reduced_lp"])
    log10_N0 = math.log10(N0)

    # =========================================================================
    # Figure 1: (N_bar, l_k / l_p) Phase Diagram & Lock-Step No-Go Slice
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0))

    logN = np.linspace(10.0, 260.0, 300)
    N_arr = 10.0 ** logN

    lk_mid = np.array([critical_smearing_scale(n, one_plus_r=1.25)[0] for n in N_arr])
    lk_lo = np.array([critical_smearing_scale(n, one_plus_r=0.1)[0] for n in N_arr])
    lk_hi = np.array([critical_smearing_scale(n, one_plus_r=10.0)[0] for n in N_arr])

    # Continuum limit threshold Delta S / <S> = 10^-2  <=>  delta Lambda / Lambda_obs = 0.06
    lk_cont = np.array([critical_smearing_scale(n, one_plus_r=1.25, target_lambda_ratio=0.06)[0] for n in N_arr])

    log_lk_mid = np.log10(lk_mid)
    log_lk_lo = np.log10(lk_lo)
    log_lk_hi = np.log10(lk_hi)
    log_lk_cont = np.log10(lk_cont)

    # Shaded regions
    ax1.fill_between(logN, 0.0, log_lk_lo, color="#D55E00", alpha=0.14,
                     label=r"Region I: $\Delta S/\langle S\rangle \gg 1$ & $\delta\Lambda \gg \Lambda_{\mathrm{EP}}$")
    ax1.fill_between(logN, log_lk_cont, 18.0, color="#0072B2", alpha=0.14,
                     label=r"Region II: Continuum limit ($\Delta S/\langle S\rangle < 10^{-2}$), $\delta\Lambda \to 0$")
    ax1.fill_between(logN, log_lk_lo, log_lk_hi, color="#009E73", alpha=0.35,
                     label=r"Region III: Fine-tuned $\delta\Lambda = \Lambda_{\mathrm{EP}}$ ($1+r\in[0.1,10]$)")
    ax1.plot(logN, log_lk_mid, color="#006644", linewidth=2.0,
             label=r"Boundary $\ell_k^* \propto \ell_p \bar{N}^{1/20}$ ($1+r=1.25$)")
    ax1.plot(logN, log_lk_cont, color="#0072B2", linestyle="--", linewidth=1.4,
             label=r"Continuum line $\Delta S/\langle S\rangle = 10^{-2}$")

    ax1.axvline(log10_N0, color="#333333", linestyle=":", linewidth=1.6)
    ax1.scatter([log10_N0], [math.log10(bench["lk_crit_over_lp"])], color="#CC0000", s=48, zorder=6,
                label=rf"Today ($\bar{{N}}_0 \approx 10^{{{log10_N0:.0f}}}$, $\ell_k^* \approx 1.3\times 10^{{12}}\ell_p$)")

    ax1.text(70, 2.0, "REGION I\nUV & Cosmological\nCatastrophe", color="#A04000", fontsize=8.8, fontweight="bold")
    ax1.text(55, 13.8, "REGION II\nClassical GR Continuum Limit\n(Everpresent $\\Lambda$ Killed)", color="#004C7A", fontsize=8.8, fontweight="bold")
    ax1.set_xlim(10.0, 260.0)
    ax1.set_ylim(0.0, 18.0)
    ax1.set_xlabel(r"Causal Set Volume $\log_{10}\bar{N} = \log_{10}(\rho V)$")
    ax1.set_ylabel(r"Smearing Scale $\log_{10}(\ell_k / \ell_p)$")
    ax1.set_title(r"(a) $(\bar{N}, \ell_k)$ Phase Diagram for 4D Smeared BDG Action")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, fontsize=7.4)

    # Panel (b): Today's cosmic volume slice N_0
    lk_slice = np.logspace(0.0, 16.0, 300)
    ev_mid = evaluate_phase_plane(N0, lk_slice, one_plus_r=1.25, geometry="cone_4d")
    ev_lo = evaluate_phase_plane(N0, lk_slice, one_plus_r=0.1, geometry="cone_4d")
    ev_hi = evaluate_phase_plane(N0, lk_slice, one_plus_r=10.0, geometry="cone_4d")

    ax2.loglog(lk_slice, ev_mid["delta_Lambda_over_Lambda_obs"], "-", color="#D55E00", linewidth=2.0,
               label=r"$\delta\Lambda / \Lambda_{\mathrm{EP}} \propto (\ell_p/\ell_k)^5 \bar{N}_0^{1/4}$ ($\Lambda_{\mathrm{EP}}=1.39\Lambda_{\mathrm{obs}}$)")
    ax2.fill_between(lk_slice, ev_lo["delta_Lambda_over_Lambda_obs"], ev_hi["delta_Lambda_over_Lambda_obs"],
                     color="#D55E00", alpha=0.18)

    ax2.loglog(lk_slice, ev_mid["delta_S_over_S_mean"], "--", color="#0072B2", linewidth=2.0,
               label=r"$\Delta S / \langle S \rangle \propto (\ell_p/\ell_k)^5 \bar{N}_0^{1/4}$")
    ax2.loglog(lk_slice, ev_mid["coarse_delta_Lambda_over_Lambda_obs"], ":", color="#CC79A7", linewidth=1.8,
               label=r"Coarse-grained $N_{\mathrm{eff}}$: $\delta\Lambda_{\mathrm{coarse}}/\Lambda_{\mathrm{EP}} = (\ell_p/\ell_k)^2$")

    ax2.axhline(1.0, color="#333333", linestyle="-.", linewidth=1.2, label=r"Order-Unity Threshold ($=1$)")
    ax2.axvline(bench["lk_crit_over_lp"], color="#006644", linestyle=":", linewidth=1.4,
                label=r"Fine-tuned $\ell_k^* \approx 1.3\times 10^{12}\ell_p$")

    ax2.set_xlim(1.0, 1.0e16)
    ax2.set_ylim(1.0e-32, 1.0e64)
    ax2.set_xlabel(r"Non-Local Smearing Scale $\ell_k / \ell_p$")
    ax2.set_ylabel(r"Dimensionless Fluctuation Ratio at $\bar{N}_0 \approx 10^{240}$")
    ax2.set_title(r"(b) Lock-Step Scaling & No-Go Slice at Today's Horizon")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.6)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(fig_dir / f"fig_phase_diagram_lk.{ext}", bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # Figure 2: Nested-Cone Temporal Autocorrelation & Redshift Evolution
    # =========================================================================
    pair_rows = load_csv(ROOT / "data" / "step3_nested_cones_correlation.csv")
    fit_rows = load_csv(ROOT / "data" / "step3_nested_cones_fits.csv")
    evo_rows = load_csv(ROOT / "data" / "step3_lcdm_evolution.csv")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 5.0))

    fit_lookup = {(r["geometry"], float(r["eps"])): r for r in fit_rows}
    vr_curve = np.linspace(0.01, 1.0, 200)

    styles = [
        ("cone_4d", 1.0, "#0072B2", "o", "-", r"Minkowski Cone ($\epsilon=1.0$)"),
        ("cone_4d", 0.5, "#56B4E9", "s", "--", r"Minkowski Cone ($\epsilon=0.5$)"),
        ("cone_4d", 0.2, "#009E73", "^", ":", r"Minkowski Cone ($\epsilon=0.2$)"),
        ("flrw_cone_4d_alpha2", 1.0, "#D55E00", "D", "-", r"FLRW Matter Cone ($\epsilon=1.0$)"),
        ("flrw_cone_4d_alpha2", 0.2, "#CC79A7", "v", "-.", r"FLRW Matter Cone ($\epsilon=0.2$)"),
    ]

    for geom, eps, color, marker, ls, base_lbl in styles:
        sub = [r for r in pair_rows if r["geometry"] == geom and np.isclose(float(r["eps"]), eps)]
        vr = np.array([float(r["var_ratio"]) for r in sub])
        cc = np.array([float(r["corr_ij"]) for r in sub])
        fr = fit_lookup[(geom, eps)]
        beta = float(fr["beta"])
        bse = float(fr["beta_se"])
        lbl = rf"{base_lbl}: $\beta = {beta:.2f}\pm{bse:.2f}$"
        ax1.scatter(vr, cc, color=color, marker=marker, s=26, alpha=0.80, edgecolors="black", linewidths=0.4)
        ax1.plot(vr_curve, vr_curve ** (0.5 * beta), color=color, linestyle=ls, linewidth=1.7, label=lbl)

    ax1.plot(vr_curve, np.sqrt(vr_curve), color="#444444", linestyle=":", linewidth=1.2,
             label=r"Independent-Increment Benchmark ($\beta = 1$)")
    ax1.set_xlim(0.0, 1.02)
    ax1.set_ylim(-0.05, 1.05)
    ax1.set_xlabel(r"Variance Ratio $\mathrm{Var}(\tilde{S}_\epsilon(t_i)) / \mathrm{Var}(\tilde{S}_\epsilon(t_j))$ ($t_i < t_j$)")
    ax1.set_ylabel(r"Temporal Autocorrelation $\mathrm{Corr}(\tilde{S}_\epsilon(t_i), \tilde{S}_\epsilon(t_j))$")
    ax1.set_title(r"(a) Nested Past-Lightcone Memory ($M=120$, $\bar{N}_{\max}=4000$)")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.4)

    # Panel (b): Cosmological redshift evolution
    z = np.array([float(r["z"]) for r in evo_rows])
    om_ep = np.array([float(r["Omega_L_EP"]) for r in evo_rows])
    om_bdg = np.array([float(r["Omega_L_BDG"]) for r in evo_rows])
    w_ep = np.array([float(r["w_eff_EP"]) for r in evo_rows])
    w_bdg = np.array([float(r["w_eff_BDG"]) for r in evo_rows])

    zp1 = 1.0 + z
    ax2.loglog(zp1, om_ep, "-", color="#009E73", linewidth=2.0,
               label=r"Standard Everpresent $\Lambda$: $\delta\Lambda \propto V^{-1/2} \propto H^2$ ($\Omega_\Lambda \sim O(1)$)")
    ax2.loglog(zp1, om_bdg, "--", color="#D55E00", linewidth=2.2,
               label=r"BDG Action-Sourced (tuned today): $\delta\Lambda \propto V^{-1/4} \propto H$")
    ax2.axhline(0.6849, color="#555555", linestyle=":", linewidth=1.1, label=r"Observed $\Omega_{\Lambda,0} \approx 0.685$")

    # Inset for effective equation of state w_eff(z)
    ax_in = ax2.inset_axes([0.14, 0.14, 0.48, 0.36])
    ax_in.semilogx(zp1[1:], w_ep[1:], "-", color="#009E73", linewidth=1.5, label=r"$w_{\mathrm{eff}}$ (EP)")
    ax_in.semilogx(zp1[1:], w_bdg[1:], "--", color="#D55E00", linewidth=1.6, label=r"$w_{\mathrm{eff}}$ (BDG)")
    ax_in.axhline(-0.5, color="#D55E00", linestyle=":", linewidth=0.9, alpha=0.7)
    ax_in.axhline(0.0, color="#009E73", linestyle=":", linewidth=0.9, alpha=0.7)
    ax_in.set_xlim(1.0, 1.0e4)
    ax_in.set_ylim(-0.95, 0.45)
    ax_in.set_xlabel(r"$1+z$", fontsize=7.8)
    ax_in.set_ylabel(r"$w_{\mathrm{eff}}(z)$", fontsize=7.8)
    ax_in.tick_params(labelsize=7.2)
    ax_in.set_title(r"Effective EoS ($w_{\mathrm{BDG}} \to -1/2$)", fontsize=7.8)

    ax2.set_xlim(1.0, 1.0e4)
    ax2.set_ylim(1.0e-7, 5.0)
    ax2.set_xlabel(r"Cosmological Redshift $1 + z$")
    ax2.set_ylabel(r"Effective Dark-Energy Fraction $\Omega_{\Lambda,\mathrm{eff}}(z) = |\delta\Lambda| / (3 H^2)$")
    ax2.set_title(r"(b) Redshift Evolution of Action-Sourced vs. Everpresent $\Lambda$")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.5)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(fig_dir / f"fig_lambda_evolution.{ext}", bbox_inches="tight")
    plt.close(fig)

    print("Generated Step 3 figures: fig_phase_diagram_lk.{pdf,png} and fig_lambda_evolution.{pdf,png}")


if __name__ == "__main__":
    main()
