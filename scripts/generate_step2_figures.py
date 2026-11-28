"""
Generate publication-grade Step 2 figures and `data/step2_verification_summary.json`:
  1. `figures/fig_step2_exact_j1_scaling.pdf` & `.png`
  2. `figures/fig_step2_myz_decomposition.pdf` & `.png`
  3. `figures/fig_large_n_scaling.pdf` & `.png` (and `figures/fig_step2_large_n_scaling.pdf` & `.png`)
"""

from __future__ import annotations

import csv
import json
import pathlib
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = pathlib.Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.labelsize": 10.5,
    "axes.titlesize": 11,
    "legend.fontsize": 8.2,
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

    j1_rows = load_csv(ROOT / "data" / "step2_exact_j1_scaling.csv")
    myz_rows = load_csv(ROOT / "data" / "step2_myz_decomposition.csv")
    slope_rows = load_csv(ROOT / "data" / "step2_myz_slope_fits.csv")
    large_rows = load_csv(ROOT / "data" / "step2_large_n_scaling.csv")
    ultra_path = ROOT / "data" / "step2_ultra_large_n_scaling.csv"
    ultra_rows = load_csv(ultra_path) if ultra_path.exists() else []

    # =========================================================================
    # Figure 1: Numerical Mecke Quadrature J^1(N_bar) & Effective Exponent p_eff(N_bar)
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8))

    geom_styles = [
        ("diamond_4d", r"4D Minkowski Diamond", "#0072B2", "-"),
        ("flrw_cone_4d_alpha2", r"4D FLRW Matter Cone ($\alpha=2$)", "#CC79A7", "-."),
        ("flrw_cone_4d_alpha1", r"4D FLRW Radiation Cone ($\alpha=1$)", "#56B4E9", ":"),
        ("cone_4d", r"4D Minkowski Past Cone", "#009E73", "--"),
        ("diamond_2d", r"2D Minkowski Diamond", "#E69F00", "-"),
    ]

    for geom, label, color, ls in geom_styles:
        sub = [
            r for r in j1_rows
            if r["geometry"] == geom and np.isclose(float(r["eps"]), 1.0)
        ]
        sub.sort(key=lambda r: float(r["n_bar"]))
        nb = np.array([float(r["n_bar"]) for r in sub])
        j1 = np.array([float(r["J1"]) for r in sub])
        j1_as = np.array([float(r["J1_asymp"]) for r in sub])
        peff = np.array([float(r["p_eff"]) for r in sub])

        ax1.loglog(nb, np.sqrt(j1), color=color, linestyle=ls, linewidth=2.0, label=label)
        if geom in ("diamond_4d", "diamond_2d"):
            ax1.loglog(nb[nb >= 100], np.sqrt(j1_as[nb >= 100]), color=color, linestyle=":", linewidth=1.0, alpha=0.65)
        ax2.semilogx(nb, peff, color=color, linestyle=ls, linewidth=1.9, label=label)

    for geom, color, marker, mlabel in [
        ("diamond_4d", "#0072B2", "o", r"MC $\sqrt{\hat{J}^1}$ (4D Diamond, $\bar{N}\leq 10^5$)"),
        ("diamond_2d", "#E69F00", "s", r"MC $\sqrt{\hat{J}^1}$ (2D Diamond, $\bar{N}\leq 10^6$)"),
    ]:
        sub_mc = [r for r in large_rows if r["geometry"] == geom]
        max_legacy = max((float(r["n_bar"]) for r in sub_mc), default=0.0)
        sub_ultra = [
            r for r in ultra_rows
            if r["geometry"] == geom and float(r["n_bar"]) > max_legacy
        ]
        comb = sorted(sub_mc + sub_ultra, key=lambda r: float(r["n_bar"]))
        nb_mc = np.array([float(r["n_bar"]) for r in comb])
        j1_mc = np.array([float(r["J1_mc"]) for r in comb])
        ax1.loglog(nb_mc, np.sqrt(j1_mc), marker=marker, linestyle="none", color=color,
                   markersize=5.2, markeredgecolor="black", markeredgewidth=0.6, label=mlabel)

    sub_cone_mc = [r for r in myz_rows if r["geometry"] == "cone_4d" and np.isclose(float(r["eps"]), 1.0)]
    nb_c = np.array([float(r["n_bar"]) for r in sub_cone_mc])
    j1_c = np.array([float(r["J1_mc"]) for r in sub_cone_mc])
    ax1.loglog(nb_c, np.sqrt(j1_c), marker="^", linestyle="none", color="#009E73",
               markersize=5.2, markeredgecolor="black", markeredgewidth=0.6, label=r"MC $\sqrt{\hat{J}^1}$ (4D Cone)")

    ax1.set_xlabel(r"Mean Causal Set Size $\bar{N} = \rho V$")
    ax1.set_ylabel(r"Same-Pair Fluctuation $\sqrt{J^1_\epsilon(\bar{N})}$ ($\epsilon=1$)")
    ax1.set_title(r"(a) Numerical Mecke Quadrature vs. Monte Carlo ($\bar{N}\in[10^1,10^8]$)")
    ax1.legend(loc="lower right", frameon=True, framealpha=0.92)

    ax2.axhline(0.75, color="#333333", linestyle="--", linewidth=1.2, label=r"4D Boost-Scaling Asymptote $p_{\mathrm{eff}} = 3/4$")
    nb_ref = np.logspace(2.0, 8.0, 100)
    ax2.semilogx(nb_ref, 0.5 + 0.5 / np.log(nb_ref), color="#888888", linestyle="-.", linewidth=1.2,
                 label=r"2D Logarithmic Asymptote $1/2 + 1/(2\ln\bar{N})$")
    ax2.axhline(0.50, color="#BBBBBB", linestyle=":", linewidth=1.1, label=r"Poisson Ansatz $p = 1/2$")
    ax2.set_ylim(0.45, 1.08)
    ax2.set_xlabel(r"Mean Causal Set Size $\bar{N} = \rho V$")
    ax2.set_ylabel(r"Effective Exponent $p_{\mathrm{eff}}(\bar{N}) = \frac{1}{2}\frac{d\ln J^1}{d\ln \bar{N}}$")
    ax2.set_title(r"(b) Finite-range effective-exponent diagnostics (not a proof of asymptotic limits)")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(fig_dir / f"fig_step2_exact_j1_scaling.{ext}", bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # Figure 2: MYZ 6-Term Variance Decomposition & Cross-Term Ratio 1 + r(eps)
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.6, 4.7))

    sub_4d_1 = [
        r for r in myz_rows
        if r["geometry"] == "diamond_4d" and np.isclose(float(r["eps"]), 1.0)
    ]
    sub_4d_1.sort(key=lambda r: float(r["n_bar"]))
    nb_4d = np.array([float(r["n_bar"]) for r in sub_4d_1])
    var_F = np.array([float(r["var_F"]) for r in sub_4d_1])
    j1_4d = np.array([float(r["J1_mc"]) for r in sub_4d_1])
    j23_4d = np.array([abs(float(r["J2_mc"]) + float(r["J3_mc"])) for r in sub_4d_1])
    j4_4d = np.array([abs(2.0 * float(r["J4_mc"])) for r in sub_4d_1])
    j6c_4d = np.array([abs(float(r["J6_c_mc"])) for r in sub_4d_1])

    ax1.loglog(nb_4d, var_F, "o-", color="#000000", linewidth=2.0, markersize=5.5, label=r"Total $\mathrm{Var}(\tilde{F}_1^{(4)})$")
    ax1.loglog(nb_4d, j1_4d, "s--", color="#0072B2", linewidth=1.8, markersize=5.0, label=r"Same-Pair $\hat{J}^1$ ($\propto \bar{N}^{3/2}$)")
    ax1.loglog(nb_4d, j23_4d, "^-.", color="#D55E00", linewidth=1.6, markersize=5.0, label=r"Shared-Endpoint $|\hat{J}^2 + \hat{J}^3|$")
    ax1.loglog(nb_4d, j6c_4d, "d:", color="#CC79A7", linewidth=1.6, markersize=5.0, label=r"4-Point Connected $|\hat{J}^6_{\mathrm{c}}|$")
    ax1.loglog(nb_4d, j4_4d, "v-", color="#009E73", linewidth=1.6, markersize=5.0, label=r"Causal-Chain $|2\hat{J}^4|$ ($\propto \bar{N}^1$)")

    nb_guide = np.array([200.0, 6400.0])
    ax1.loglog(nb_guide, 380.0 * (nb_guide ** 1.5), color="#555555", linestyle=":", linewidth=1.1, label=r"$\propto \bar{N}^{3/2}$ Guide")
    ax1.loglog(nb_guide, 8.0 * (nb_guide ** 1.0), color="#009E73", linestyle="--", linewidth=1.0, alpha=0.7, label=r"$\propto \bar{N}^{1}$ Guide")

    ax1.set_xlabel(r"Mean Causal Set Size $\bar{N} = \rho V$")
    ax1.set_ylabel(r"MYZ Variance Components ($\epsilon=1$, 4D)")
    ax1.set_title(r"(a) 6-Term MYZ Variance Partition in 4D Causal Diamond")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92, ncol=1)

    eps_grid_fine = np.linspace(0.04, 1.0, 200)
    opr_2d_exact = 1.0 + ((2.0 - eps_grid_fine) ** 4) / 12.0
    ax2.plot(eps_grid_fine, opr_2d_exact, color="#E69F00", linestyle="--", linewidth=1.8,
             label=r"2D Exact Asymptote $1 + (2-\epsilon)^4/12$")

    for geom, label, color, marker, x_offset in [
        ("diamond_4d", r"4D Minkowski Diamond (finite-sample fit; not a plateau claim)", "#0072B2", "o", 0.97),
        ("cone_4d", r"4D Minkowski Past Cone (finite-sample fit; not a plateau claim)", "#009E73", "^", 1.03),
        ("diamond_2d", r"2D Minkowski Diamond (finite-sample fit; not a plateau claim)", "#D55E00", "s", 1.00),
    ]:
        sub_s = [r for r in slope_rows if r["geometry"] == geom]
        sub_s.sort(key=lambda r: float(r["eps"]))
        eps_v = np.array([float(r["eps"]) for r in sub_s]) * x_offset
        opr_v = np.array([float(r["one_plus_r_weighted_mean"]) for r in sub_s])
        opr_se = np.array([float(r["one_plus_r_weighted_se"]) for r in sub_s])
        ax2.errorbar(eps_v, opr_v, yerr=1.96 * opr_se, fmt=marker + "-", color=color,
                     linewidth=1.5, markersize=5.5, capsize=3.5, label=label)

    ax2.axhline(1.0, color="#666666", linestyle=":", linewidth=1.1, label=r"Uncorrelated Baseline $1 + r = 1$")
    ax2.axhline(0.0, color="#CC0000", linestyle="-", linewidth=1.2, alpha=0.7, label=r"Cancellation Threshold $1 + r = 0$")
    ax2.set_xscale("log")
    ax2.set_ylim(-0.6, 11.2)
    ax2.set_xlabel(r"Non-Local Smearing Parameter $\epsilon = (\ell / \ell_k)^d$")
    ax2.set_ylabel(r"Variance Ratio $1 + r(\epsilon) = \mathrm{Var}(\tilde{F}_\epsilon) / J^1_\epsilon$")
    ax2.set_title(r"(b) Finite-sample ratios; not proof of strict positivity")
    ax2.legend(loc="upper right", frameon=True, framealpha=0.92)

    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(fig_dir / f"fig_step2_myz_decomposition.{ext}", bbox_inches="tight")
    plt.close(fig)

    # =========================================================================
    # Figure 3: Multi-Scale + Large-N Sparse BDG Action Fluctuation Scaling (50 to 10^6)
    # =========================================================================
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.8))

    # Merge low-N (50..400 from myz_rows at eps=1), large-N (large_rows), and ultra-large-N (ultra_rows)
    def get_merged_curve(geom: str):
        low = [
            {
                "n_bar": float(r["n_bar"]),
                "std_S": np.sqrt(max(0.0, float(r["var_S"]))),
                "var_S_se": float(r["var_S_se"]),
                "J1_exact": float(r["J1_exact"]),
            }
            for r in myz_rows
            if r["geometry"] == geom and np.isclose(float(r["eps"]), 1.0) and float(r["n_bar"]) < 1000.0
        ]
        high = [
            {
                "n_bar": float(r["n_bar"]),
                "std_S": float(r["std_S"]),
                "var_S_se": float(r["var_S_se"]),
                "J1_exact": float(r["J1_exact"]),
            }
            for r in large_rows
            if r["geometry"] == geom
        ]
        max_high = max((m["n_bar"] for m in high), default=0.0)
        ultra = [
            {
                "n_bar": float(r["n_bar"]),
                "std_S": float(r["std_S"]),
                "var_S_se": float(r["var_S_se"]),
                "J1_exact": float(r["J1_exact"]),
            }
            for r in ultra_rows
            if r["geometry"] == geom and float(r["n_bar"]) > max_high
        ]
        merged = sorted(low + high + ultra, key=lambda x: x["n_bar"])
        nb = np.array([m["n_bar"] for m in merged])
        std_s = np.array([m["std_S"] for m in merged])
        std_se = np.array([0.5 * m["var_S_se"] / max(m["std_S"], 1.0) for m in merged])
        j1_ex = np.array([m["J1_exact"] for m in merged])
        return nb, std_s, std_se, j1_ex

    nb_l2, std_s2, std_s2_se, j1_ex2 = get_merged_curve("diamond_2d")
    nb_l4, std_s4, std_s4_se, j1_ex4 = get_merged_curve("diamond_4d")

    ax1.set_xscale("log")
    ax1.set_yscale("log")
    ax2.set_xscale("log")
    ax2.set_yscale("log")

    ax1.errorbar(nb_l4, std_s4, yerr=std_s4_se, fmt="o", color="#0072B2", markersize=5.6, capsize=3.0,
                 label=r"4D Diamond $\Delta S^{(4)}$ ($50 \leq \bar{N} \leq 10^5$)")
    ax1.plot(nb_l4, np.sqrt(1.25 * j1_ex4), "-", color="#0072B2", linewidth=1.8,
             label=r"4D Illustrative Reference ($1+r=1.25$) with $\sqrt{J^1} \propto \bar{N}^{3/4}$")

    ax1.errorbar(nb_l2, std_s2, yerr=std_s2_se, fmt="s", color="#D55E00", markersize=5.3, capsize=3.0,
                 label=r"2D Diamond $\Delta S^{(2)}$ ($50 \leq \bar{N} \leq 10^6$)")
    ax1.plot(nb_l2, np.sqrt((13.0 / 12.0) * j1_ex2), "--", color="#D55E00", linewidth=1.8,
             label=r"2D Exact Reference $\sqrt{(13/12) J^1} \propto (\bar{N}\ln\bar{N})^{1/2}$")

    nb_p = np.logspace(1.7, 6.0, 120)
    ax1.plot(nb_p, 8.0 * np.sqrt(nb_p), ":", color="#555555", linewidth=1.4,
             label=r"Everpresent-$\Lambda$ Poisson Ansatz $\propto \bar{N}^{1/2}$")

    ax1.set_xlim(35.0, 1.8e6)
    ax1.set_ylim(15.0, 3.0e5)
    ax1.set_xlabel(r"Mean Causal Set Size $\bar{N} = \rho V$")
    ax1.set_ylabel(r"BDG Action Fluctuation $\Delta S = \sqrt{\mathrm{Var}(S)}$")
    ax1.set_title(r"(a) Multi-Scale & Ultra-Large-$N$ BDG Fluctuation Scaling ($\bar{N} \leq 10^6$)")
    ax1.legend(loc="upper left", frameon=True, framealpha=0.92)

    ax2.errorbar(nb_l4, std_s4 / nb_l4, yerr=std_s4_se / nb_l4, fmt="o", color="#0072B2", markersize=5.6, capsize=3.0,
                 label=r"4D Relative Fluctuation $\Delta S^{(4)} / \bar{N}$")
    ax2.plot(nb_l4, np.sqrt(1.25 * j1_ex4) / nb_l4, "-", color="#0072B2", linewidth=1.8,
             label=r"4D Illustrative $\sqrt{J^1}/\bar{N} \propto \bar{N}^{-1/4}$")

    ax2.errorbar(nb_l2, std_s2 / nb_l2, yerr=std_s2_se / nb_l2, fmt="s", color="#D55E00", markersize=5.3, capsize=3.0,
                 label=r"2D Relative Fluctuation $\Delta S^{(2)} / \bar{N}$")
    ax2.plot(nb_l2, np.sqrt((13.0 / 12.0) * j1_ex2) / nb_l2, "--", color="#D55E00", linewidth=1.8,
             label=r"2D Logarithmic Scaling $\propto (\ln\bar{N} / \bar{N})^{1/2}$")

    ax2.plot(nb_p, 15.0 / np.sqrt(nb_p), ":", color="#555555", linewidth=1.4,
             label=r"Standard Everpresent-$\Lambda$ Scaling $\propto \bar{N}^{-1/2}$")

    ax2.set_xlim(35.0, 1.8e6)
    ax2.set_ylim(0.004, 6.0)
    ax2.set_xlabel(r"Mean Causal Set Size $\bar{N} = \rho V$")
    ax2.set_ylabel(r"Normalized Fluctuation $\Delta S / \bar{N}$")
    ax2.set_title(r"(b) Finite-range normalized fluctuation estimates ($\bar{N} \leq 10^6$)")
    ax2.legend(loc="lower left", frameon=True, framealpha=0.92)

    fig.tight_layout()
    for fname in ("fig_large_n_scaling", "fig_step2_large_n_scaling"):
        for ext in ("pdf", "png"):
            fig.savefig(fig_dir / f"{fname}.{ext}", bbox_inches="tight")
    plt.close(fig)

    print("Re-generated all polished Step 2 figures!")


if __name__ == "__main__":
    main()
