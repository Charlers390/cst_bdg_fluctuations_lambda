"""Reviewer independent verification for Step 3 item 1 (analytic scaling & cosmology).

Does NOT import the project's phase-diagram evaluation logic for the core
checks: constants, past-cone 4-volume V(z), lock-step identity, critical
smearing scale, coarse suppression and w_eff limits are recomputed from
first principles (scipy.integrate.quad) and only then compared against the
archived data / project module.
"""
import csv
import json
import math
import pathlib
import sys

import numpy as np
from scipy import integrate, optimize

ROOT = pathlib.Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

DATA = ROOT / "data"
fails = []


def check(name, ok, detail=""):
    print(f"[{'PASS' if ok else 'FAIL'}] {name} {detail}")
    if not ok:
        fails.append(name)


# ----------------------------------------------------------------------
# 1. Constants from CODATA, independent of project module
# ----------------------------------------------------------------------
c = 2.99792458e8
hbar = 1.054571817e-34
G = 6.67430e-11
l_Pl = math.sqrt(hbar * G / c**3)
l_p = math.sqrt(8.0 * math.pi * hbar * G / c**3)
print(f"l_Pl (unreduced) = {l_Pl:.9e} m ; l_p (reduced) = {l_p:.9e} m ; ratio = {l_p/l_Pl:.12f} (sqrt(8pi)={math.sqrt(8*math.pi):.12f})")
check("Planck-length ratio sqrt(8pi)", abs(l_p / l_Pl - math.sqrt(8 * math.pi)) < 1e-12)

H0 = 67.4e3 / 3.085677581491367e22
Om, Or = 0.315, 9.15e-5
OL = 1.0 - Om - Or
Lam_obs = 3.0 * OL * (H0 / c) ** 2
print(f"H0_SI={H0:.6e} 1/s ; Omega_L0={OL:.7f} ; Lambda_obs={Lam_obs:.6e} 1/m^2")
# radiation density cross-check: Omega_r h^2 = 2.4728e-5*(1+0.2271*3)
h = 0.674
Or_pred = 2.4728e-5 * (1 + 0.2271 * 3) / h**2
check("Omega_r0 consistent with photons+3 nu", abs(Or - Or_pred) / Or_pred < 0.01, f"(pred {Or_pred:.4e})")

from src.lambda_phase_diagram import (  # noqa: E402
    L_PLANCK_REDUCED, L_PLANCK_UNREDUCED, LAMBDA_OBS_M2, OMEGA_L0,
    evaluate_phase_plane, critical_smearing_scale, compute_lcdm_past_cone_evolution,
    summarize_cosmic_benchmark,
)
check("module l_Pl matches independent", abs(L_PLANCK_UNREDUCED - l_Pl) / l_Pl < 1e-12)
check("module l_p matches independent", abs(L_PLANCK_REDUCED - l_p) / l_p < 1e-12)
check("module Lambda_obs matches independent", abs(LAMBDA_OBS_M2 - Lam_obs) / Lam_obs < 1e-12)

# ----------------------------------------------------------------------
# 2. Independent high-accuracy past-cone 4-volume V(z) via adaptive quad
#    V(z_obs) = (4pi/3)(c/H0)^4 * int_{x_obs}^{xmax} chi~(x)^3 e^{-3x}/E(x) dx
#    chi~(x) = int_{x_obs}^{x} e^t / E(t) dt,  x = ln(1+z)
# ----------------------------------------------------------------------
RH = c / H0


def E_of_x(x):
    zp1 = math.exp(x)
    return math.sqrt(Or * zp1**4 + Om * zp1**3 + OL)


def V_independent(z_obs, x_max=math.log(1.0 + 1e12)):
    x_obs = math.log1p(z_obs)

    def chi(x):
        val, _ = integrate.quad(lambda t: math.exp(t) / E_of_x(t), x_obs, x,
                                epsabs=1e-13, epsrel=1e-13, limit=300)
        return val

    def integrand(x):
        return chi(x) ** 3 * math.exp(-3.0 * x) / E_of_x(x)

    val, err = integrate.quad(integrand, x_obs, x_max, epsabs=1e-13, epsrel=1e-11, limit=400)
    return (4.0 * math.pi / 3.0) * RH**4 * val, err


# archived evolution CSV
evo_rows = list(csv.DictReader((DATA / "step3_lcdm_evolution.csv").open(encoding="utf-8")))
z_csv = np.array([float(r["z"]) for r in evo_rows])
V_csv = np.array([float(r["V_m4"]) for r in evo_rows])
print(f"evolution CSV: {len(evo_rows)} rows, z in [{z_csv.min()}, {z_csv.max()}]")

bench = json.loads((DATA / "step3_lambda_nogo_summary.json").read_text(encoding="utf-8"))["cosmic_benchmark"]
print(f"JSON V0 = {bench['V0_m4']:.9e} ; CSV V(z=0) = {V_csv[0]:.9e}")

test_z = [0.0, 1.0e4]  # exact archived grid endpoints only (V varies steeply with z)
V_quad = {}
for z in test_z:
    v, err = V_independent(z)
    V_quad[z] = v
    i = int(np.argmin(abs(z_csv - z)))
    rel_csv = abs(V_csv[i] - v) / v
    print(f"V(z={z:g}): quad={v:.9e} (abserr~{err:.1e}) ; CSV[z={z_csv[i]:.6g}]={V_csv[i]:.9e} rel_dev={rel_csv:.3e}")
# additional independent volumes for benchmark redshifts (used below)
for z in (0.5, 1.0, 10.0, 1100.0):
    V_quad[z], _ = V_independent(z)

rel_V0_json = abs(bench["V0_m4"] - V_quad[0.0]) / V_quad[0.0]
rel_V0_csv = abs(V_csv[0] - V_quad[0.0]) / V_quad[0.0]
print(f"V0 rel dev: JSON {rel_V0_json:.3e} ; CSV {rel_V0_csv:.3e}")
check("V0 JSON vs independent quad < 1e-3", rel_V0_json < 1e-3)
check("V0 CSV vs independent quad < 1e-3", rel_V0_csv < 1e-3)
check("V0 JSON == CSV (CSV 8-sig-digit rounding)", abs(bench["V0_m4"] - V_csv[0]) / V_csv[0] < 1e-8)

# doc table claims V0 = 4.362e103, N0_Pl = 6.392e242
doc_V0, doc_N0Pl = 4.362e103, 6.392e242
print(f"doc V0=4.362e103 vs JSON {bench['V0_m4']:.4e}: rel {abs(doc_V0-bench['V0_m4'])/bench['V0_m4']:.3e}")
print(f"doc N0_Pl=6.392e242 vs JSON {bench['N0_unreduced_lPl']:.4e}: rel {abs(doc_N0Pl-bench['N0_unreduced_lPl'])/bench['N0_unreduced_lPl']:.3e}")

# N0 conversions
N0_red = V_quad[0.0] / l_p**4
N0_unred = V_quad[0.0] / l_Pl**4
print(f"N0 reduced (quad) = {N0_red:.6e} (log10 {math.log10(N0_red):.4f}) ; JSON {bench['N0_reduced_lp']:.6e}")
print(f"N0 unreduced (quad) = {N0_unred:.6e} (log10 {math.log10(N0_unred):.4f}) ; JSON {bench['N0_unreduced_lPl']:.6e}")
check("N0 reduced matches JSON < 1e-3", abs(N0_red - bench["N0_reduced_lp"]) / N0_red < 1e-3)
check("N0 unreduced = reduced*(8pi)^2", abs(N0_unred / N0_red - (8 * math.pi) ** 2) / (8 * math.pi) ** 2 < 1e-12)

# Lambda_EP = V0^{-1/2} vs Lambda_obs labeling gap
Lam_EP = V_quad[0.0] ** -0.5
print(f"Lambda_EP = V0^-1/2 = {Lam_EP:.6e} ; Lambda_obs = {Lam_obs:.6e} ; ratio EP/obs = {Lam_EP/Lam_obs:.6f}")

# ----------------------------------------------------------------------
# 3. Lock-step identity, critical scale, coarse suppression (independent algebra)
# ----------------------------------------------------------------------
from src.analytic_kernels import C4_STRONG_SMEARING, boost_factor_4d_exact, phi4_exact  # noqa: E402
g_cone = float(boost_factor_4d_exact("cone")["G4_over_V32"])
C4 = 105.0 * math.sqrt(2.0 * math.pi) / 64.0
check("C4 closed form 105*sqrt(2pi)/64", abs(C4 - C4_STRONG_SMEARING) / C4 < 1e-12, f"(C4={C4:.9f})")

c_R = 6.0
N_grid = np.array([1e10, 1e60, 1e120, 1e240])
lk_grid = np.array([1.0, 1e3, 1e6, 1e12, 1e16])
max_lock_dev = 0.0
for opr in (0.1, 1.25, 10.0):
    for N in N_grid:
        for lk in lk_grid:
            eps = lk**-4
            phi4 = float(phi4_exact(eps)) if eps >= 1e-4 else C4 * eps**2.5
            A = math.sqrt(opr * g_cone * phi4)
            rel = (2.0 / c_R) * A * N**0.25
            lam = 2.0 * A * N**0.25
            max_lock_dev = max(max_lock_dev, abs(lam / rel - c_R) / c_R)
            res = evaluate_phase_plane(N, lk, one_plus_r=opr)
            assert abs(float(res["delta_Lambda_over_Lambda_obs"]) - lam) / lam < 1e-12
            assert abs(float(res["delta_S_over_S_mean"]) - rel) / rel < 1e-12
            assert abs(float(res["coarse_delta_Lambda_over_Lambda_obs"]) - lk**-2) < 1e-30
check("lock-step ratio == c_R (independent algebra, 60 pts)", max_lock_dev < 1e-12, f"(max dev {max_lock_dev:.2e})")

# critical scale: lk*/lp = [2 sqrt((1+r) g C4)]^{1/5} N^{1/20}
N0j = bench["N0_reduced_lp"]
for opr, key in ((1.25, "lk_crit_over_lp"), (0.1, "lk_crit_over_lp_band_low"), (10.0, "lk_crit_over_lp_band_high")):
    lk_formula = (2.0 * math.sqrt(opr * g_cone * C4)) ** 0.2 * N0j**0.05
    rel = abs(lk_formula - bench[key]) / bench[key]
    check(f"lk* formula (1+r={opr})", rel < 1e-12, f"(formula {lk_formula:.6e} vs JSON {bench[key]:.6e})")
lk_mid = bench["lk_crit_over_lp"]
print(f"band low/mid/high = {bench['lk_crit_over_lp_band_low']:.4e} / {lk_mid:.4e} / {bench['lk_crit_over_lp_band_high']:.4e}")
print(f"band deviations: low {100*(bench['lk_crit_over_lp_band_low']/lk_mid-1):+.2f}% , high {100*(bench['lk_crit_over_lp_band_high']/lk_mid-1):+.2f}% ; (10/0.1)^(1/10)={100**0.1:.6f}")
check("band within +/-25% (doc claim)", bench["lk_crit_over_lp_band_low"] / lk_mid > 0.75 and bench["lk_crit_over_lp_band_high"] / lk_mid < 1.25)
lk_m_formula = lk_mid * l_p
check("lk* in meters", abs(lk_m_formula - bench["lk_crit_m"]) / bench["lk_crit_m"] < 1e-9, f"({lk_m_formula:.6e} m)")
# N^{1/20} scaling
r20 = critical_smearing_scale(N0j * 1e20)[0] / critical_smearing_scale(N0j)[0]
check("lk* x10 when N x1e20", abs(r20 - 10.0) < 1e-9)
# tuned diagnostics
check("tuned DeltaS/<S> = 1/c_R", abs(bench["tuned_delta_S_over_S_mean"] - 1.0 / c_R) < 1e-9)
check("tuned coarse = (lp/lk*)^2", abs(bench["tuned_coarse_delta_Lambda_over_Lambda_obs"] - lk_mid**-2) / lk_mid**-2 < 1e-9)
# local catastrophe value
A1 = math.sqrt(1.25 * g_cone * float(phi4_exact(1.0)))
local_formula = 2.0 * A1 * N0j**0.25
check("local deltaLambda/Lambda_EP value", abs(local_formula - bench["local_delta_Lambda_over_Lambda_obs"]) / local_formula < 1e-9,
      f"(formula {local_formula:.6e}, log10 {math.log10(local_formula):.4f})")
print(f"NOTE: JSON key says 'over_Lambda_obs' but value is deltaLambda/Lambda_EP; true /Lambda_obs = {local_formula*Lam_EP/Lam_obs:.4e}")

# ----------------------------------------------------------------------
# 4. w_eff matter-era limits from independent V(z): w = -1 - (p/3) dlnV/dln(1+z)
# ----------------------------------------------------------------------
for z in (10.0, 50.0, 1000.0):
    x = math.log1p(z)
    dx = 1e-4
    Vp, _ = V_independent(math.expm1(x + dx))
    Vm, _ = V_independent(math.expm1(x - dx))
    dlnV_dx = (math.log(Vp) - math.log(Vm)) / (2 * dx)
    w_bdg = -1.0 - 0.25 / 3.0 * dlnV_dx
    w_ep = -1.0 - 0.5 / 3.0 * dlnV_dx
    print(f"z={z:g}: dlnV/dln(1+z)={dlnV_dx:.6f} -> w_BDG={w_bdg:.6f}, w_EP={w_ep:.6f}")
    if z <= 50.0:  # deep matter era; at z=1000 radiation is ~29% of matter (physical departure)
        check(f"w_BDG ~ -1/2 at z={z:g}", abs(w_bdg + 0.5) < 0.02)
        check(f"w_EP ~ 0 at z={z:g}", abs(w_ep) < 0.02)
    else:
        print("  (z=1000: radiation correction expected, not a pure matter-era limit)")
check("JSON w_BDG(z=10) ~ -0.5024", abs(bench["w_eff_BDG_z10"] + 0.5024) < 1e-3)
check("JSON w_EP(z=10) ~ -0.0048", abs(bench["w_eff_EP_z10"] + 0.0048) < 1e-3)

# ----------------------------------------------------------------------
# 5. NaN/Inf scan + full evolution recompute consistency
# ----------------------------------------------------------------------
def scan_floats(obj, path=""):
    bad = []
    if isinstance(obj, dict):
        for k, v in obj.items():
            bad += scan_floats(v, f"{path}.{k}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            bad += scan_floats(v, f"{path}[{i}]")
    elif isinstance(obj, float):
        if not math.isfinite(obj):
            bad.append(path)
    return bad


summary_full = json.loads((DATA / "step3_lambda_nogo_summary.json").read_text(encoding="utf-8"))
bad = scan_floats(summary_full)
check("summary JSON finite", not bad, str(bad))
for fname in ("step3_lcdm_evolution.csv", "step3_nested_cones_correlation.csv", "step3_nested_cones_fits.csv"):
    rows = list(csv.DictReader((DATA / fname).open(encoding="utf-8")))
    nbad = 0
    for r in rows:
        for k, v in r.items():
            try:
                fv = float(v)
            except (TypeError, ValueError):
                continue
            if not math.isfinite(fv):
                nbad += 1
    check(f"{fname} finite ({len(rows)} rows)", nbad == 0, f"(nonfinite={nbad})")

# recompute evolution on archived grid with project module, compare all columns
evo = compute_lcdm_past_cone_evolution(z_grid=z_csv, one_plus_r=1.25)
colmap = {"E_z": "E_z", "H_inv_m": "H_inv_m", "V_m4": "V_m4", "N_bar": "N_bar",
          "Omega_L_EP": "Omega_L_EP", "Omega_L_BDG": "Omega_L_BDG",
          "w_eff_EP": "w_eff_EP", "w_eff_BDG": "w_eff_BDG",
          "delta_Lambda_BDG_m2": "delta_Lambda_BDG_m2", "lk_over_l_tuned": "lk_over_l_tuned"}
max_rel = {}
max_abs_w = {"w_eff_EP": 0.0, "w_eff_BDG": 0.0}
for r_i, r in enumerate(evo_rows):
    for csv_col, key in colmap.items():
        a, b = float(r[csv_col]), float(evo[key][r_i])
        denom = max(abs(b), 1e-300)
        max_rel[csv_col] = max(max_rel.get(csv_col, 0.0), abs(a - b) / denom)
        if csv_col in max_abs_w:
            max_abs_w[csv_col] = max(max_abs_w[csv_col], abs(a - b))
for k, v in max_rel.items():
    print(f"  evolution recompute max rel dev [{k}] = {v:.3e}")
print(f"  w_eff max ABS dev: EP {max_abs_w['w_eff_EP']:.3e}, BDG {max_abs_w['w_eff_BDG']:.3e} (CSV written %.6f; w_EP crosses zero)")
check("evolution CSV reproduces module recompute (<=1e-6 rounding)", max(v for k, v in max_rel.items() if not k.startswith("w_eff")) < 1e-6)
check("w_eff columns reproduce (abs <= 2e-6, zero-crossing safe)", max(max_abs_w.values()) < 2e-6)

# Omega_BDG at recombination: doc claims < 1e-5 by z~1100
evo1100 = compute_lcdm_past_cone_evolution(z_grid=np.array([0.0, 1100.0, 2000.0, 3000.0]), one_plus_r=1.25)
om_bdg_1100 = float(evo1100["Omega_L_BDG"][1])
om_ep_1100 = float(evo1100["Omega_L_EP"][1])
# independent cross-check at z=1100 from quad volume
E1100 = math.sqrt(Or * 1101.0**4 + Om * 1101.0**3 + OL)
om_bdg_quad = OL * (V_quad[1100.0] / V_quad[0.0]) ** -0.25 / E1100**2
print(f"at z=1100 exactly: Omega_L_BDG(module)={om_bdg_1100:.4e}, (independent quad)={om_bdg_quad:.4e}, Omega_L_EP={om_ep_1100:.4f}")
print(f"Omega_L_BDG at z=2000: {float(evo1100['Omega_L_BDG'][2]):.4e} ; z=3000: {float(evo1100['Omega_L_BDG'][3]):.4e}")
check("Omega_L_BDG(z=1100) module vs quad agree", abs(om_bdg_1100 - om_bdg_quad) / om_bdg_quad < 1e-4)
check("Omega_L_BDG < 1e-5 by z~1100 (doc claim)", om_bdg_1100 < 1e-5)

print("\nRESULT:", "ALL PASS" if not fails else f"FAILURES: {fails}")
sys.exit(1 if fails else 0)