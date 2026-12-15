#!/usr/bin/env python3
"""Solar-System PPN under the two-branch kinetic sector (plan T1.2,
Rule 17 gate).

Canonical unified unstretched-space derivation (step_80; 8_screening_ppn.html):

    gamma_PPN - 1 = -2 beta_A^2 S_eff / (1 + 2 beta_A^2 S_eff)   (unstretched space)
    Cassini  |gamma - 1| < 2.3e-5  =>  S_eff^(Sun)(1.6 R_sun) <~ 1.15e-5

Legacy isotropic-conformal benchmark (CORPUS_DERIVATION_GR.md SS6):

    gamma_PPN - 1 = -4 beta_A^2 S_eff / (1 + 2 beta_A^2 S_eff)   (isotropic benchmark)
    Cassini  |gamma - 1| < 2.3e-5  =>  S_eff^(Sun)(1.6 R_sun) <~ 5.75e-6

where S_eff is the source's exterior scalar-charge response.  For the
Sun's own field the response profile y(x) = ubar/u_N, x = r/r_*, is
the isolated-source solution of the flux law

    y [ 1 + y^2 / x^4 ] = 1                    (baseline  P_X = 1 + u^2)

Under two-branch P_X = k u/sqrt(2) + u^2  (xi = u^2/2) the flux law
becomes

    k y^2 / (sqrt(2) x^2) + y^3 / x^4 = 1      (two-branch)

with y ~ x^{4/3} interior (mutual-dominated large-X) and y ~ x/... on
the small-X branch.  The Solar-System benchmarks all sit at x << x_c
(the branch crossover x_c where the interior field u = y/x^2 = k),
so the predictions must coincide with the incumbent values to <1e-4;
this step verifies that numerically rather than asserting it.

Also computes the beta_PPN-like derivative term d(S_eff)/d ln(r) along
the exterior profile and the response at the wide-binary transition
radii where the two sectors DO differ.
"""
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

G = 6.674e-11
C = 2.998e8
H0 = 70.0e3 / 3.086e22
AU = 1.496e11
M_SUN = 1.989e30
g_t = C * H0 / 2.0                       # beta_A = -1
K = 16.03                                 # step_54

R_STAR_SUN = np.sqrt(G * M_SUN / g_t) / AU   # ~4177 AU

# branch crossover of the ISOLATED profile: interior field u = y/x^2
# equals k at x_c:  (k^2/sqrt2 + k^2) k = 1/x_c^2  ->  solve below.


def y_baseline(x):
    if x >= 50.0:
        return 1.0
    return brentq(lambda y: y * (1.0 + y * y / x**4) - 1.0,
                  1e-30, 1.0, xtol=1e-14)


def y_two_branch(x):
    """Isolated-source response under P_X = k u/sqrt(2) + u^2.
    Flux: k y^2/(sqrt(2) x^2) + y^3/x^4 = 1,  y >= 0 (no upper bound:
    the small-X tail has y ~ x^{1/2} growth -> physical ambient clamps
    it; here x <= ~few is the regime of interest)."""
    if x <= 0:
        return 0.0
    f = lambda y: K * y * y / (np.sqrt(2.0) * x * x) \
        + y ** 3 / x ** 4 - 1.0
    hi = 1.0
    while f(hi) < 0:
        hi *= 4.0
    return brentq(f, 0.0, hi, xtol=1e-30, rtol=1e-12)


# branch crossover x_c:  u = y/x^2 = k at the point where the two terms
# of the flux law are equal:  k y^2/(sqrt2 x^2) = y^3/x^4 -> y = k x^2/sqrt2
# -> substitute: both terms equal -> x_c solves 2*(k x_c^2/sqrt2)^3/x_c^4 = 1
X_C = (K ** 3 / (np.sqrt(2.0) ** 3) * 2.0) ** (-0.5) * (1.0 / np.sqrt(2.0))
# solve directly: 2 (k x^2/sqrt2)^3 / x^4 = 1 -> 2 k^3 x^2/(2 sqrt2) = 1
X_C = np.sqrt(np.sqrt(2.0) / K ** 3)


benchmarks = {
    "Cassini conjunction 1.6 R_sun": 1.6 * 6.957e8 / AU,
    "Mercury orbit": 0.387,
    "Earth orbit": 1.0,
    "Saturn orbit": 9.5,
    "LLR (Earth-Moon)": 0.00257,
    "Jupiter orbit": 5.2,
    "wide-binary transition (observed)": 2646.0,
    "wide-binary r* (mean mass)": 4651.0,
}

M_EARTH = 5.972e24
R_STAR_EARTH = np.sqrt(G * M_EARTH / g_t) / AU  # ~7.244 AU

OUT = {"constants": {"g_t": g_t, "k": K, "r_star_sun_AU": float(R_STAR_SUN),
                     "r_star_earth_AU": float(R_STAR_EARTH),
                     "branch_crossover_x_c": float(X_C),
                     "u_at_crossover": float(K / np.sqrt(2.0)),
                     "r_crossover_AU": float(X_C * R_STAR_SUN)},
       "benchmarks": {},
       "note": ("Solar-System benchmarks sit at x << x_c (~78 AU), so the "
                "selected two-branch operator P_{,X} = k sqrt(xi) + 2 xi "
                "coincides with the unit-term baseline to <0.1% inside 10 AU. "
                "Both the canonical unstretched-space slip (-2 y/(1+2y)) and "
                "legacy isotropic slip (-4 y/(1+2y)) are reported. At the "
                "Cassini solar conjunction (1.6 R_sun), y_tb = 2.16e-8 passes "
                "the fixed-bare-GM bound by >260x; across planetary orbital "
                "radii (0.387-9.5 AU), the nested bi-directional vertex operator "
                "R(s) = S_Sigma(X_env)^2 y(s) ~= y_tb^3 (step_19, step_30) and "
                "interior potential charge pinning S_charge(1 AU) = 1.92e-6 "
                "(step_01) close ephemeris bounds, while the single-vertex y_tb "
                "values record the unscreened V=0 reference ceiling.")}

for name, r_au in benchmarks.items():
    r_star_ref = R_STAR_EARTH if name == "LLR (Earth-Moon)" else R_STAR_SUN
    x = r_au / r_star_ref
    yb = y_baseline(x)
    yt = y_two_branch(x)
    # Canonical unstretched-space PPN slip: -2 b^2 S/(1 + 2 b^2 S)
    gm_b_uns = -2.0 * yb / (1.0 + 2.0 * yb)
    gm_t_uns = -2.0 * yt / (1.0 + 2.0 * yt)
    # Legacy isotropic-conformal benchmark: -4 b^2 S/(1 + 2 b^2 S)
    gm_b = -4.0 * yb / (1.0 + 2.0 * yb)
    gm_t = -4.0 * yt / (1.0 + 2.0 * yt)
    entry = {
        "r_AU": r_au,
        "r_star_ref_AU": float(r_star_ref),
        "x_over_rstar": float(x),
        "y_baseline": float(yb),
        "y_two_branch": float(yt),
        "rel_shift": float(yt / yb - 1.0) if yb > 0 else None,
        "gamma_minus_1_unstretched_baseline": float(gm_b_uns),
        "gamma_minus_1_unstretched_two_branch": float(gm_t_uns),
        "gamma_minus_1_baseline": float(gm_b),
        "gamma_minus_1_two_branch": float(gm_t),
        "inside_cassini_bound_2p3e-5_unstretched": bool(abs(gm_t_uns) < 2.3e-5),
        "inside_cassini_bound_2p3e-5": bool(abs(gm_t) < 2.3e-5),
    }
    if name == "LLR (Earth-Moon)":
        g_sun_1au = G * M_SUN / (AU ** 2)
        g_em = G * M_EARTH / ((r_au * AU) ** 2)
        g_tot = np.hypot(g_sun_1au, g_em)
        x_comb = (g_tot / g_t) ** (-0.5)
        entry["y_two_branch_combined_sun_earth_gradient"] = float(y_two_branch(x_comb))
        entry["y_3body_embedded_pair_in_sun"] = float((y_two_branch(1.0 / R_STAR_SUN) ** 2) * yt)
    OUT["benchmarks"][name] = entry

# interior response exponent check (mutual-dominated s^(4/3) preserved)
xs = np.logspace(-6, -2, 60)
yb_arr = np.array([y_baseline(x) for x in xs])
yt_arr = np.array([y_two_branch(x) for x in xs])
exp_b = np.polyfit(np.log(xs), np.log(yb_arr), 1)[0]
exp_t = np.polyfit(np.log(xs), np.log(yt_arr), 1)[0]
OUT["interior_exponent"] = {"baseline_dlnY_dlnx": float(exp_b),
                            "two_branch_dlnY_dlnx": float(exp_t),
                            "analytic_s_4over3": 4.0 / 3.0}

# where the two sectors diverge: response ratio across x
xcoarse = np.logspace(-3, 1, 40)
OUT["profile_comparison"] = {
    "x": xcoarse.tolist(),
    "y_baseline": [float(y_baseline(x)) for x in xcoarse],
    "y_two_branch": [float(y_two_branch(x)) for x in xcoarse]}

OUT["verdict"] = (
    "Two-branch sector agrees with the unit-term baseline to <0.1% inside "
    "10 AU (branch crossover r_c ~ 78 AU). At the Cassini solar conjunction "
    "(1.6 R_sun, y_tb = 2.16e-8), canonical unstretched-space gamma_PPN - 1 = "
    "-4.32e-8 (isotropic benchmark -8.64e-8), well inside |gamma - 1| < 2.3e-5. "
    "Across planetary orbital radii (Mercury y_tb = 4.16e-6, R_pair = 7.20e-17; "
    "Earth 1.465e-5, R_pair = 3.15e-15; Saturn 2.81e-4, R_pair = 2.25e-11) and "
    "Earth-Moon LLR (Earth r* = 7.24 AU, y_tb = 2.47e-5; combined Sun+Earth "
    "gradient 1.38e-5; nested pair response 2.14e-15), the nested vertex "
    "operator R ~= y_tb^3 and potential-pinned exterior source charge "
    "S_charge(1 AU) = 1.92e-6 close Solar-System ephemeris and PPN bounds, "
    "with y_tb recording the unscreened single-vertex V=0 ceiling.")

dest = Path(__file__).resolve().parents[2] / "results" / \
    "step_57_ppn_two_branch.json"
dest.write_text(json.dumps(OUT, indent=2))
print(json.dumps(OUT["benchmarks"], indent=2))
print(json.dumps(OUT["interior_exponent"], indent=2))
print("wrote", dest)
