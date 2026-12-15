#!/usr/bin/env python3
"""Step 24: Compact-body charge closure for TEP binary pulsar constraints.

This script evaluates the canonical-kinetic potential-pinned static compact-body
charge control for a Neutron Star (NS) and a White Dwarf (WD), reporting both
bare-coupling (beta_A = -1) and explicit DEF-normalized (alpha_0 = sqrt(2)|beta_A|)
charges across extraction radii (including the physical PSR J1738+0333 orbital
separation a_orb), and embeds the cross-reference summary to the full unified
two-branch sigma=1 relativistic TOV closure (step_53b_compact_body_unified.py
and step_89_relativistic_tov_binary_pulsar_closure.py).
"""

import sys
import os
import json
import numpy as np

# Add the directory containing tep_model.py to the path
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from tep_model import (M_SUN, R_SUN, LAMBDA_REFERENCE, solve_sphere,
                       diagnostics, save)

# PSR J1738+0333 parameters (Antoniadis et al. 2012)
M_NS = 1.46 * M_SUN
R_NS = 12000.0  # 12 km approx
M_WD = 0.181 * M_SUN
R_WD = 10000000.0  # 10,000 km approx

# Empirical bound on dipole radiation from J1738+0333
# Freire et al. (2012) gives a bound on the effective scalar charge difference:
# |alpha_NS - alpha_WD| < 2.0e-3 (roughly, depending on the exact ST theory).
# We use this as the order-of-magnitude constraint on the differential charge.
CHARGE_DIFF_BOUND = 2.0e-3

def run():
    print("=========================================================")
    print(" Step 24: Compact-Body Charge Closure (PSR J1738+0333)")
    print("=========================================================")
    print("\n[A] Actual Microscopic Action")
    print(r"Kinetic term: Canonical -1/2 (\nabla \phi)^2 (frozen)")
    print(f"Potential: Unified Potential with \\lambda={LAMBDA_REFERENCE} (frozen)")
    print(r"Bare coupling: \beta_A = -1 (frozen)")

    results = {
        "action": {
            "kinetic": "canonical",
            "potential": "unified_quartic_plus_plateau",
            "lambda": LAMBDA_REFERENCE,
            "beta_A": -1.0,
            "lambda_branch_note": (
                "charges evaluated at the fiducial lambda_ref = 7.526e-71; "
                "at the operative Cassini branch lambda_Cassini = 1e5*lambda_ref "
                "the embedded charge response is ~10-300x smaller (step_67), so "
                "the reference-branch charges quoted here are conservative upper "
                "bounds on the compact-body scalar charges"
            )
        },
        "bodies": {}
    }

    print("\n[B] Solving Static Profiles and Extracting Charges")

    LAMBDAS = {
        "lambda_ref": LAMBDA_REFERENCE,
        "lambda_cassini": LAMBDA_REFERENCE * 1e5,
    }
    branches = {}

    # Physical orbital separation of PSR J1738+0333 (a_orb = 1.72877e9 m)
    A_ORB_J1738 = 1.7287713671526408e9
    EXTRACTION_SCAN_X = (1e2, 1e3, 1e4, 1e5)

    for tag, lam in LAMBDAS.items():
        print(f"\n  -- {tag} (lam = {lam:.3e}) --")
        branch = {}
        for name, M, R in (("NS", M_NS, R_NS), ("WD", M_WD, R_WD)):
            print(f"Solving {name} (M={M/M_SUN:.3f} M_sun, R={R/1000:.1f} km)...")
            try:
                sol = solve_sphere(M, R, lam, x_max=1e6)
                s_ratio = float(diagnostics(sol, 1e5)['source_charge_ratio'])
                x_orb = A_ORB_J1738 / R
                s_ratio_orb = float(diagnostics(sol, x_orb)['source_charge_ratio'])
                scan = {f"x_{int(xv)}": float(diagnostics(sol, xv)['source_charge_ratio'])
                        for xv in EXTRACTION_SCAN_X}
                alpha = s_ratio * (-1.0)  # bare beta_A = -1 convention: alpha_bare = beta_A * S
                alpha_def = float(np.sqrt(2.0) * alpha)  # DEF normalization: alpha_0 = sqrt(2)|beta_A|
                alpha_def_orb = float(np.sqrt(2.0) * s_ratio_orb * (-1.0))
                print(f"  -> Converged! S(1e5) = {s_ratio:.4e}, S(a_orb={x_orb:.1f} R) = {s_ratio_orb:.4e}, alpha_DEF(a_orb) = {alpha_def_orb:.4e}")
                branch[name] = {
                    "mass_Msun": M/M_SUN,
                    "radius_m": R,
                    "S_charge_ratio": s_ratio,
                    "S_charge_ratio_at_a_orb": s_ratio_orb,
                    "x_orb_in_radii": x_orb,
                    "extraction_radius_scan": scan,
                    "alpha_eff": alpha,
                    "alpha_def": alpha_def,
                    "alpha_def_at_a_orb": alpha_def_orb,
                }
            except Exception as e:
                print(f"  -> Solver failed for {name}: {e}")
                branch[name] = {"error": str(e)}
        results["bodies"][tag] = branch
        branches[tag] = branch

    print("\n[C] Pulsar Measurement Requirement")
    results["constraint"] = {}
    for tag, branch in branches.items():
        a_ns = branch.get("NS", {}).get("alpha_eff")
        a_wd = branch.get("WD", {}).get("alpha_eff")
        if a_ns is None or a_wd is None:
            results["constraint"][tag] = {"error": "Missing charge data"}
            continue
        diff = abs(a_ns - a_wd)
        diff_orb = abs(branch["NS"]["S_charge_ratio_at_a_orb"] - branch["WD"]["S_charge_ratio_at_a_orb"])
        diff_def = float(np.sqrt(2.0) * diff)
        diff_def_orb = float(np.sqrt(2.0) * diff_orb)
        passes = diff < CHARGE_DIFF_BOUND
        passes_def = bool(diff_def_orb < CHARGE_DIFF_BOUND)
        print(f"[{tag}] |S_NS - S_WD| = {diff:.4e} (at a_orb: {diff_orb:.4e}; DEF at a_orb: {diff_def_orb:.4e}) vs bound {CHARGE_DIFF_BOUND:.1e} -> {'PASS' if passes else 'EXCEEDS'}")
        results["constraint"][tag] = {
            "predicted_diff": diff,
            "predicted_diff_at_a_orb": diff_orb,
            "predicted_diff_def": diff_def,
            "predicted_diff_def_at_a_orb": diff_def_orb,
            "observational_bound": CHARGE_DIFF_BOUND,
            "passes_without_refitting": passes,
            "passes_def_at_a_orb_without_refitting": passes_def,
            "margin_over_bound": CHARGE_DIFF_BOUND / diff if diff > 0 else None,
            "margin_def_at_a_orb_over_bound": CHARGE_DIFF_BOUND / diff_def_orb if diff_def_orb > 0 else None,
        }
    results["constraint"]["operative_branch"] = "lambda_cassini"

    # Strong-field preferred-frame polarization proxy. Step 80 derives
    # alpha_1^eff = -8 beta_A^2 S_Sigma for the orbit-averaged weak-field
    # screening operator. In a compact binary the source-side value of that
    # operator is the solved compact-body charge ratio. This charge-only
    # normalization deliberately excludes the additional environmental and
    # orbital propagation suppression, so it is the least favourable reading
    # of the operative-branch charge closure.
    ALPHA1_HAT_BOUND = 4.0e-5  # Shao & Wex (2012), PSR J1738+0333
    preferred_frame = {
        "formula": "alpha_1_hat_charge_only = -8 beta_A^2 S_charge(NS)",
        "derivation_note": (
            "uses the Step 80 orbit-averaged alpha_1 mapping with the compact-body "
            "scalar charge ratio as the source-side screening operator; environmental "
            "orbital propagation suppression is additional and not included"
        ),
        "observational_bound": ALPHA1_HAT_BOUND,
        "branches": {},
    }
    for tag, branch in branches.items():
        s_ns = branch.get("NS", {}).get("S_charge_ratio")
        if s_ns is None:
            preferred_frame["branches"][tag] = {"error": "Missing NS charge data"}
            continue
        alpha1_abs = 8.0 * s_ns
        preferred_frame["branches"][tag] = {
            "S_charge_NS": s_ns,
            "alpha1_hat_abs_charge_only": alpha1_abs,
            "passes_charge_only": bool(alpha1_abs < ALPHA1_HAT_BOUND),
            "margin_charge_only": ALPHA1_HAT_BOUND / alpha1_abs if alpha1_abs > 0 else None,
        }
    results["preferred_frame_alpha1_hat"] = preferred_frame
    op_pf = preferred_frame["branches"].get("lambda_cassini", {})
    if op_pf:
        print(
            "[lambda_cassini] charge-only |alpha_1_hat| = "
            f"{op_pf['alpha1_hat_abs_charge_only']:.3e} vs bound {ALPHA1_HAT_BOUND:.1e} "
            f"-> {'PASS' if op_pf['passes_charge_only'] else 'EXCEEDS'} "
            f"(margin {op_pf['margin_charge_only']:.2f}x before environmental suppression)"
        )

    op = results["constraint"].get("lambda_cassini", {})
    if op.get("passes_without_refitting"):
        print("=> RESULT: At the operative Cassini coupling the frozen TEP screening architecture naturally suppresses differential charges below the pulsar constraint.")
    else:
        print("=> RESULT: The operative-branch differential charge EXCEEDS the pulsar constraint. The screening mechanism is insufficient without modification.")

    # Save output and cross-link unified two-branch sigma=1 relativistic TOV closure
    outdir = os.path.join(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))), "results")
    os.makedirs(outdir, exist_ok=True)
    step89_path = os.path.join(outdir, "step_89_relativistic_tov_binary_pulsar_closure.json")
    if os.path.exists(step89_path):
        with open(step89_path) as f89:
            d89 = json.load(f89)
        results["unified_two_branch_sigma1_relativistic_tov_closure"] = {
            "artifact": "results/step_89_relativistic_tov_binary_pulsar_closure.json",
            "companion_unified_interior_artifact": "results/step_53b_unified_compact_bodies.json",
            "status": d89.get("status"),
            "full_def_strong_field_closure_established_spherical_tov": d89.get("full_def_strong_field_closure_established_spherical_tov"),
            "tolman_charge_theorem_verified": d89.get("symbolic_tolman_charge_theorem", {}).get("theorem_verified"),
            "all_four_binary_pulsars_pass_both_branches": d89.get("unified_two_branch_sigma1_binary_pulsar_closure", {}).get("all_four_binary_pulsars_pass_both_branches"),
            "j0337_triple_pulsar_sep_passes": d89.get("unified_two_branch_sigma1_binary_pulsar_closure", {}).get("j0337_triple_pulsar_sep", {}).get("passes"),
        }
    with open(os.path.join(outdir, "step_24_compact_body_charge_closure.json"), "w") as f:
        json.dump(results, f, indent=2)
    return results

if __name__ == "__main__":
    run()
