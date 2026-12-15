#!/usr/bin/env python3
"""Unified two-branch compact-body diagnostics for the J1738+0333 pair.

Implements the issues.md #139 red-team minimal action: solve the NS and
WD interiors of PSR J1738+0333 with the SAME unified kinetic+potential
equation used elsewhere in the corpus (step_53), i.e.

    (1/r^2) d/dr [ r^2 P_,X(u') u' ] = dV_eff/du ,
    P_,X = (k/sqrt2) (c|u'|/H0) + (c u'/H0)^2   [two-branch],
    V_eff = lambda u^4/4 + rho e^-u ,

rather than Step 24's canonical-kinetic + potential interior.  On the
two-branch kinetic operator the astrophysically relevant bodies sit on
the flux-following (leaking) branch (step_53 two_branch artifact), so
the potential-pinned charge suppression assumed by the scale-separated
Step 24 x Step 69 factorization does NOT engage in this simplified
static, uniform-density, isolated-body solve.

Scope of this diagnostic:
  * static, spherical, uniform-mean-density, isolated bodies;
  * no relativistic compactness structure, no equilibrium-structure
    (DEF-type) sensitivity/backreaction treatment, no time-dependent
    radiation sourcing;
  * the multi-centre problem is not solved.  The companion-flux
    conductance argument motivates an expectation of still closer
    tracking, but is not treated as a proved error bound.
The selected action's STATIC, FIXED-STRUCTURE flux response is COMPUTED
here under the symmetric (same-equation) treatment of both bodies.  The
dipole-source proxy is the stellar-surface Gauss-flux derivative
R_surface = d ln Q(R_A) / d u_loc under a common local-field perturbation
at a_orb = 1.7288e9 m.  It is evaluated from the exact linearization of
the discrete flux balance, including the matter and potential source
responses.  The stellar surface, rather than the orbital-zone enclosed
flux, is the compact-body output coupled to Step 69: using the latter
would include the exterior shell response already handled by Step 69.

The former density-weighted average of delta_u/delta_u_loc is retained
only as a field-tracking diagnostic; it is NOT d ln Q/d u_loc.  The
response to the artificial Dirichlet boundary at 1e8 body radii is also
diagnostic only.  This is the fixed-structure flux-response contribution
to the dipole source, NOT the full Damour--Esposito-Farese scalar charge
of a relativistic compact object: equilibrium-mass/backreaction
sensitivities at fixed baryon number are outside this solve.

Reference values (issues.md #139 red-team read-only prototype,
2026-12-05): u_int/u_eq  NS 2.278e-10 (lambda_ref), 1.053e-8
(lambda_cassini); WD 6.011e-7 (lambda_ref), 1.253e-5 (lambda_cassini);
integrated source ratio ~1.0 both branches; edge-corrected surface-flux
ratio 1.0000674.
"""

import argparse
import hashlib
import importlib.util
import json
import math
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
from scipy import sparse as sp
from scipy.sparse import linalg as spla

REPO_ROOT = Path(__file__).resolve().parents[2]
RESULTS_DIR = REPO_ROOT / "results"
OUT_JSON = RESULTS_DIR / "step_53b_unified_compact_bodies.json"

_spec = importlib.util.spec_from_file_location(
    "step_53_unified_profile",
    REPO_ROOT / "scripts" / "steps" / "step_53_unified_profile.py",
)
up = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(up)

MSUN = up.MSUN

LAMBDA_REF = up.LAMBDA                 # 7.526e-71, corpus reference
LAMBDA_CASSINI = 1.0e5 * LAMBDA_REF    # operative Cassini branch

# PSR J1738+0333 bodies (matching step_24_compact_body_charges.py)
BODIES = [
    ("NS (1.46 Msun, 12 km)", 1.46 * MSUN, 1.2e4),
    ("WD (0.181 Msun, 1e7 m)", 0.181 * MSUN, 1.0e7),
]

RHO_AMB = 1.0e-24      # galactic-ish ambient, matches red-team prototype
R_OUT_FAC = 1.0e8      # matches red-team prototype box


def _mean_density_g_cm3(M_kg, R_m):
    return M_kg * 1000.0 / (4.0 / 3.0 * np.pi * (R_m * 100.0) ** 3)


T_AMP_TWO_BRANCH = 0.011714461803404299   # archived step_69 outgoing l=1
ALPHA0_DEF = float(np.sqrt(2.0))           # alpha_0 = sqrt(2)|beta_A|
BOUND_KD_0P5 = 4.00278170161947e-3         # J1738+0333 dipole bound, K_D=0.5
A_ORB_J1738 = 1.7287713671526408e9         # m, matches step_24
RESPONSE_SCAN_GRIDS = (3000, 6000, 12000, 20000, 40000)


def radiation_inputs():
    """Require and cross-check the Step 69 radiation-control inputs.

    Step 53B follows Step 69 in the canonical pipeline.  No embedded
    fallback transmission or observational bound is accepted silently.
    """
    path = RESULTS_DIR / "step_69_dipole_transmission.json"
    if not path.exists():
        raise FileNotFoundError(
            f"Required Step 69 radiation artifact missing: {path}. "
            "Run step_69 before step_53b."
        )
    data = json.loads(path.read_text())
    systems = data["selected_two_branch_outgoing_dipole_evaluation"]["systems"]
    j1738 = next(s for s in systems if s["system"] == "J1738+0333")
    t_amp = float(j1738["T_amplitude_outgoing_l1_two_branch"])
    bound = float(j1738["unscreened_bd_sensitivity_cases"]["s_hi"]
                  ["delta_alpha_bound_KD_0p5"])
    a_orb = float(j1738["a_orb_m"])
    for label, archived, embedded in (
        ("T_amp", t_amp, T_AMP_TWO_BRANCH),
        ("bound", bound, BOUND_KD_0P5),
        ("a_orb", a_orb, A_ORB_J1738),
    ):
        if not math.isclose(archived, embedded, rel_tol=1e-12, abs_tol=0.0):
            raise ValueError(
                f"Step 69/53B {label} mismatch: {archived} vs {embedded}"
            )
    return {
        "path": str(path.relative_to(REPO_ROOT)),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "T_amp_two_branch": t_amp,
        "bound_KD_0p5": bound,
        "a_orb_m": a_orb,
    }


def orbital_local_response(r, u, prof, rho_amb, lam_m2, body_radius,
                           a_orb=A_ORB_J1738):
    """Linear response to a common local field at the orbital separation.

    The truncated Dirichlet solve supplies delta_u/delta_u_loc on r<=a_orb.
    The actual stellar-surface Gauss-flux derivative follows from the
    linearized conservative balance

        delta_Q_i = -sum_{j<=i} [rho_j exp(-u_j) + 3 lambda u_j^2]
                            V_j delta_u_j .

    Thus R_surface = delta_Q(R_A)/(Q(R_A) delta_u_loc), not a density-
    weighted average of delta_u/delta_u_loc.  The latter is archived only
    as a field-tracking diagnostic.  A uniform-field-shift evaluation is
    included as an independent algebraic approximation/cross-check on the
    leaking branch, where the solved interior response is close to unity.
    """
    rho = up.rho_to_m2(np.array([prof(float(rr)) for rr in r]))
    _, diagonal, conductance, flux, residual = up._radial_balance(
        r, u, rho, up.rho_to_m2(rho_amb), lam_m2)
    if not np.isfinite(residual) or residual > 1e-8:
        raise RuntimeError("Local flux response requires a converged profile")
    i_orb = int(np.searchsorted(r, a_orb))
    if not 1 < i_orb < len(r):
        raise ValueError("Orbital separation must lie inside the radial grid")
    cond = conductance[:i_orb]
    diag = diagonal[:i_orb]
    jac = sp.diags((-cond[:-1] / diag[1:],
                    np.ones(i_orb),
                    -cond[:-1] / diag[:-1]), (-1, 0, 1), format="csc")
    rhs = np.zeros(i_orb)
    rhs[-1] = cond[-1] / diag[-1]
    resp_t = np.r_[spla.spsolve(jac, rhs), 1.0]
    if not np.all(np.isfinite(resp_t)):
        raise RuntimeError("Non-finite local field response")

    faces = 0.5 * (r[1:] + r[:-1])
    vol = np.diff(np.r_[0.0, faces ** 3]) / 3.0
    matter_mass = rho * np.exp(-u)
    potential_mass = 3.0 * lam_m2 * u * u
    source_mass = matter_mass + potential_mass

    i_surface = int(np.searchsorted(r, body_radius))
    if not 1 <= i_surface < i_orb:
        raise ValueError("Stellar surface must lie inside the orbital domain")
    q_surface = float(flux[i_surface - 1])
    if not np.isfinite(q_surface) or abs(q_surface) < np.finfo(float).tiny:
        raise RuntimeError("Surface Gauss flux is too small for a log derivative")

    def enclosed_response(weights, uniform=False):
        response = 1.0 if uniform else resp_t[:i_surface]
        delta_q = -float(np.sum(weights[:i_surface] * vol[:i_surface]
                                * response))
        return delta_q, delta_q / q_surface

    delta_q_surface, r_surface = enclosed_response(source_mass)
    _, r_surface_uniform = enclosed_response(source_mass, uniform=True)
    _, r_matter = enclosed_response(matter_mass)
    _, r_potential = enclosed_response(potential_mass)

    # Historical field-weighted quantity: useful for diagnosing interior
    # tracking, but not a Gauss-flux derivative and not used for the margin.
    w = matter_mass[:-1] * vol
    wt = w[:i_orb]
    r_field_tracking = float(np.sum(wt * resp_t[:i_orb]) / np.sum(wt))
    return {
        "R_orb_field_tracking_weighted": r_field_tracking,
        "resp_core_orb_loc": float(resp_t[0]),
        "Q_enclosed_a_orb": float(abs(flux[i_orb - 1])),
        "a_orb_over_R": float(a_orb / body_radius),
        "surface_flux_response": {
            "definition": "d ln Q(R_body) / d u_loc from linearized discrete Gauss-flux balance",
            "R_surface_dlnQ_duloc": float(r_surface),
            "R_surface_uniform_field_shift_cross_check": float(r_surface_uniform),
            "uniform_cross_check_abs_difference": float(
                abs(r_surface - r_surface_uniform)),
            "matter_contribution": float(r_matter),
            "potential_contribution": float(r_potential),
            "decomposition_abs_residual": float(
                abs(r_surface - r_matter - r_potential)),
            "max_abs_field_response_minus_one_inside_surface": float(
                np.max(np.abs(resp_t[:i_surface] - 1.0))),
            "Q_surface_enclosed": q_surface,
            "delta_Q_surface_enclosed": float(delta_q_surface),
            "surface_node_index": i_surface,
            "body_radius_m": float(body_radius),
            "orbital_zone_flux_used_for_margin": False,
            "reason": ("Step 69 propagates the stellar-surface source through "
                       "the exterior shell; using the orbital-zone enclosed-flux "
                       "derivative would count that exterior response twice."),
        },
    }


def solve_pair(lam_m2, n=20000):
    """Solve NS and WD on the given lambda branch, both two-branch.

    Returns per-body diagnostics plus two scalar-charge response
    evaluations:
      * far-boundary response R (diagnostic only): response of the
        charge to the artificial Dirichlet boundary at 1e8 body radii
        (1e15 m for the WD).  The attenuation that produces R_WD < 1
        accumulates in the far zone r > 1e13 m -- 1e4-1e6 x the physical
        orbital separation -- and is common to both bodies' shared
        exterior in the real pair.
      * orbital-local response: a truncated Dirichlet solve at the
        physical separation a_orb = 1.7288e9 m (172.9 R_WD,
        1.44e5 R_NS), used to compute the actual stellar-surface
        Gauss-flux derivative d ln Q(R_A)/d u_loc.  The old field-tracking
        average is retained only as a diagnostic.  The separate DEF
        equilibrium-mass sensitivity is not computed by this routine.
    """
    up.OPERATOR = "two_branch"
    u_amb = up.u_eq(RHO_AMB, lam_m2)
    results = {}
    for name, M, R in BODIES:
        rho_bar = _mean_density_g_cm3(M, R)

        def prof(rr, rb=rho_bar, RR=R):
            return up.smooth_density(rr, RR, rb, RHO_AMB, 40.0)

        r, u, it, res, Q = up.solve_body(
            M, R, prof, rho_amb=RHO_AMB, u_amb=u_amb, n=n,
            r_out_fac=R_OUT_FAC, rtol_trial=1e-5, n_bisect=60,
            lam_m2=lam_m2)
        d = up.diagnostics(r, u, R, prof, RHO_AMB, M, lam_m2=lam_m2)

        # scalar-charge response: charge-weighted boundary response
        resp = up.static_boundary_response(r, u, prof, RHO_AMB, lam_m2)
        rho_nodes = np.array([prof(float(rr)) for rr in r])
        w = rho_nodes * np.exp(-u) * r ** 2        # dV weight, 4pi cancels
        charge_resp = float(np.sum(w * resp) / np.sum(w))
        # Orbital-local boundary perturbation, with the compact-body output
        # evaluated as the actual stellar-surface Gauss-flux derivative.
        orb = orbital_local_response(r, u, prof, RHO_AMB, lam_m2, R)
        q_bare = up.rho_to_m2(rho_bar) * R ** 3 / 3.0
        orb["Q_a_orb_over_Q_bare"] = orb["Q_enclosed_a_orb"] / q_bare
        d.update({"M_kg": M, "R_m": R, "rho_bar": rho_bar,
                  "iters": it, "final_res": res,
                  "r_out_over_R": float(r[-1] / R),
                  "charge_response_R_far_boundary": charge_resp,
                  "surface_response": float(resp[np.searchsorted(r, R)]),
                  "core_response": float(resp[0]),
                  "orbital_local": orb})
        results[name] = d
    return results


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--write", action="store_true",
                    help="write results artifact (default: run and print only)")
    args = ap.parse_known_args()[0]

    radiation = radiation_inputs()
    out = {
        "step": "step_53b_unified_compact_bodies",
        "timestamp_utc": datetime.now(timezone.utc).isoformat(),
        "purpose": ("issues.md #139 red-team minimal action: unified "
                    "two-branch kinetic+potential NS/WD interior "
                    "solve for PSR J1738+0333; computes the "
                    "selected-action leaking-branch charges and the actual "
                    "stellar-surface Gauss-flux responses to a common "
                    "orbital-local field under the symmetric same-equation "
                    "treatment"),
        "operator": "two_branch",
        "equation": ("(1/r^2)d/dr[r^2 P_,X u'] = dV_eff/du; "
                     "P_,X=(k/sqrt2)(c|u'|/H0)+(c u'/H0)^2; "
                     "V_eff=lambda u^4/4+rho e^-u"),
        "scope_control_not_closure": [
            "static, spherical, uniform-mean-density, isolated bodies",
            "no relativistic compactness structure",
            "no equilibrium-structure (DEF-type) sensitivity/backreaction",
            "no time-dependent radiation sourcing",
            "multi-centre problem and its error bound are not solved",
        ],
        "validity_note": ("Both bodies are solved with the SAME unified "
                          "two-branch kinetic+potential equation, so the "
                          "symmetric invalidity concern is addressed for "
                          "the STATIC FIXED-STRUCTURE flux-response "
                          "channel. The full DEF scalar charges require "
                          "relativistic equilibrium-mass sensitivities "
                          "that this solve deliberately does not claim."),
        "claim_status": (
            "Selected-action static fixed-structure flux-response channel "
            "computed; full relativistic DEF compact-body dipole closure open."
        ),
        "full_def_equilibrium_sensitivity_computed": False,
        "radiation_inputs": radiation,
        "response_scan_grids": list(RESPONSE_SCAN_GRIDS),
        "ambient": {"rho_amb_g_cm3": RHO_AMB},
        "branches": {},
    }

    for branch, lam in [("lambda_ref", LAMBDA_REF),
                        ("lambda_cassini", LAMBDA_CASSINI)]:
        lam_m2 = lam * up.M_PL_GEV ** 2 * up.GEV2_TO_M2
        results = solve_pair(lam_m2)
        branch_entry = {"lambda": lam}
        for name, d in results.items():
            key = "NS" if name.startswith("NS") else "WD"
            branch_entry[key] = {
                "u_int_over_u_eq": d["u_int_over_u_eq"],
                "u_int_over_u_amb": d["u_int_over_u_amb"],
                "Q_surf_over_Q_bare": d["Q_surf_over_Q_bare"],
                "retention_ratio_tailLen_over_R":
                    d["retention_ratio_tailLen_over_R"],
                "saturated": d["saturated"],
                "S_A_from_solve": d["S_A_from_solve"],
                "final_res": d["final_res"],
                "iters": d["iters"],
                "rho_bar_g_cm3": d["rho_bar"],
                "charge_response_R_far_boundary":
                    d["charge_response_R_far_boundary"],
                "surface_response": d["surface_response"],
                "core_response": d["core_response"],
                "orbital_local": d["orbital_local"],
            }
        # charge-difference proxy on the unified branch: both bodies
        # leak their bare flux, so the exterior Gauss charge ratio is
        # ~1 for both -> no potential-pinned suppression engages.
        ns_q = results["NS (1.46 Msun, 12 km)"]["Q_surf_over_Q_bare"]
        wd_q = results["WD (0.181 Msun, 1e7 m)"]["Q_surf_over_Q_bare"]
        branch_entry["charge_flux_ratio_NS_over_WD"] = ns_q / wd_q

        # Static fixed-structure stellar-surface flux-response proxy.  This
        # is NOT the full DEF equilibrium-mass sensitivity of a relativistic
        # body.  The largest difference in the tested grid family is used as
        # a conservative scan choice, not represented as a rigorous continuum
        # upper bound.  Orbital-zone flux derivatives are deliberately excluded
        # because Step 69 already propagates the surface source through the shell.
        ns_name = "NS (1.46 Msun, 12 km)"
        wd_name = "WD (0.181 Msun, 1e7 m)"
        ns_surface = results[ns_name]["orbital_local"]["surface_flux_response"]
        wd_surface = results[wd_name]["orbital_local"]["surface_flux_response"]
        R_ns = ns_surface["R_surface_dlnQ_duloc"]
        R_wd = wd_surface["R_surface_dlnQ_duloc"]
        response_grid_scan = {}
        for n_grid in RESPONSE_SCAN_GRIDS:
            scan = results if n_grid == 20000 else solve_pair(lam_m2, n=n_grid)
            scan_ns = scan[ns_name]["orbital_local"]["surface_flux_response"]
            scan_wd = scan[wd_name]["orbital_local"]["surface_flux_response"]
            scan_ns_r = scan_ns["R_surface_dlnQ_duloc"]
            scan_wd_r = scan_wd["R_surface_dlnQ_duloc"]
            response_grid_scan[str(n_grid)] = {
                "R_NS_surface_dlnQ": scan_ns_r,
                "R_WD_surface_dlnQ": scan_wd_r,
                "delta_R_surface": abs(scan_ns_r - scan_wd_r),
                "NS_uniform_cross_check_abs_difference":
                    scan_ns["uniform_cross_check_abs_difference"],
                "WD_uniform_cross_check_abs_difference":
                    scan_wd["uniform_cross_check_abs_difference"],
                "NS_matter_contribution": scan_ns["matter_contribution"],
                "NS_potential_contribution": scan_ns["potential_contribution"],
                "WD_matter_contribution": scan_wd["matter_contribution"],
                "WD_potential_contribution": scan_wd["potential_contribution"],
            }
        delta_r_point = abs(R_ns - R_wd)
        delta_r_grid_family_max = max(
            row["delta_R_surface"] for row in response_grid_scan.values()
        )
        d_alpha_proxy = (
            ALPHA0_DEF * delta_r_grid_family_max * radiation["T_amp_two_branch"]
        )
        margin_proxy = radiation["bound_KD_0p5"] / d_alpha_proxy
        R_ns_far = results[ns_name]["charge_response_R_far_boundary"]
        R_wd_far = results[wd_name]["charge_response_R_far_boundary"]
        branch_entry["static_flux_response_dipole"] = {
            "observable": "stellar-surface d ln Q(R_body) / d u_loc",
            "R_NS_surface_dlnQ": R_ns,
            "R_WD_surface_dlnQ": R_wd,
            "delta_R_surface_point_estimate": delta_r_point,
            "response_grid_scan": response_grid_scan,
            "delta_R_surface_grid_family_max": delta_r_grid_family_max,
            "surface_response_decomposition": {
                "NS": ns_surface,
                "WD": wd_surface,
            },
            "field_tracking_diagnostic_not_flux_response": {
                "R_NS_orb_field_tracking_weighted":
                    results[ns_name]["orbital_local"]
                    ["R_orb_field_tracking_weighted"],
                "R_WD_orb_field_tracking_weighted":
                    results[wd_name]["orbital_local"]
                    ["R_orb_field_tracking_weighted"],
            },
            "Q_a_orb_over_Q_bare_NS":
                results[ns_name]["orbital_local"]["Q_a_orb_over_Q_bare"],
            "Q_a_orb_over_Q_bare_WD":
                results[wd_name]["orbital_local"]["Q_a_orb_over_Q_bare"],
            "alpha0_DEF": ALPHA0_DEF,
            "T_amp_two_branch": radiation["T_amp_two_branch"],
            "delta_alpha_eff_flux_response_grid_family_proxy": d_alpha_proxy,
            "bound_KD_0p5": radiation["bound_KD_0p5"],
            "margin_KD_0p5_flux_response_grid_family_proxy": margin_proxy,
            "passes_KD_0p5_flux_response_proxy": bool(
                d_alpha_proxy < radiation["bound_KD_0p5"]
            ),
            "mechanism": ("actual linearized stellar-surface Gauss-flux response "
                          "on the leaking branch: both matter-dominated responses "
                          "are close to -1; the residual NS-WD asymmetry is dominated "
                          "by the WD potential-source contribution on the Cassini branch"),
            "numerical_residual_is_physical_prediction": False,
            "grid_family_max_is_rigorous_continuum_upper_bound": False,
            "orbital_zone_flux_used_for_margin": False,
            "full_def_equilibrium_sensitivity_computed": False,
            "far_boundary_diagnostic": {
                "R_NS": R_ns_far,
                "R_WD": R_wd_far,
                "note": ("response to the artificial Dirichlet boundary "
                         "at 1e8 body radii (1e15 m for the WD).  The "
                         "WD attenuation accumulates in the far zone "
                         "r > 1e13 m, i.e. 1e4-1e6 x the physical "
                         "orbital separation; it is not the common "
                         "orbital-local boundary perturbation used for "
                         "the surface-flux response."),
            },
            "scope": ("static uniform-density spherical fixed-structure "
                      "solve; relativistic equilibrium-mass sensitivities "
                      "at fixed baryon number (the DEF backreaction "
                      "channel), time-dependent sourcing, and the full "
                      "multi-centre problem are not included.  The grid-family "
                      "maximum is conservative within the tested resolutions, "
                      "not a rigorous continuum bound."),
            "multi_centre_conservativeness_proven": False,
        }
        out["branches"][branch] = branch_entry
        print(f"\n=== {branch} (lambda={lam:.3e}) ===")
        for name, d in results.items():
            print(f"{name}: u_int/u_eq={d['u_int_over_u_eq']:.4e}  "
                  f"Q_surf/Q_bare={d['Q_surf_over_Q_bare']:.6f}  "
                  f"sat={d['saturated']}  res={d['final_res']:.1e}")
        rs = out["branches"][branch]["static_flux_response_dipole"]
        print(f"  surface flux: R_NS={rs['R_NS_surface_dlnQ']:.10f}  "
              f"R_WD={rs['R_WD_surface_dlnQ']:.10f}  "
              f"dR_point={rs['delta_R_surface_point_estimate']:.3e}  "
              f"dR_grid_max={rs['delta_R_surface_grid_family_max']:.3e}  "
              f"dAlpha_proxy={rs['delta_alpha_eff_flux_response_grid_family_proxy']:.3e}  "
              f"margin_proxy={rs['margin_KD_0p5_flux_response_grid_family_proxy']:.2e}x  "
              f"pass={rs['passes_KD_0p5_flux_response_proxy']}")
        print(f"  far-boundary diagnostic: R_NS={R_ns_far:.6e}  "
              f"R_WD={R_wd_far:.6e}")

    # regression comparison against the red-team read-only prototype
    proto = {
        "lambda_ref": {"NS": 2.2780937845e-10, "WD": 6.0114036315e-07},
        "lambda_cassini": {"NS": 1.0532525128e-08, "WD": 1.2530617991e-05},
    }
    out["red_team_prototype_comparison"] = {}
    for branch, entries in proto.items():
        comp = {}
        for key, ref in entries.items():
            got = out["branches"][branch][key]["u_int_over_u_eq"]
            comp[key] = {
                "prototype_u_int_over_u_eq": ref,
                "this_solve_u_int_over_u_eq": got,
                "log10_difference": float(abs(np.log10(got) - np.log10(ref))),
            }
        out["red_team_prototype_comparison"][branch] = comp
        print(f"\nprototype comparison {branch}:")
        for key, c in comp.items():
            print(f"  {key}: got {c['this_solve_u_int_over_u_eq']:.3e} vs "
                  f"prototype {c['prototype_u_int_over_u_eq']:.3e} "
                  f"(log10 diff {c['log10_difference']:.2f})")

    ref_flux = out["branches"]["lambda_ref"]["static_flux_response_dipole"]
    cas_flux = out["branches"]["lambda_cassini"]["static_flux_response_dipole"]
    out["conclusion"] = (
        "Both bodies sit on the flux-following (leaking) branch on "
        "BOTH lambda branches: u_int << u_eq and Q_surf/Q_bare ~ 1, so "
        "the potential-pinned charge suppression assumed by the "
        "scale-separated Step 24 x Step 69 factorization does not "
        "engage in the unified two-branch static solve. The selected "
        "action's STATIC FIXED-STRUCTURE stellar-surface flux response is "
        "computed from the actual linearized discrete Gauss-flux balance, "
        "not from the former field-tracking average. Both surface responses "
        "are close to -1; the Cassini-branch asymmetry is dominated by the "
        "WD potential-source contribution and is stable across the grid family. "
        "Using the largest |Delta R_surface| seen across the 3000-40000-node "
        "family gives formal static grid-family proxies below the J1738+0333 "
        f"K_D=0.5 bound by {ref_flux['margin_KD_0p5_flux_response_grid_family_proxy']:.3g}x "
        f"on lambda_ref and {cas_flux['margin_KD_0p5_flux_response_grid_family_proxy']:.3g}x "
        "on lambda_cassini. These are not rigorous continuum upper bounds. "
        "The stellar surface is used to avoid double-counting the exterior "
        "shell already treated by Step 69. This does NOT close the full "
        "strong-field dipole problem: relativistic equilibrium-mass "
        "sensitivities at fixed baryon number (the DEF backreaction channel), "
        "time-dependent sourcing, and a proved multi-centre error bound remain open."
    )

    if args.write:
        RESULTS_DIR.mkdir(parents=True, exist_ok=True)
        OUT_JSON.write_text(json.dumps(out, indent=2))
        print(f"\nWrote: {OUT_JSON}")
    return out


if __name__ == "__main__":
    main()
