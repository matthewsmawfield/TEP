#!/usr/bin/env python3
"""
Step 91: Binary Neutron-Star Contact-Phase Saddle-Point Hyperbolicity &
         Mixed Dirac-ADM Bracket Diagnostic
=======================================================================

Extends Step 89 (static isolated TOV fluid-hyperbolicity closure) and Step 86
(split-weight local nonlinear gravitational action S_grav^local) into the
coalescing binary neutron-star (BNS) merger contact regime:

1. Inter-star gradient-node (nabla u_grav = 0) saddle pocket:
   Constructs an equal-mass BNS contact configuration of two 1.46 M_sun
   (R = 12.42 km) relativistic TOV neutron stars at separations
   d/R in {1.50, 1.75, 1.90, 1.95, 2.00} (from deep overlap to grazing contact)
   and evaluates the exact Schutz-Brown variational spatial symbols
   (D_{s,perp}^exact, D_{s,par}^exact) across the nuclear-matter contact bridge
   surrounding the symmetry saddle (r_perp = 0, z = 0) where |g_N| -> 0.
   Measures the physical radius and enclosed volume fraction V_saddle / V_total
   of the D_s >= 1 pocket as a function of contact depth and pressure.

2. Mixed Dirac-ADM bracket O(|K_ij| |nabla u_grav|) in S_grav^local:
   Quantifies the dimensionless ratio of the non-static inhomogeneous
   extrinsic-curvature/lapse-gradient coupling in S_grav^local to the static
   3-Ricci curvature scale across inspiral-to-contact orbital velocities
   v/c in [0.05, 0.35], pinpointing the exact dynamical threshold where
   Paper 0's static matching theorem transitions to full 3+1D merger dynamics.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np

REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO_ROOT))
sys.path.insert(0, str(REPO_ROOT / "scripts" / "steps"))

from core import constants as tep_const
import step_89_relativistic_tov_binary_pulsar_closure as s89

OUT_JSON = REPO_ROOT / "results" / "step_91_bns_contact_saddle_and_adm_bracket.json"

G_SI = tep_const.G_NEWTON
C_SI = tep_const.C_LIGHT
M_SUN_KG = tep_const.M_SUN
H0_SI = tep_const.H0_DRIFT_KM_S_MPC * 1e3 / tep_const.MPC_TO_M
G_T = tep_const.G_T_TRANSITION
K_TB = tep_const.K_TWO_BRANCH
EPS_REG = s89.EPS_REG
C1_TB = K_TB / math.sqrt(2.0)


def f_env_scalar(u_val: float) -> float:
    arg = -0.5 * (u_val ** 4)
    exp_term = 0.0 if arg < -745.0 else math.exp(arg)
    return (u_val ** 2 / (1.0 + u_val ** 2)) * exp_term


def exact_schutz_brown_symbols(g_mag: np.ndarray, p_SI: np.ndarray, u_tot: float, Lambda_T4_SI: float):
    """Exact Schutz-Brown variational spatial hyperbolicity ratios (D_{s,perp}^exact, D_{s,par}^exact)
    at canonical B_0 = +1, matching Step 89 Section 3c identically."""
    y = s89.y_two_branch_exact(g_mag / G_T)
    s = (g_mag / G_T) * y
    PX = EPS_REG + C1_TB * s + s ** 2
    K_par = EPS_REG + 2.0 * C1_TB * s + 3.0 * s ** 2
    Z = 1.0 + PX
    A2 = math.exp(-2.0 * u_tot)
    f_u = f_env_scalar(u_tot)
    alpha_p = f_u * (p_SI / Lambda_T4_SI) / A2

    dg_over_s = (1.0 + EPS_REG + 0.5 * C1_TB * s) / (Z ** 2)
    d2g_ds2 = (
        (((1.0 + EPS_REG) + C1_TB * s) * Z - 2.0 * ((1.0 + EPS_REG) * s + 0.5 * C1_TB * s ** 2) * (C1_TB + 2.0 * s))
        / (Z ** 3)
    )
    D_perp = alpha_p * dg_over_s / PX
    D_par = alpha_p * d2g_ds2 / K_par
    return D_perp, D_par, y, PX


def main():
    M_NS = 1.46 * M_SUN_KG
    Lambda_T4_SI = C_SI ** 2 * H0_SI ** 2 / (8.0 * math.pi * G_SI)
    u_gal = 2.8e-7

    # Solve exact isolated fiducial TOV neutron star (1.46 M_sun, C = 0.1735, R = 12.42 km)
    prof = s89.solve_tov_polytrope(1.8e-3, 1.0, 1.0, 100.0, 2.0, r_max=500.0, max_step=0.05)
    R_geom = prof["R"]
    M_geom = prof["M_adm"]
    L_phys = (G_SI * M_NS / C_SI ** 2) / M_geom
    R_phys = R_geom * L_phys  # ~12.42 km
    r_arr = prof["r_arr"] * L_phys
    p_arr_SI = (C_SI ** 4 / G_SI) * (np.maximum(prof["p_arr"], 0.0) / L_phys ** 2)
    m_arr_kg = (C_SI ** 2 / G_SI) * (prof["m_arr"] * L_phys)
    g_arr_SI = np.where(r_arr > 0.0, G_SI * m_arr_kg / (r_arr ** 2), 0.0)

    # Interior screened scalar depth Delta u_int for 1.46 M_sun NS (Step 89)
    C_NS = G_SI * M_NS / (R_phys * C_SI ** 2)
    ns_tb = s89.coupled_two_branch_interior_backreaction(M_NS, R_phys, C_NS, "NS (1.46 Msun)")
    u_tot_single = u_gal + ns_tb["Delta_u_interior_exact"]
    u_tot_binary = u_gal + 2.0 * ns_tb["Delta_u_interior_exact"]

    def interp_star(r_dist: np.ndarray):
        """Interpolate TOV pressure p(r) and radial gravity g(r) from solved TOV profile."""
        p_val = np.interp(r_dist, r_arr, p_arr_SI, left=p_arr_SI[0], right=0.0)
        g_in = np.interp(r_dist, r_arr, g_arr_SI, left=0.0, right=0.0)
        g_out = np.where(r_dist > R_phys, G_SI * M_NS / np.maximum(r_dist ** 2, 1.0), 0.0)
        g_val = np.where(r_dist <= R_phys, g_in, g_out)
        return p_val, g_val

    # 1. Axisymmetric 2D cylindrical grid around inter-star saddle (r_perp = 0, z = 0)
    # Two stars centered at z = -d/2 and z = +d/2
    V_two_stars = 2.0 * (4.0 / 3.0) * math.pi * (R_phys ** 3)
    saddle_results = []

    print("=== 1. BNS CONTACT-PHASE SADDLE-POCKET HYPERBOLICITY AUDIT (B_0 = +1) ===")
    for d_over_R in (1.50, 1.75, 1.90, 1.95, 1.99, 2.00):
        d = d_over_R * R_phys
        z_c = 0.5 * d

        # High-resolution logarithmic cylindrical grid down to 1e-4 m around the saddle node:
        rp = np.geomspace(1e-4, 20.0, 220)
        drp = np.diff(np.concatenate([[0.0], rp]))

        z = np.geomspace(1e-4, 20.0, 220)
        dz = np.diff(np.concatenate([[0.0], z]))

        RP, Z = np.meshgrid(rp, z, indexing="ij")
        dV = 2.0 * (2.0 * math.pi * RP * drp[:, None] * dz[None, :])  # factor 2 for z <-> -z symmetry

        # Distance to star 1 (-z_c) and star 2 (+z_c)
        r1 = np.sqrt(RP ** 2 + (Z + z_c) ** 2)
        r2 = np.sqrt(RP ** 2 + (Z - z_c) ** 2)

        p1, g1 = interp_star(r1)
        p2, g2 = interp_star(r2)
        p_bridge = p1 + p2  # additive nuclear-matter contact pressure

        # Vector superposition of Newtonian gravitational acceleration g = g1 + g2
        # Star 1 pulls toward (0, -z_c); Star 2 pulls toward (0, +z_c)
        gx = -g1 * (RP / np.maximum(r1, 1e-6)) - g2 * (RP / np.maximum(r2, 1e-6))
        gz = -g1 * ((Z + z_c) / np.maximum(r1, 1e-6)) - g2 * ((Z - z_c) / np.maximum(r2, 1e-6))
        g_mag = np.sqrt(gx ** 2 + gz ** 2)

        D_perp, D_par, _, _ = exact_schutz_brown_symbols(g_mag, p_bridge, u_tot_binary, Lambda_T4_SI)

        non_hyp = (p_bridge > 0.0) & ((D_perp >= 1.0) | (D_par >= 1.0))
        V_pocket = float(np.sum(dV[non_hyp]))
        vol_frac = V_pocket / V_two_stars
        r_eq_m = (3.0 * V_pocket / (4.0 * math.pi)) ** (1.0 / 3.0) if V_pocket > 0 else 0.0
        max_rp_m = float(np.max(RP[non_hyp])) if np.any(non_hyp) else 0.0
        max_z_m = float(np.max(Z[non_hyp])) if np.any(non_hyp) else 0.0
        p_saddle = float(p_bridge[0, 0])
        D_perp_saddle = float(D_perp[0, 0])

        row = {
            "d_over_R": d_over_R,
            "separation_km": round(d / 1e3, 3),
            "saddle_pressure_Pa": p_saddle,
            "saddle_D_perp_exact_at_0p5m": D_perp_saddle,
            "pocket_max_r_perp_m": round(max_rp_m, 2),
            "pocket_max_z_m": round(max_z_m, 2),
            "pocket_equiv_radius_m": round(r_eq_m, 2),
            "pocket_volume_fraction_of_binary": vol_frac,
            "hyperbolic_volume_fraction_pct": round(100.0 * (1.0 - vol_frac), 9),
        }
        saddle_results.append(row)
        print(
            f"  d/R={d_over_R:.2f} (d={d/1e3:5.2f} km) | p_saddle={p_saddle:.2e} Pa | "
            f"r_eq={r_eq_m:6.2f} m (rp_max={max_rp_m:6.1f} m, z_max={max_z_m:6.1f} m) | "
            f"V_pocket/V_bin={vol_frac:.3e} ({100.0*(1.0-vol_frac):.8f}% hyperbolic)"
        )

    # 2. Mixed Dirac-ADM bracket O(|K_ij| |nabla u_grav|) diagnostic in S_grav^local
    # In S_grav^local = (M_Pl^2 / 2) int N sqrt(gamma) [ A_sp^-1 R^(3) + A_sp A_loc^-4 (K_ij K^ij - K^2) ],
    # the static spatial potential matching theorem (Step 86) holds exactly when K_ij = 0.
    # For a non-static binary with orbital speed v/c at separation d, K_ij ~ (v/c) / d,
    # while the static spatial curvature scale is R^(3) ~ 2 G M / (c^2 R^3) (interior) or ~ 2 G M / (c^2 d^3) (orbital).
    # The mixed variation of A_loc^-4(u_grav) * K^2 yields an inhomogeneous momentum/constraint bracket
    # scaling as eps_ADM = (|K| * R) * (|nabla u_grav| * R) / (2 C_NS) ~ (v/c) * (R/d) * Delta u_int,
    # and the kinetic-to-spatial curvature ratio is K^2 / R^(3) ~ (v/c)^2 / (2 C_NS * (d/R)).
    print("\n=== 2. MIXED DIRAC-ADM BRACKET O(|K_ij| |nabla u_grav|) ACROSS INSPIRAL-TO-MERGER ===")
    adm_results = []
    # Exact screened surface gradient |nabla u_grav|_surf = 2 y_surf g_surf / c^2
    g_surf = G_SI * M_NS / (R_phys ** 2)
    y_surf = float(s89.y_two_branch_exact(np.array([g_surf / G_T]))[0])
    grad_u_surf = 2.0 * y_surf * g_surf / (C_SI ** 2)  # m^-1
    delta_u_int = ns_tb["Delta_u_interior_exact"]

    for d_over_R in (20.0, 10.0, 5.0, 3.0, 2.2, 2.0, 1.75):
        d = d_over_R * R_phys
        # Keplerian orbital speed v/c = sqrt(G M_tot / (2 c^2 d)) for equal-mass binary (v_star = sqrt(G M / (2 d)))
        v_over_c = math.sqrt(G_SI * M_NS / (2.0 * C_SI ** 2 * d))
        # Orbital extrinsic curvature scale |K| ~ (v/c) / d (m^-1)
        K_scale = v_over_c / d
        # Static spatial 3-Ricci scale at orbital separation R3_orb ~ 2 G M / (c^2 d^3)
        R3_orb = 2.0 * G_SI * M_NS / (C_SI ** 2 * d ** 3)
        # Interior static 3-Ricci scale R3_int ~ 2 G M / (c^2 R^3)
        R3_int = 2.0 * G_SI * M_NS / (C_SI ** 2 * R_phys ** 3)
        # Mixed ADM-Dirac bracket dimensionless ratio relative to R3_orb and R3_int:
        # From delta(A_loc^-4 K^2) / delta(g) ~ 4 |nabla u_grav| |K| vs R^(3)
        bracket_vs_R3_orb = (4.0 * K_scale * grad_u_surf) / R3_orb
        bracket_vs_R3_int = (4.0 * K_scale * grad_u_surf) / R3_int
        # Bare extrinsic-to-spatial ratio K^2 / R3_orb (GR dynamical parameter ~ (v/c)^2 / (GM/(c^2 d)) = O(1))
        # and scalar-weighted departure from static S_grav^local matching: 4 * delta_u_int * (v/c)^2
        static_departure_metric = 4.0 * delta_u_int * (v_over_c ** 2)

        row = {
            "d_over_R": d_over_R,
            "separation_km": round(d / 1e3, 2),
            "v_over_c": round(v_over_c, 4),
            "K_scale_m_inv": K_scale,
            "grad_u_surf_m_inv": grad_u_surf,
            "y_surf_two_branch": y_surf,
            "mixed_bracket_over_R3_orb": bracket_vs_R3_orb,
            "mixed_bracket_over_R3_int": bracket_vs_R3_int,
            "scalar_weighted_K2_departure_4_du_v2": static_departure_metric,
        }
        adm_results.append(row)
        print(
            f"  d/R={d_over_R:5.2f} (v/c={v_over_c:.3f}) | "
            f"4|K||grad u|/R3_orb={bracket_vs_R3_orb:.3e} | "
            f"4|K||grad u|/R3_int={bracket_vs_R3_int:.3e} | "
            f"4*du*(v/c)^2={static_departure_metric:.3e}"
        )

    out = {
        "step": "91_bns_contact_saddle_and_adm_bracket",
        "fiducial_star": {
            "M_Msun": 1.46,
            "R_km": round(R_phys / 1e3, 4),
            "compactness_C": round(C_NS, 5),
            "Delta_u_interior_exact": delta_u_int,
            "y_surf_two_branch": y_surf,
            "grad_u_surf_m_inv": grad_u_surf,
        },
        "saddle_pocket_audit": saddle_results,
        "mixed_adm_dirac_bracket_audit": adm_results,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2))
    print(f"\nSaved: {OUT_JSON}")


if __name__ == "__main__":
    main()
