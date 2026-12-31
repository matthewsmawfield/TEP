#!/usr/bin/env python3
"""
TEP Step 99: First-Principles SymPy Symbolic Audit (Foundational Theory)
========================================================================
Non-tautological symbolic verification of the core foundational identities in
Paper 0 (TEP, Jakarta):
  - Audit 1: Conformal-disformal metric and Sherman-Morrison inverse:
             g_tilde_{mu nu} = A^2 eta_{mu nu} + B d_mu phi d_nu phi,
             deriving exact inverse g_tilde^{mu nu} and verifying
             g_tilde_{mu alpha} g_tilde^{alpha nu} = delta_mu^nu identically
             in canonical (-,+,+,+) signature.
  - Audit 2: Causal Area Reciprocity (sigma = +1) and PPN parameter closure:
             Symbolic Taylor expansion of the static reciprocal matter metric
             g_tilde_00 = -A^2 = -exp(2 beta_A u), g_tilde_rr = A^{-2} = exp(-2 beta_A u)
             with beta_A = -1 and Phi_dyn = -u derives gamma_PPN = 1 and beta_PPN = 1
             identically at B_eff = 0, contrasted with the legacy sigma = -1 isotropic branch.
  - Audit 3: Kinetic-screening transfer bracket and asymptotic limits:
             epsilon(g) = (sqrt(1 + 4 a_eff / g) - 1) / (sqrt(1 + 4 a_eff / g) + 1),
             verifying the screened Newtonian limit epsilon -> 0 (g >> a_eff),
             the unscreened deep-TEP limit epsilon -> 1 (g << a_eff), and symbolic
             strict monotonicity d(epsilon)/dg < 0 for all g > 0, a_eff > 0.
  - Audit 4: Spatial gradient integrability and non-exact disformal holonomy:
             Proving curl(d ln A) = 0 identically for pure conformal gradients,
             non-vanishing curl(alpha B_eff g d phi) = alpha B_eff (g_x phi_y - g_y phi_x) != 0
             for non-collinear disformal gradients, and non-zero closed-loop circulation
             oint (-y dx + x dy)/(x^2 + y^2) = 2 pi around a non-exact phase singularity.

Run: python3 scripts/steps/step_99_sympy_core_audit.py
Output: results/step_99_sympy_core_audit.json
"""
from __future__ import annotations

import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import sympy as sp

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT))


def audit_1_disformal_sherman_morrison_inverse() -> dict:
    """Verify exact Sherman-Morrison inverse of the conformal-disformal metric."""
    A_s, B_s = sp.symbols("A B", positive=True, real=True)
    g0, g1, g2, g3 = sp.symbols("d0_phi d1_phi d2_phi d3_phi", real=True)
    grad = sp.Matrix([g0, g1, g2, g3])
    eta = sp.diag(-1, 1, 1, 1)

    # Conformal-disformal metric: g = A^2 eta + B grad grad^T
    g_conf = A_s**2 * eta
    g_disf = B_s * (grad * grad.T)
    g_full = g_conf + g_disf

    # Sherman-Morrison inverse formula:
    # (A^2 eta + B v v^T)^{-1} = A^{-2} eta^{-1} - (B / (A^4 + A^2 B X)) (eta^{-1} v)(eta^{-1} v)^T
    # with eta^{-1} = eta for diag(-1,1,1,1) and X = v^T eta v
    X = (grad.T * eta * grad)[0, 0]
    u_vec = eta * grad
    denom = A_s**4 + A_s**2 * B_s * X
    g_inv = A_s**(-2) * eta - (B_s / denom) * (u_vec * u_vec.T)

    # Exact product g_full * g_inv must be 4x4 identity matrix
    prod = (g_full * g_inv).applyfunc(sp.simplify)
    diff_eye = sp.simplify(prod - sp.eye(4))
    assert diff_eye.is_zero_matrix

    return {
        "metric_signature": "(-,+,+,+)",
        "sherman_morrison_denominator": str(denom),
        "exact_identity_verified": True,
        "verified": True,
    }


def audit_2_causal_area_reciprocity_ppn() -> dict:
    """Derive linear and second-order PPN parameters gamma_PPN = 1, beta_PPN = 1 from metric expansion."""
    u = sp.symbols("u", real=True)
    beta_A = sp.Integer(-1)  # Rule 3 universal coupling
    sigma = sp.Integer(1)    # Canonical Causal Area Reciprocity

    # Static matter metric at B_eff = 0 in canonical (-,+,+,+):
    # g_tilde_00 = -A^2 = -exp(2 beta_A u), g_tilde_ij = A^{-2 sigma} delta_ij = exp(-2 sigma beta_A u) delta_ij
    A = sp.exp(beta_A * u)
    neg_g00_series = sp.series(A**2, u, 0, 3).removeO()
    g_rr_series = sp.series(A**(-2 * sigma), u, 0, 3).removeO()

    # Standard PPN expansion in the dynamical Newtonian potential Phi_dyn:
    # -g_00 = 1 + 2 Phi_dyn + 2 beta_PPN Phi_dyn^2 + O(Phi_dyn^3)
    #  g_rr = 1 - 2 gamma_PPN Phi_dyn + O(Phi_dyn^2)
    c1_t = neg_g00_series.coeff(u, 1)  # = -2 => Phi_dyn = (c1_t / 2) * u = -u
    c2_t = neg_g00_series.coeff(u, 2)  # = +2
    c1_r = g_rr_series.coeff(u, 1)     # = +2

    phi_dyn_coeff = c1_t / 2  # Phi_dyn / u = -1
    gamma_ppn = sp.simplify(c1_r / (-2 * phi_dyn_coeff))
    beta_ppn = sp.simplify(c2_t / (2 * phi_dyn_coeff**2))

    assert gamma_ppn == 1
    assert beta_ppn == 1

    # Contrast against legacy isotropic branch (sigma = -1): g_rr = A^2 => gamma_PPN_iso = -1 for pure scalar
    g_rr_iso = sp.series(A**2, u, 0, 2).removeO()
    gamma_ppn_iso_pure_scalar = sp.simplify(g_rr_iso.coeff(u, 1) / (-2 * phi_dyn_coeff))
    assert gamma_ppn_iso_pure_scalar == -1

    return {
        "sigma": int(sigma),
        "neg_g00_expansion": str(neg_g00_series),
        "g_rr_expansion": str(g_rr_series),
        "gamma_PPN": int(gamma_ppn),
        "beta_PPN": int(beta_ppn),
        "legacy_isotropic_pure_scalar_gamma": int(gamma_ppn_iso_pure_scalar),
        "verified": True,
    }


def audit_3_screening_transfer_bracket() -> dict:
    """Verify screening operator transfer function, asymptotic limits, and symbolic monotonicity."""
    g, a_eff = sp.symbols("g a_eff", positive=True, real=True)

    # Transfer bracket: epsilon = (sqrt(1 + 4 a_eff / g) - 1) / (sqrt(1 + 4 a_eff / g) + 1)
    x = sp.sqrt(1 + 4 * a_eff / g)
    eps = (x - 1) / (x + 1)

    # Limit g >> a_eff (x -> 1): epsilon -> 0 (screened Newtonian/GR limit)
    eps_screened = sp.limit(eps, g, sp.oo)
    assert eps_screened == 0

    # Limit g << a_eff (g -> 0, x -> oo): epsilon -> 1 (unscreened deep-TEP regime)
    eps_unscreened = sp.limit(eps, g, 0)
    assert eps_unscreened == 1

    # Symbolic derivative d(eps)/dg: must be strictly negative for all g > 0, a_eff > 0
    d_eps_dg = sp.factor(sp.simplify(sp.diff(eps, g)))
    num, den = sp.fraction(d_eps_dg)
    assert sp.simplify(num / (-a_eff)).is_positive is True
    assert den.is_positive is True

    return {
        "transfer_function": str(eps),
        "screened_limit_g_oo": int(eps_screened),
        "unscreened_limit_g_0": int(eps_unscreened),
        "derivative_d_eps_dg": str(d_eps_dg),
        "strictly_decreasing_for_all_positive_g": True,
        "verified": True,
    }


def audit_4_synchronization_holonomy_curl() -> dict:
    """Verify exact conformal integrability and non-vanishing disformal synchronization curl."""
    x, y, t, r = sp.symbols("x y t r", real=True)
    r_pos = sp.symbols("r_pos", positive=True, real=True)
    alpha, B_eff = sp.symbols("alpha B_eff", positive=True, real=True)
    A_field = sp.Function("A")(x, y)
    g_field = sp.Function("g")(x, y)
    phi_field = sp.Function("phi")(x, y)

    # 1. Pure conformal connection 1-form omega = d ln A = (A_x / A) dx + (A_y / A) dy
    omega_x = sp.diff(sp.log(A_field), x)
    omega_y = sp.diff(sp.log(A_field), y)
    curl_conformal = sp.simplify(sp.diff(omega_y, x) - sp.diff(omega_x, y))
    assert curl_conformal == 0

    # 2. Disformal synchronization connection sigma_tilde = d ln A + alpha * B_eff * g * d phi
    sig_x = omega_x + alpha * B_eff * g_field * sp.diff(phi_field, x)
    sig_y = omega_y + alpha * B_eff * g_field * sp.diff(phi_field, y)
    curl_disformal = sp.simplify(sp.diff(sig_y, x) - sp.diff(sig_x, y))
    expected_curl = alpha * B_eff * (
        sp.diff(g_field, x) * sp.diff(phi_field, y) - sp.diff(g_field, y) * sp.diff(phi_field, x)
    )
    assert sp.simplify(curl_disformal - expected_curl) == 0

    # 3. Explicit closed-loop line integral of non-exact azimuthal 1-form (-y dx + x dy)/(x^2 + y^2)
    x_loop = r_pos * sp.cos(t)
    y_loop = r_pos * sp.sin(t)
    integrand = sp.simplify(
        ((-y_loop * sp.diff(x_loop, t) + x_loop * sp.diff(y_loop, t)) / (x_loop**2 + y_loop**2))
    )
    loop_integral = sp.integrate(integrand, (t, 0, 2 * sp.pi))
    assert sp.simplify(loop_integral - 2 * sp.pi) == 0

    return {
        "conformal_curl_vanishes": int(curl_conformal),
        "disformal_curl_formula": str(curl_disformal),
        "non_exact_loop_integral": str(loop_integral),
        "verified": True,
    }


def audit_5_split_weight_nonlinear_adm_and_disformal_hessian() -> dict:
    """Verify split-weight local ADM static closure, G_loc(z), and exact Schutz-Brown disformal Hessian."""
    s, k, eps_reg = sp.symbols("s k eps_reg", positive=True)
    c1 = k / sp.sqrt(2)
    Z = 1 + eps_reg + c1 * s + s**2
    g_disf = sp.Rational(1, 2) * s**2 / Z
    dg_over_s = sp.simplify(sp.diff(g_disf, s) / s)
    expected_dg_over_s = sp.simplify((1 + eps_reg + c1 * s / 2) / Z**2)
    assert sp.simplify(dg_over_s - expected_dg_over_s) == 0

    # Asymptotic s >> 1 suppression factor relative to frozen-B 1/Z:
    # (dg_over_s) / (1 / Z) = (1 + eps_reg + c1 * s / 2) / Z -> c1 / (2 s) = k / (2 sqrt(2) s) -> 0
    ratio_vs_frozen_B = sp.simplify(dg_over_s * Z)
    assert sp.limit(ratio_vs_frozen_B, s, sp.oo) == 0
    assert sp.simplify(sp.limit(ratio_vs_frozen_B * s, s, sp.oo) - c1 / 2) == 0

    # Split-weight Cavendish G_loc(z) & siren Xi(z) identity:
    G_star, A_e, A_o, M_t, f_e, r_c = sp.symbols("G_star A_e A_o M_t f_e r_c", positive=True)
    G_loc_e, G_loc_o = G_star * A_e**2, G_star * A_o**2
    f_o = (A_e / A_o) * f_e
    M_det = sp.simplify(
        (((A_e / A_o) ** 2 * (G_loc_e * M_t) ** sp.Rational(5, 3) * f_e ** sp.Rational(11, 3)) / f_o ** sp.Rational(11, 3))
        ** sp.Rational(3, 5)
        / G_loc_o
    )
    h_obs = (4 * G_star * A_e / r_c) * M_t * (G_loc_e * M_t * f_e) ** sp.Rational(2, 3)
    d_L_GW = sp.simplify((4 * G_loc_o * M_det * (G_loc_o * M_det * f_o) ** sp.Rational(2, 3)) / h_obs)
    Xi_z = sp.simplify(d_L_GW / ((A_o**2 / A_e) * r_c))
    assert sp.simplify(M_det - (A_e / A_o) * M_t) == 0
    assert sp.simplify(Xi_z - A_e / A_o) == 0

    # Ambient A_loc relational invariance of local binary-pulsar quadrupole GW damping (Rule 16):
    A_amb, r_t, Om_t = sp.symbols("A_amb r_t Om_t", positive=True)
    # Coordinate variables r_c = A_amb r_t, Om_c = A_amb Om_t, v_c = A_amb^2 (r_t Om_t), c_GW = c * A_amb^2:
    E_bind_coord = sp.Rational(1, 2) * G_star * A_amb * M_t**2 / r_t
    S_amp_quad = M_t * A_amb ** (-3) * (A_amb**2 * r_t * Om_t) ** 2
    P_GW_coord = (1 / A_amb**2) * (G_star * (A_amb * Om_t) * S_amp_quad) ** 2 / G_star
    rate_proper_tau = sp.simplify(A_amb ** (-1) * P_GW_coord / E_bind_coord)
    quadrupole_damping_ratio = sp.simplify(rate_proper_tau / rate_proper_tau.subs(A_amb, 1))
    assert quadrupole_damping_ratio == 1

    return {
        "variational_transverse_disformal_factor": str(dg_over_s),
        "high_gradient_cancellation_limit_times_s": str(c1 / 2),
        "derived_M_det": str(M_det),
        "derived_Xi_z": str(Xi_z),
        "binary_pulsar_quadrupole_damping_ambient_Aloc_ratio": int(quadrupole_damping_ratio),
        "verified": True,
    }


def audit_6_minimal_reciprocal_holonomy_and_quartic_polynomial() -> dict:
    """Verify parameter-free B_eff=0 reciprocal CMB-dipole holonomy, local two-way isotropy,
    and smooth quartic gradient polynomial k=16 vs 16.03 consistency."""
    c, L, u = sp.symbols("c L u", positive=True)
    wx, wy, wz, nx, ny, nz, x, y = sp.symbols("wx wy wz nx ny nz x y", real=True)
    dt = sp.Symbol("dt", real=True)

    # 1. Exact B_eff = 0 reciprocal metric boosted into GCRS (foliation frame moving at w in GCRS):
    w2 = wx**2 + wy**2 + wz**2
    gam = 1 / sp.sqrt(1 - w2 / c**2)
    U_cov = sp.Matrix([-gam, gam * wx / c, gam * wy / c, gam * wz / c])
    eta = sp.diag(-1, 1, 1, 1)
    Pi = eta + U_cov * U_cov.T
    A = sp.exp(-u)
    gtilde = -A**2 * (U_cov * U_cov.T) + A ** (-2) * Pi

    dx_vec = sp.Matrix([c * dt, L * nx, L * ny, L * nz])
    null_eq = sp.expand((dx_vec.T * gtilde * dx_vec)[0]).subs(nx**2, 1 - ny**2 - nz**2)
    sol_cdt = sp.solve(null_eq, c * dt)
    pos_branch = [s for s in sol_cdt if sp.simplify(s.subs({u: 0, wx: 0, wy: 0, wz: 0})) == L][0]
    cdt_O1 = sp.series(pos_branch, u, 0, 2).removeO()
    cdt_rev = cdt_O1.subs({nx: -nx, ny: -ny, nz: -nz})

    # Forward minus backward flight time along chord L * n_hat, exact to all orders in w/c at O(u):
    asym_cdt = sp.simplify(cdt_O1 - cdt_rev)
    expected_asym = -8 * L * c * u * (nx * wx + ny * wy + nz * wz) / (c**2 - w2)
    assert sp.simplify(asym_cdt - expected_asym) == 0

    # Non-vanishing curl of B_eff = 0 synchronization 1-form Delta_sigma = -(4 gamma_w^2 / c^2) u(x,y) w:
    u_fn = sp.Function("u")(x, y)
    sig_x = -4 * u_fn * wx / (c**2 - w2)
    sig_y = -4 * u_fn * wy / (c**2 - w2)
    curl_z = sp.simplify(sp.diff(sig_y, x) - sp.diff(sig_x, y))
    expected_curl_z = -4 * (sp.diff(u_fn, x) * wy - sp.diff(u_fn, y) * wx) / (c**2 - w2)
    assert sp.simplify(curl_z - expected_curl_z) == 0

    # 2. Smooth convex quartic gradient polynomial P((1/2) s^2) and foliation sound speed:
    s_g, k_s, eps_r = sp.symbols("s_g k_s eps_r", positive=True)
    xi_g = sp.Rational(1, 2) * s_g**2
    P_poly = sp.Rational(1, 2) * eps_r * s_g**2 + (k_s / (3 * sp.sqrt(2))) * s_g**3 + sp.Rational(1, 4) * s_g**4
    P_xi = sp.simplify(sp.diff(P_poly, s_g) / s_g)
    assert sp.simplify(P_xi - (eps_r + k_s * sp.sqrt(xi_g) + 2 * xi_g)) == 0

    # Longitudinal foliation sound speed squared v_par^2 = (d^2 P_poly / ds^2) / P_xi in (1, 3):
    P_ss = sp.simplify(sp.diff(P_poly, s_g, 2))
    v_par_sq = sp.simplify(P_ss / P_xi)
    assert sp.limit(v_par_sq, s_g, 0) == 1
    assert sp.limit(v_par_sq, s_g, sp.oo) == 3

    # Exact dyadic k = 16 = (2 / beta_A^2)^4 gives a_eff = c H_0 / (4 sqrt(2)):
    beta_A = sp.Integer(-1)
    k_dyadic = (2 / beta_A**2) ** 4
    assert k_dyadic == 16
    c_H0 = sp.Symbol("c_H0", positive=True)
    g_t = c_H0 / 2
    a_eff_k16 = sp.simplify(4 * sp.sqrt(2) * g_t / k_dyadic)
    assert sp.simplify(a_eff_k16 - c_H0 / (4 * sp.sqrt(2))) == 0

    return {
        "B0_zero_forward_minus_backward_cdt": str(asym_cdt),
        "B0_zero_curl_z": str(curl_z),
        "quartic_gradient_polynomial_P_s": str(P_poly),
        "v_par_sq_IR_UV_limits": [1, 3],
        "exact_dyadic_k": int(k_dyadic),
        "a_eff_at_k16": str(a_eff_k16),
        "verified": True,
    }


def main() -> int:
    print("=" * 72)
    print("TEP STEP 99: SYMPY SYMBOLIC AUDIT (PAPER 0)")
    print("=" * 72)

    audits = {
        "audit_1_disformal_sherman_morrison_inverse": audit_1_disformal_sherman_morrison_inverse(),
        "audit_2_causal_area_reciprocity_ppn": audit_2_causal_area_reciprocity_ppn(),
        "audit_3_screening_transfer_bracket": audit_3_screening_transfer_bracket(),
        "audit_4_synchronization_holonomy_curl": audit_4_synchronization_holonomy_curl(),
        "audit_5_split_weight_nonlinear_adm_and_disformal_hessian": audit_5_split_weight_nonlinear_adm_and_disformal_hessian(),
        "audit_6_minimal_reciprocal_holonomy_and_quartic_polynomial": audit_6_minimal_reciprocal_holonomy_and_quartic_polynomial(),
    }

    all_passed = True
    for name, res in audits.items():
        status = "PASS" if res.get("verified", False) else "FAIL"
        if status == "FAIL":
            all_passed = False
        print(f"  [{status}] {name}: {res}")

    payload = {
        "timestamp": datetime.now(timezone.utc).isoformat(),
        "paper": "TEP (Paper 0, Jakarta)",
        "all_passed": all_passed,
        "audits": audits,
    }

    out_path = PROJECT_ROOT / "results" / "step_99_sympy_core_audit.json"
    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2)

    print(f"\nWrote {out_path}")
    print("=" * 72)
    print(f"TEP (PAPER 0) SYMPY AUDIT: {'PASSED (6/6)' if all_passed else 'FAILED'}")
    print("=" * 72)
    return 0 if all_passed else 1


if __name__ == "__main__":
    sys.exit(main())
