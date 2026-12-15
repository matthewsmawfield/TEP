#!/usr/bin/env python3
"""Step 56b: Paper 0-native wide-binary operator-split theorem and closure reproduction.

Resolves Issue #76 by deriving and numerically verifying the operator split between:
  (A) Comparable-mass field wide binaries solved on the nonlinear Galactic background
      (resolved embedded PDE pure-propagator reading, q^2 = 1), and
  (B) Hierarchical three-body Solar-System sub-pairs inside a dominant body's
      pre-existing nonlinear shell (algebraic nested-vertex projection S_Sigma(X_dom)^2 y).

Mathematical proof verified numerically here:
1. Gauss-flux conservation: Because the static scalar field equation is in exact
   divergence form div[P_,X(X) grad(phi)] = rho_* A_,phi, Gauss's theorem gives
   oint P_,X grad(phi) . dA = Q_0 on any surface enclosing a compact star: zero
   exterior charge renormalization (q_star = 1).
2. Linearized anisotropic Green's function: Expanding grad(phi) = u_0 z_hat + grad(psi)
   in the far field yields partial_i(K_ij partial_j psi) = 4 pi delta^3(r) with
   K_ij = P_,X(u_0) [delta_ij + Delta(u_0) z_hat_i z_hat_j], Delta = u_0 f'(u_0)/f(u_0).
   The exact orientation-averaged radial response is

       <y_rad>_Omega = S_Sigma(X_bg) * arctan(sqrt(Delta)) / sqrt(Delta),

   carrying EXACTLY ONE inverse-stiffness factor S_Sigma = 1/P_,X(u_0). At the
   self-consistent solar-circle scalar shear u_0 = 0.162910 (P_,X = 1.8731,
   Delta = 1.0142), this evaluates to 0.418226, matching the resolved nonlinear
   PDE far-field output y_far = 0.420004 to 0.42%. Multiplying y_emb by an extra
   S_Sigma(X_bg)^2 therefore double/triple-counts the ambient medium response.
3. Paper 0-native reproduction of the derived-ambient embedded PDE + 3D isotropic
   deprojection across all three labelled readings (pure_propagator q^2=1,
   single_vertex_S q^2=1/P_,X, corpus_vertex_S2 q^2=1/P_,X^2), with SHA-256
   cross-check against sibling artifact TEP-WB/results/outputs/020_scalar_shear_ambient.json.

Outputs: results/step_56b_wb_operator_closure.json
"""

import csv
import hashlib
import json
import math
import sys
import time
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, curve_fit

PROJECT_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(PROJECT_ROOT / "scripts" / "steps"))

import step_56_embedded_two_branch as step56  # noqa: E402

AU = 1.496e11
M_SUN = 1.989e30
G = 6.674e-11
C = 299792458.0
H0 = 70e3 / 3.085677581e22
BETA = -1.0
G_T = C * H0 / (2.0 * BETA ** 2)
K = 16.03

# Solar-circle kinematic inputs (identical to TEP-WB step_020)
R_SUN_KPC = 8.2
V_C_KMS = 233.0
KPC_M = 3.085677581e19
G_OBS_SUN = (V_C_KMS * 1e3) ** 2 / (R_SUN_KPC * KPC_M)

# Reference empirical benchmark (selection-caveated per Issue #40)
ALPHA_OBS = 0.366
ALPHA_ERR = 0.012
R_S_FIT = 2646.0
R_S_ERR_TOTAL = 609.0


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def px_sector(u: float, sector: str) -> float:
    if sector == "baseline":
        return 1.0 + u * u
    if sector == "exp_interp":
        return (1.0 - math.exp(-K * abs(u) / math.sqrt(2.0))) + u * u
    return K * abs(u) / math.sqrt(2.0) + u * u


def dpx_du_sector(u: float, sector: str) -> float:
    if sector == "baseline":
        return 2.0 * u
    if sector == "exp_interp":
        return (K / math.sqrt(2.0)) * math.exp(-K * abs(u) / math.sqrt(2.0)) + 2.0 * u
    return K / math.sqrt(2.0) + 2.0 * u


def solve_ambient_self_consistent(sector: str) -> dict:
    """Solve u_bar * (P_X(u_bar^2/2) + 2 beta^2) = g_obs,sun / g_t."""
    y_obs = G_OBS_SUN / G_T

    def eq(ub):
        return ub * (px_sector(ub, sector) + 2.0 * BETA ** 2) - y_obs

    u0 = float(brentq(eq, 1e-6, 50.0))
    px = float(px_sector(u0, sector))
    gN = px * u0 * G_T
    g_shear = 2.0 * BETA ** 2 * u0 * G_T
    return {
        "u0": u0,
        "xi_env": 0.5 * u0 * u0,
        "two_xi_env": u0 * u0,
        "P_X_env": px,
        "S_Sigma_env": 1.0 / px,
        "g_N_m_s2": float(gN),
        "g_shear_m_s2": float(g_shear),
        "g_obs_m_s2": float(gN + g_shear),
        "baryonic_share_of_vc2": float(gN / G_OBS_SUN),
        "vc_baryonic_kms": float(V_C_KMS * math.sqrt(gN / G_OBS_SUN)),
        "naive_total_accel_ratio_a_sun_over_gt": float(y_obs),
    }


def linearized_green_function_theorem(u0: float, sector: str) -> dict:
    """Exact analytic linearized anisotropic Green's function on a uniform gradient u0.

    K_ij = P_X(u0) [delta_ij + Delta(u0) z_hat_i z_hat_j], Delta = u0 * dP_X/du / P_X.
    """
    px = px_sector(u0, sector)
    dpx = dpx_du_sector(u0, sector)
    delta = (u0 * dpx) / px
    s_sigma = 1.0 / px

    # Exact closed-form radial orientation average: S_Sigma * arctan(sqrt(Delta)) / sqrt(Delta)
    angular_rad = math.atan(math.sqrt(delta)) / math.sqrt(delta) if delta > 0 else 1.0
    y_rad_analytic = s_sigma * angular_rad

    # Exact magnitude orientation average <|grad psi| r^2>_Omega via quadrature
    def _y_mag(mu):
        s2 = 1.0 - mu * mu
        c2 = mu * mu
        num = math.sqrt(s2 + c2 / (1.0 + delta) ** 2)
        den = (s2 + c2 / (1.0 + delta)) ** 1.5
        return num / (px * math.sqrt(1.0 + delta) * den)

    y_mag_analytic, _ = quad(_y_mag, 0.0, 1.0)
    return {
        "u0": float(u0),
        "P_X": float(px),
        "S_Sigma_single_factor": float(s_sigma),
        "Delta_anisotropy": float(delta),
        "K_perp": float(px),
        "K_parallel": float(px * (1.0 + delta)),
        "angular_factor_rad": float(angular_rad),
        "y_rad_orient_mean_analytic": float(y_rad_analytic),
        "y_mag_orient_mean_analytic": float(y_mag_analytic),
    }


def verify_gauss_flux_conservation(psi: np.ndarray, u0: float, sector: str) -> dict:
    """Verify Gauss's theorem oint (J_tot - J_bg) . dA = 4 pi on cylindrical boxes.

    Confirms zero exterior scalar charge renormalization (q_star = 1) for a compact
    source in the flux-conserving P(X) sector.
    """
    # Compute cell-centred gradients and axisymmetric face fluxes matching step_56
    # Use spherical shells via flux across cylindrical boundary s=S_box, |z|<=Z_box
    ds = step56.ds
    dz = step56.dz
    s_centers = step56.s
    z_centers = step56.z

    # Exact finite-volume discrete divergence integrated over cylindrical control volumes
    # matching step_56's face flux definition
    f_bg = step56.f_flux(abs(u0), sector)
    J_bg_z = f_bg * u0

    # Face gradients
    # Radial faces at s_{i+1/2} = (i+1)*ds, i = 0..NS-2
    dpsi_ds_r = (psi[1:, :] - psi[:-1, :]) / ds
    dpsi_dz_r = np.zeros_like(dpsi_ds_r)
    dpsi_dz_r[:, 1:-1] = 0.25 * (
        (psi[1:, 2:] - psi[1:, :-2]) + (psi[:-1, 2:] - psi[:-1, :-2])
    ) / dz
    dpsi_dz_r[:, 0] = 0.5 * ((psi[1:, 1] - psi[1:, 0]) + (psi[:-1, 1] - psi[:-1, 0])) / dz
    dpsi_dz_r[:, -1] = 0.5 * ((psi[1:, -1] - psi[1:, -2]) + (psi[:-1, -1] - psi[:-1, -2])) / dz
    a_r_mag = np.sqrt(dpsi_ds_r ** 2 + (u0 + dpsi_dz_r) ** 2)
    J_s_r = step56.f_flux(a_r_mag, sector) * dpsi_ds_r

    # Axial faces at z_{j+1/2} = -ZMAX + (j+1)*dz, j = 0..NZ-2
    dpsi_dz_z = (psi[:, 1:] - psi[:, :-1]) / dz
    dpsi_ds_z = np.zeros_like(dpsi_dz_z)
    dpsi_ds_z[1:-1, :] = 0.25 * (
        (psi[2:, 1:] - psi[:-2, 1:]) + (psi[2:, :-1] - psi[:-2, :-1])
    ) / ds
    dpsi_ds_z[-1, :] = 0.5 * ((psi[-1, 1:] - psi[-2, 1:]) + (psi[-1, :-1] - psi[-2, :-1])) / ds
    a_z_mag = np.sqrt(dpsi_ds_z ** 2 + (u0 + dpsi_dz_z) ** 2)
    J_z_z = step56.f_flux(a_z_mag, sector) * (u0 + dpsi_dz_z) - J_bg_z

    # Integrate outward flux across nested cylindrical shells around the origin
    shell_checks = []
    vol_elem = 2.0 * np.pi * step56.SS * ds * dz
    for r_box in (1.0, 2.0, 4.0, 6.0):
        i_max = int(np.searchsorted(s_centers, r_box))
        j_lo = int(np.searchsorted(z_centers, -r_box))
        j_hi = int(np.searchsorted(z_centers, r_box))
        i_max = min(max(i_max, 2), step56.NS - 2)
        j_lo = max(j_lo, 1)
        j_hi = min(j_hi, step56.NZ - 2)

        # Cylindrical side wall at face i_max (s = (i_max+1)*ds)
        s_face = (i_max + 1) * ds
        flux_side = float(np.sum(J_s_r[i_max, j_lo:j_hi + 1]) * 2.0 * np.pi * s_face * dz)
        # Top cap at face j_hi (outward +z) and bottom cap at face j_lo-1 (outward -z)
        annuli = 2.0 * np.pi * s_centers[:i_max + 1] * ds
        flux_top = float(np.sum(J_z_z[:i_max + 1, j_hi] * annuli))
        flux_bot = float(-np.sum(J_z_z[:i_max + 1, j_lo - 1] * annuli))
        flux_tot = flux_side + flux_top + flux_bot

        # Enclosed discrete source integral
        q_enclosed = float(np.sum(step56.rho[:i_max + 1, j_lo:j_hi + 1] * vol_elem[:i_max + 1, j_lo:j_hi + 1]))
        shell_checks.append({
            "box_half_extent_rstar": float(r_box),
            "flux_integrated": flux_tot,
            "source_enclosed": q_enclosed,
            "q_eff_over_q0": float(flux_tot / q_enclosed) if q_enclosed > 0 else np.nan,
            "rel_error": float(abs(flux_tot - q_enclosed) / q_enclosed) if q_enclosed > 0 else np.nan,
        })

    max_rel_err = max(c["rel_error"] for c in shell_checks)
    return {
        "shells": shell_checks,
        "max_flux_conservation_rel_error": float(max_rel_err),
        "q_star_implied": float(np.mean([c["q_eff_over_q0"] for c in shell_checks])),
        "passed": bool(max_rel_err < 1e-2),
    }


def _mk_interp(xr, yr):
    xr = np.asarray(xr, dtype=float)
    yr = np.asarray(yr, dtype=float)

    def f(x):
        scalar = np.ndim(x) == 0
        x = np.atleast_1d(np.asarray(x, dtype=float))
        out = np.interp(x, xr, yr)
        lo = x < xr[0]
        out[lo] = yr[0] * (x[lo] / xr[0]) ** (4.0 / 3.0)
        out[x > xr[-1]] = yr[-1]
        return float(out[0]) if scalar else out

    return f


def _r_star_au(m_msun: float) -> float:
    return math.sqrt(G * m_msun * M_SUN / G_T) / AU


def _canonical(x, a, rs):
    return 1.0 + a * (1.0 - np.exp(-x / rs))


def _forward_profile(s_obs, rs_au_arr, f, q2, ntheta=24, deproject=True):
    mu = (np.arange(ntheta) + 0.5) / ntheta
    inv_sin = 1.0 / np.sqrt(np.clip(1.0 - mu ** 2, 1e-3, None))
    out = np.zeros(s_obs.size)
    rs_col = rs_au_arr[:, None]
    for i, si in enumerate(s_obs):
        if deproject:
            x = si * inv_sin[None, :] / rs_col
        else:
            x = np.full((rs_au_arr.size, 1), si) / rs_col
        ybar = float(np.mean(f(x)))
        out[i] = math.sqrt(1.0 + 2.0 * BETA ** 2 * q2 * ybar)
    return out


def run():
    t0 = time.time()
    wb_root = PROJECT_ROOT.parent / "TEP-WB"
    prof_csv = wb_root / "results" / "outputs" / "015_derived_operator_profiles.csv"
    wb_020_json = wb_root / "results" / "outputs" / "020_scalar_shear_ambient.json"

    if not prof_csv.exists():
        raise FileNotFoundError(f"Missing sibling profile CSV: {prof_csv}")

    s_obs, obs, sem = [], [], []
    with open(prof_csv) as f:
        for r in csv.DictReader(f):
            s_obs.append(float(r["sep_AU"]))
            obs.append(float(r["observed"]))
            sem.append(float(r["sem"]))
    s_obs = np.array(s_obs)
    obs = np.array(obs)
    sem = np.array(sem)
    obs_n = obs / obs[:5].mean()
    p_obs_wt, _ = curve_fit(_canonical, s_obs, obs_n, p0=[0.36, 2646.0], sigma=sem)
    obs_a, obs_r = float(p_obs_wt[0]), float(p_obs_wt[1])

    # Identical mass draw to TEP-WB step_020 for exact reproducibility
    rng = np.random.default_rng(314159)
    sig = math.sqrt(math.log(1.0 + 0.42 ** 2))
    mu_l = math.log(1.24) - 0.5 * sig ** 2
    M = rng.lognormal(mu_l, sig, 4000)
    M = M[(M >= 0.1) & (M <= 5.7)]
    rs_arr = np.array([_r_star_au(m) for m in M])

    sectors_out = {}
    for sector in ("two_branch", "baseline", "exp_interp"):
        amb = solve_ambient_self_consistent(sector)
        u0 = amb["u0"]
        lin_thm = linearized_green_function_theorem(u0, sector)

        # Save/restore mutable globals in step_56
        saved = {k: getattr(step56, k) for k in ("STARVE", "STARVE_LAM", "KPHI_C", "KPHI_PERT", "PSI_FROZEN", "PHI0")}
        try:
            psi = step56.solve_embedded(u0, sector)
            radii, ym = step56.orient_mean_profile(psi)
            f0 = float(step56.f_flux(abs(u0), sector))
            gauss_check = verify_gauss_flux_conservation(psi, u0, sector)
        finally:
            for k, v in saved.items():
                setattr(step56, k, v)

        y_far = float(ym[-6:].mean())
        interp_y = _mk_interp(radii, ym)

        readings = {}
        for label, q2 in (
            ("pure_propagator", 1.0),
            ("single_vertex_S", 1.0 / f0),
            ("corpus_vertex_S2", (1.0 / f0) ** 2),
        ):
            for dp, tag in ((True, "deprojected"), (False, "raw_s")):
                pred = _forward_profile(s_obs, rs_arr, interp_y, q2, deproject=dp)
                pn = pred / pred[:5].mean()
                p, _ = curve_fit(_canonical, s_obs, pn, p0=[0.36, 2646.0], sigma=sem)
                readings[f"{label}_{tag}"] = {
                    "q2": float(q2),
                    "deprojected": bool(dp),
                    "alpha": float(p[0]),
                    "Rs_AU": float(p[1]),
                    "alpha_sigma": float(abs(p[0] - obs_a) / ALPHA_ERR),
                    "Rs_sigma": float(abs(p[1] - obs_r) / R_S_ERR_TOTAL),
                }

        sectors_out[sector] = {
            "ambient": amb,
            "linearized_green_function_theorem": {
                **lin_thm,
                "pde_y_far": y_far,
                "pde_over_analytic_rad_ratio": float(y_far / lin_thm["y_rad_orient_mean_analytic"]),
                "pde_over_analytic_mag_ratio": float(y_far / lin_thm["y_mag_orient_mean_analytic"]),
            },
            "gauss_flux_conservation_check": gauss_check,
            "readings": readings,
            "canonical_wide_binary_reading": "pure_propagator_deprojected",
        }
        print(
            f"[{sector:10s}] u0={u0:.5f} P_X={f0:.4f} | y_rad_analytic={lin_thm['y_rad_orient_mean_analytic']:.4f} "
            f"vs PDE y_far={y_far:.4f} | Gauss q_star={gauss_check['q_star_implied']:.4f} | "
            f"pure_prop alpha={readings['pure_propagator_deprojected']['alpha']:.4f}, "
            f"Rs={readings['pure_propagator_deprojected']['Rs_AU']:.1f} AU | "
            f"vertex_S2 alpha={readings['corpus_vertex_S2_deprojected']['alpha']:.4f}",
            flush=True,
        )

    # Cross-check against sibling TEP-WB step_020 artifact with SHA-256 provenance
    sibling_check = {"present": wb_020_json.exists()}
    if wb_020_json.exists():
        wb_data = json.loads(wb_020_json.read_text())
        wb_tb = wb_data["sectors"]["two_branch"]["readings"]
        native_tb = sectors_out["two_branch"]["readings"]
        diffs = {}
        for rk in ("pure_propagator_deprojected", "single_vertex_S_deprojected", "corpus_vertex_S2_deprojected"):
            diffs[rk] = {
                "alpha_abs_diff": float(abs(native_tb[rk]["alpha"] - wb_tb[rk]["alpha"])),
                "Rs_abs_diff_AU": float(abs(native_tb[rk]["Rs_AU"] - wb_tb[rk]["Rs_AU"])),
            }
        sibling_check.update({
            "path": "../TEP-WB/results/outputs/020_scalar_shear_ambient.json",
            "sha256": _sha256(wb_020_json),
            "profile_csv_sha256": _sha256(prof_csv),
            "max_alpha_diff": float(max(d["alpha_abs_diff"] for d in diffs.values())),
            "max_Rs_diff_AU": float(max(d["Rs_abs_diff_AU"] for d in diffs.values())),
            "reading_diffs": diffs,
            "exact_reproduction": bool(
                max(d["alpha_abs_diff"] for d in diffs.values()) < 1e-6
                and max(d["Rs_abs_diff_AU"] for d in diffs.values()) < 1e-3
            ),
        })

    out = {
        "step": "56b_wb_operator_closure",
        "schema_version": "1.0-paper0-native-operator-split-closure",
        "elapsed_sec": float(time.time() - t0),
        "operator_split_theorem": {
            "comparable_mass_field_wide_binaries": (
                "Solved directly by the embedded nonlinear elliptic PDE div[P_,X grad phi] = rho "
                "on the uniform solar-circle scalar-shear background u_0 = 0.162910. By Gauss's "
                "divergence theorem, compact stars have zero flux renormalization (q_star = 1), "
                "and the linearized anisotropic Green's function <y_rad>_Omega = S_Sigma(X_bg) * "
                "arctan(sqrt(Delta))/sqrt(Delta) proves that y_emb ALREADY contains exactly one "
                "ambient inverse-stiffness factor S_Sigma = 1/P_,X(u_0). Hence the action-derived "
                "operator is pure_propagator_deprojected (q^2 = 1); multiplying by S_Sigma^2 "
                "double/triple-counts the ambient medium stiffness."
            ),
            "hierarchical_solar_system_pairs": (
                "Algebraic nested-vertex projection R_hier(s) = S_Sigma(X_dom)^2 y(s) ~ y^3 ~ s^4 "
                "applies strictly to unresolved hierarchical sub-pairs buried deep inside a dominant "
                "body's pre-existing nonlinear shell (e.g. Earth-Moon in the solar shell), NOT to "
                "comparable-mass field wide binaries."
            ),
            "ambient_semantics_correction": (
                "The embedded boundary condition u_0 = 0.162910 is the scalar-shear gradient variable "
                "solving u_0(P_,X + 2 beta^2) = g_obs,sun/g_t (g_N = 1.038e-10, g_shear = 1.108e-10 m/s^2), "
                "NOT the naive total circular acceleration ratio a_sun/g_t ~ 0.63 (legacy 0.57)."
            ),
            "empirical_selection_caveat_ref": (
                "Comparison to observed alpha_sat=0.366 +/- 0.012, R_s=2646 +/- 609 AU uses the "
                "baseline Paper 13 sample; selection-consistent observational reanalysis is tracked "
                "separately under Issue #40 and will be evaluated once against this pre-registered "
                "pure_propagator_deprojected (q^2=1) operator."
            ),
        },
        "inputs": {
            "g_t_m_s2": G_T,
            "k_two_branch": K,
            "R_sun_kpc": R_SUN_KPC,
            "v_c_kms": V_C_KMS,
            "g_obs_sun_m_s2": G_OBS_SUN,
            "step_56_sha256": _sha256(PROJECT_ROOT / "scripts" / "steps" / "step_56_embedded_two_branch.py"),
        },
        "sectors": sectors_out,
        "sibling_tep_wb_step_020_crosscheck": sibling_check,
    }

    dest = PROJECT_ROOT / "results" / "step_56b_wb_operator_closure.json"
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(dest, "w") as f:
        json.dump(out, f, indent=2)
    print(f"Wrote {dest} (exact sibling reproduction: {sibling_check.get('exact_reproduction')})")


if __name__ == "__main__":
    run()
