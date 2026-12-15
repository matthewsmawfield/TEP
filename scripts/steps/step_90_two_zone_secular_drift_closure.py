#!/usr/bin/env python3
"""Static two-zone check using the relative-excursion quartic of Paper 0.

Write u_grav = b + v, where b is the local Galactic baseline. At fixed
matter density and radius in the static radial approximation, the quartic
force is proportional to v**3 and the matter source to rho * exp(-b-v).
Sweeping b is equivalent to solving for v with rho replaced by
rho * exp(-b). This includes the effect of b on the source and leaves
the quartic centered on the environmental baseline.

This check evaluates the differential lapse factor for a mode/orbit
frequency ratio and the propagation factor c*tau_round_trip/(2*L) for
a frozen radial path. For the reciprocal metric with B=0, that factor is
exp(-v_station)*integral(exp(2*v), dr)/integral(exp(v), dr), where L is
matter-frame proper path length on the frozen slice. Uniform A_loc and
A_sp factors cancel. Motion of the endpoints, intrinsic mode evolution,
and matching to the time-dependent Sun/Galaxy are outside this check.
"""

import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.integrate import trapezoid

import step_53_unified_profile as profile

OUT_FILE = Path(__file__).resolve().parents[2] / "results/step_90_two_zone_secular_drift_closure.json"
GALACTIC_FLOOR = 2.8e-7
MOON_RADIUS_OVER_EARTH = 60.3
AMBIENT_DENSITY = 1e-30  # g/cm^3, the Step 85 radial control
LAMBDA_CASSINI = 7.526e-66  # Paper 0 local relative-excursion normalization


def observables(baseline, outer_radius, points, lam_m2):
    """Return log lapse ratios and log frozen-path delay per proper distance."""
    density_scale = np.exp(-baseline)
    ambient = AMBIENT_DENSITY * density_scale

    def density(radius):
        return density_scale * profile.smooth_density(
            radius, profile.REARTH, 5.51, AMBIENT_DENSITY
        )

    radius, excursion, _, residual, _ = profile.solve_body(
        profile.MEARTH, profile.REARTH, density, ambient,
        profile.u_eq(ambient, lam_m2), n=points, r_out_fac=outer_radius, lam_m2=lam_m2,
    )
    radius = radius / profile.REARTH
    orbital = np.interp(MOON_RADIUS_OVER_EARTH, radius, excursion)
    station = np.interp(1.0, radius, excursion)
    core = np.interp([0.05, 0.35, 0.65, 1.0], radius, excursion)
    along_ray = (radius > 1.0) & (radius < MOON_RADIUS_OVER_EARTH)
    ray_radius = np.r_[1.0, radius[along_ray], MOON_RADIUS_OVER_EARTH]
    ray_excursion = np.r_[station, excursion[along_ray], orbital]

    def log_mean_exp(multiplier):
        # expm1/log1p preserve the small excursion around the unit mean.
        return np.log1p(
            trapezoid(np.expm1(multiplier * ray_excursion), ray_radius)
            / (MOON_RADIUS_OVER_EARTH - 1.0)
        )

    log_path_factor = -station + log_mean_exp(2) - log_mean_exp(1)
    return np.r_[orbital - core, log_path_factor], float(residual)


def run_check():
    profile.OPERATOR = "two_branch"
    rows = []
    for branch, lam_m2 in (
        ("step_85_reference", profile.LAM_M2),
        ("cassini_relative_excursion", profile.LAM_M2 * LAMBDA_CASSINI / profile.LAMBDA),
    ):
        for outer_radius, points in [(100, 4000), (100, 8000), (200, 4000), (500, 4000)]:
            zero, _ = observables(0.0, outer_radius, points, lam_m2)
            floor, residual = observables(GALACTIC_FLOOR, outer_radius, points, lam_m2)
            derivatives = []
            for step in (1e-2, 1e-3):
                plus, _ = observables(GALACTIC_FLOOR + step, outer_radius, points, lam_m2)
                minus, _ = observables(GALACTIC_FLOOR - step, outer_radius, points, lam_m2)
                derivatives.append((plus - minus) / (2 * step))
            rows.append({
                "quartic": branch,
                "outer_radius_over_earth": outer_radius,
                "radial_points": points,
                "balance_residual": residual,
                "zero_to_galactic_floor_change": (floor - zero).tolist(),
                "galactic_floor_derivative_per_unit_baseline": derivatives[1].tolist(),
                "secant_step_refinement_abs_difference": np.abs(derivatives[1] - derivatives[0]).tolist(),
            })

    maximum_lapse = max(
        max(map(abs, row["galactic_floor_derivative_per_unit_baseline"][:4])) for row in rows
    )
    maximum_path = max(abs(row["galactic_floor_derivative_per_unit_baseline"][-1]) for row in rows)
    derivative_spread = np.ptp(
        [row["galactic_floor_derivative_per_unit_baseline"] for row in rows], axis=0
    )
    stable = max(derivative_spread) < 1e-19 and all(
        row["balance_residual"] < 1e-8
        and max(row["secant_step_refinement_abs_difference"]) < 1e-19
        for row in rows
    )
    # D6's proposed lapse mechanism needs an order-unity differential.
    no_order_unity_response = maximum_lapse < 1e-6

    return {
        "step": "step_90_two_zone_secular_drift_closure",
        "status": "PASS" if stable and no_order_unity_response else "FAIL",
        "scope": "Static spherical Earth, matched ambient density control, fixed material profile, B=0",
        "galactic_floor": GALACTIC_FLOOR,
        "samples": [
            "log_lapse_ratio_0.05R_to_Moon", "log_lapse_ratio_0.35R_to_Moon",
            "log_lapse_ratio_0.65R_to_Moon", "log_lapse_ratio_surface_to_Moon",
            "log_frozen_radial_round_trip_per_proper_length",
        ],
        "rows": rows,
        "max_derivative_spread_across_mesh_boundary_and_quartic": float(max(derivative_spread)),
        "maximum_abs_lapse_ratio_derivative": maximum_lapse,
        "maximum_abs_path_factor_derivative": maximum_path,
        "order_unity_lapse_driver_supported": not no_order_unity_response,
        "nested_secular_status": "OPEN",
        "provenance": {
            "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
            "radial_solver_sha256": hashlib.sha256(Path(profile.__file__).read_bytes()).hexdigest(),
        },
    }


def main():
    result = run_check()
    OUT_FILE.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps({k: v for k, v in result.items() if k != "rows"}, indent=2))
    return int(result["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
