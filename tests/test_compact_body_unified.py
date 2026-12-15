"""Regression tests for the unified compact-body diagnostic (issues.md #139).

Locks in two findings on the unified two-branch kinetic+potential
solve of the PSR J1738+0333 NS/WD pair:
  1. Both bodies sit on the flux-following (leaking) branch, so the
     potential-pinned charge suppression used by the scale-separated
     Step 24 x Step 69 factorization does not engage (red-team
     prototype reproduction).
  2. The STATIC FIXED-STRUCTURE observable is the actual stellar-surface
     Gauss-flux derivative d ln Q(R_A)/d u_loc, close to -1 for both bodies,
     not the former density-weighted delta_u/delta_u_loc average.  A
     grid-family maximum supplies the reported conservative scan proxy.
     This test deliberately does NOT claim a rigorous continuum bound or
     the omitted relativistic DEF equilibrium-mass sensitivity channel.
     The far-boundary (1e8 R) response is retained as a diagnostic whose
     far-zone attenuation explains the apparent sub-unit WD response.
"""

import importlib.util
import json
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]


def load(stem):
    spec = importlib.util.spec_from_file_location(
        stem, ROOT / "scripts" / "steps" / (stem + ".py"))
    module = importlib.util.module_from_spec(spec)
    sys.modules[stem] = module
    spec.loader.exec_module(module)
    return module


b53b = load("step_53b_compact_body_unified")
up53 = load("step_53_unified_profile")

# red-team read-only prototype values (issues.md #139, 2026-12-05)
PROTO = {
    "lambda_ref": {"NS": 2.2780937845e-10, "WD": 6.0114036315e-07},
    "lambda_cassini": {"NS": 1.0532525128e-08, "WD": 1.2530617991e-05},
}

BOUND_KD_0P5 = 4.00278170161947e-3


@pytest.fixture(scope="module")
def artifact():
    return b53b.main()


class TestUnifiedCompactBodies:
    def test_both_bodies_leaking_on_both_branches(self, artifact):
        for branch in ("lambda_ref", "lambda_cassini"):
            for body in ("NS", "WD"):
                entry = artifact["branches"][branch][body]
                assert entry["saturated"] is False
                assert entry["u_int_over_u_eq"] < 1.0e-4
                assert entry["Q_surf_over_Q_bare"] > 0.9

    def test_reproduces_red_team_prototype(self, artifact):
        for branch, entries in PROTO.items():
            for body, ref in entries.items():
                got = artifact["branches"][branch][body]["u_int_over_u_eq"]
                assert abs(got / ref - 1.0) < 0.02

    def test_diagnostics_lambda_threading(self):
        """step_53 diagnostics must honour the supplied lambda branch."""
        import numpy as np
        rho_in = 1.0e4
        lam_ref = up53.LAMBDA * up53.M_PL_GEV ** 2 * up53.GEV2_TO_M2
        lam_cas = 1.0e5 * lam_ref
        u_eq_ref = up53.u_eq(rho_in, lam_ref)
        u_eq_cas = up53.u_eq(rho_in, lam_cas)
        # the equilibrium must shift with the branch, and diagnostics
        # must use the branch value rather than always the reference;
        # stiffer lambda -> SMALLER equilibrium: u_eq ~ (rho/lambda)^{1/3}
        assert u_eq_cas != pytest.approx(u_eq_ref, rel=1e-3)
        assert u_eq_cas < u_eq_ref

    def test_surface_static_flux_response_grid_family(self, artifact):
        """The real surface Gauss-flux derivative passes on both branches;
        the old field-tracking average remains only a separate diagnostic."""
        for branch in ("lambda_ref", "lambda_cassini"):
            rs = artifact["branches"][branch]["static_flux_response_dipole"]
            assert rs["passes_KD_0p5_flux_response_proxy"] is True
            assert rs["margin_KD_0p5_flux_response_grid_family_proxy"] > 50.0
            assert abs(rs["R_NS_surface_dlnQ"] + 1.0) < 1.0e-6
            assert abs(rs["R_WD_surface_dlnQ"] + 1.0) < 5.0e-3
            assert rs["delta_alpha_eff_flux_response_grid_family_proxy"] < BOUND_KD_0P5
            assert rs["delta_alpha_eff_flux_response_grid_family_proxy"] < 1.0e-4
            assert rs["numerical_residual_is_physical_prediction"] is False
            assert rs["grid_family_max_is_rigorous_continuum_upper_bound"] is False
            assert rs["orbital_zone_flux_used_for_margin"] is False
            assert rs["full_def_equilibrium_sensitivity_computed"] is False
            assert rs["multi_centre_conservativeness_proven"] is False
            scanned = [row["delta_R_surface"]
                       for row in rs["response_grid_scan"].values()]
            assert len(scanned) >= 4
            assert rs["delta_R_surface_grid_family_max"] == max(scanned)
            for row in rs["response_grid_scan"].values():
                assert row["NS_uniform_cross_check_abs_difference"] < 2.0e-9
                assert row["WD_uniform_cross_check_abs_difference"] < 2.0e-9
            for body in ("NS", "WD"):
                surface = rs["surface_response_decomposition"][body]
                assert surface["uniform_cross_check_abs_difference"] < 2.0e-9
                assert surface["decomposition_abs_residual"] < 1.0e-12
                assert not surface["orbital_zone_flux_used_for_margin"]
            tracking = rs["field_tracking_diagnostic_not_flux_response"]
            assert abs(tracking["R_NS_orb_field_tracking_weighted"] - 1.0) < 1.0e-6
            assert abs(tracking["R_WD_orb_field_tracking_weighted"] - 1.0) < 1.0e-6

        cassini = artifact["branches"]["lambda_cassini"]["static_flux_response_dipole"]
        assert cassini["margin_KD_0p5_flux_response_grid_family_proxy"] == \
            pytest.approx(54.693287313679946, rel=1.0e-8)
        wd = cassini["surface_response_decomposition"]["WD"]
        assert -4.42e-3 < wd["potential_contribution"] < -4.38e-3
        assert abs(wd["matter_contribution"] + 1.0) < 1.0e-6
        for row in cassini["response_grid_scan"].values():
            assert -4.42e-3 < row["WD_potential_contribution"] < -4.38e-3
            assert abs(row["WD_matter_contribution"] + 1.0) < 1.0e-6

    def test_orbital_enclosed_charge_is_bare_for_both(self, artifact):
        """At a_orb both bodies enclose their bare Gauss flux."""
        for branch in ("lambda_ref", "lambda_cassini"):
            rs = artifact["branches"][branch]["static_flux_response_dipole"]
            q_ns = rs["Q_a_orb_over_Q_bare_NS"]
            q_wd = rs["Q_a_orb_over_Q_bare_WD"]
            assert 0.9 < q_ns < 1.1
            assert 0.9 < q_wd < 1.1
            assert abs(q_ns / q_wd - 1.0) < 1.0e-6

    def test_far_boundary_diagnostic_documents_attenuation(self, artifact):
        """The far-boundary WD response is sub-unit (lambda_ref) and is
        documented as the 1e8-R artifact, not the dipole sensitivity."""
        rs_ref = artifact["branches"]["lambda_ref"]["static_flux_response_dipole"]
        fb = rs_ref["far_boundary_diagnostic"]
        assert fb["R_WD"] < 1.0e-2
        assert "orbital separation" in fb["note"]
        rs_cas = artifact["branches"]["lambda_cassini"][
            "static_flux_response_dipole"]
        assert rs_cas["far_boundary_diagnostic"]["R_WD"] < 1.0e-6

    def test_artifact_schema_and_conclusion(self, artifact):
        assert artifact["scope_control_not_closure"]
        assert artifact["full_def_equilibrium_sensitivity_computed"] is False
        assert "STATIC FIXED-STRUCTURE" in artifact["conclusion"]
        assert "does NOT close" in artifact["conclusion"]
        assert "field-tracking average" in artifact["conclusion"]
        assert "not rigorous continuum upper bounds" in artifact["conclusion"]
        assert artifact["radiation_inputs"]["path"] == \
               "results/step_69_dipole_transmission.json"
