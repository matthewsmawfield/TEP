"""Physical and analytic regressions for the October consistency repairs.
Run: python -m unittest discover -s TEP/tests -p 'test_consistency_repairs.py'
"""
import json
import sys
import unittest
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import eigsh, norm

ROOT = Path(__file__).resolve().parents[1]
STEPS = ROOT / 'scripts/steps'
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(STEPS))
from core.evidence import model_comparison_summary, sigma_from_p_value
import step_53_unified_profile as unified_profile
from step_04_gamma_derivation import earth_flux_background
from step_21_lapse_solvability import solve_unshifted_maximal_lapse
from step_79_inhomogeneous_eigenmodes import scalar_bloch_operator
from step_80_shared_lapse_action_derivation import (
    preferred_frame_orbit_averaged_ppn_checks,
    radial_tail_integral,
)
from step_81_action_contract_audit import derive as derive_action_contract


class ConsistencyRepairs(unittest.TestCase):
    def test_radial_tail_against_analytic_integrals(self):
        r = np.geomspace(1., 100., 4000)
        np.testing.assert_allclose(radial_tail_integral(r, 2*r), 100**2-r**2,
                                   rtol=1e-12, atol=1e-10)
        np.testing.assert_allclose(radial_tail_integral(r, r**-2), 1/r-1/100,
                                   rtol=1e-6, atol=1e-12)
        self.assertEqual(radial_tail_integral(r, r**-2)[-1], 0.)

    def test_bloch_eigenvalue_against_constant_coefficient_solution(self):
        n, f, m, theta = 6, 2.5, .37, .8
        ones = np.ones((n, n, n))
        op = scalar_bloch_operator(f*ones, m*ones, 1/n, (theta, 0., 0.))
        self.assertLess(norm(op-op.conjugate().T), 1e-12)
        ev = eigsh(op, k=1, which='SA', return_eigenvectors=False, tol=1e-11)[0]
        expected = m + 4*f*n*n*np.sin(theta/(2*n))**2
        self.assertAlmostEqual(ev, expected, places=9)

    def test_admissible_evolving_lapse_and_rejected_static_shift(self):
        result = solve_unshifted_maximal_lapse(N=12)
        self.assertTrue(result['converged'])
        self.assertLess(result['hamiltonian_max_residual'], 1e-8)
        self.assertLess(result['required_Pi2_for_maximal_closure'], 0.)
        self.assertFalse(result['maximal_canonical_admissible'])
        self.assertTrue(result['cmc_valid'])
        self.assertGreater(result['cmc_alpha'].min(), 0.)
        self.assertLess(result['cmc_relative_residual'], 1e-8)
        self.assertAlmostEqual(result['cmc_volume_mean_lapse'], 1., places=12)
        self.assertGreater(result['cmc_Kdot'], 0.)

    def test_acoustic_shell_reduction_matches_bbn_step20(self):
        audit = derive_action_contract()
        red = audit['acoustic_shell_reduction']
        eff = audit['effective_acoustic_prescription']
        self.assertTrue(red['matches_bbn_step20_within_1e12'])
        self.assertLess(red['flux_law_residual'], 1e-12)
        self.assertAlmostEqual(
            red['K_sp_spatial_sound_shell_derived'],
            eff['K_sp_spatial_sound_shell'],
            places=12,
        )
        self.assertAlmostEqual(
            red['c_p_eff_squared_derived'],
            eff['c_p_eff_squared_derived'],
            places=12,
        )

    def test_preferred_frame_orbit_averaged_ppn_identities(self):
        pf = preferred_frame_orbit_averaged_ppn_checks()
        self.assertTrue(pf['constant_u0_acceleration_identically_zero'])
        self.assertEqual(pf['matched_alpha_1_eff_formula'], '-8*beta_A**2*y_tb')
        self.assertEqual(pf['matched_alpha_2_eff_formula'], '0')
        self.assertEqual(pf['bertrand_perihelion_shift_per_orbit_rad'], '-8*pi*y_tb/3')

    def test_evidence_utilities_json_and_boundary_safety(self):
        self.assertEqual(sigma_from_p_value(1.0), 0.0)
        self.assertTrue(np.isinf(sigma_from_p_value(0.0)))
        summary = model_comparison_summary(0.0, 1000.0)
        self.assertTrue(np.isfinite(summary['bf']))
        json.dumps(summary, allow_nan=False)

    def test_step04_two_branch_does_not_mutate_unified_default(self):
        before = unified_profile.OPERATOR
        earth_flux_background(n=200)
        self.assertEqual(unified_profile.OPERATOR, before)

    def test_split_weight_nonlinear_adm_and_variational_disformal_hyperbolicity(self):
        s86 = json.loads((ROOT / 'results/step_86_unified_lensing_and_local_covariant_closure.json').read_text())
        sw = s86['split_weight_local_nonlinear_adm_closure']
        self.assertTrue(sw['single_F_TT_candidate_obstruction_confirmed'])
        self.assertTrue(sw['split_weight_static_Psi_sp_equals_Phi_dyn_exact'])
        self.assertTrue(sw['c_GW_sq_equals_c_EM_sq_everywhere'])
        self.assertTrue(sw['WKB_IGM_measure_equals_one'])
        self.assertEqual(sw['curved_inhomogeneous_gauge_fixed_det_omega_degree'], 2)

        s88 = json.loads((ROOT / 'results/step_88_microscopic_disformal_eft_closure.json').read_text())
        fh88 = s88['fluid_hyperbolicity_audit_B0_eq_1']
        self.assertTrue(fh88['ns_core_bulk_at_gsurf_strictly_hyperbolic_variational_exact'])
        self.assertLess(fh88['regimes']['ns_core_bulk_at_gsurf']['D_s_perp_exact'], 1e-4)

        s89 = json.loads((ROOT / 'results/step_89_relativistic_tov_binary_pulsar_closure.json').read_text())
        fh89 = s89['two_branch_interior_backreaction']['step_88_disformal_fluid_hyperbolicity_tov_audit']
        self.assertTrue(fh89['core_bulk_r_ge_0p0013_strictly_hyperbolic_variational_exact'])
        self.assertLess(fh89['enclosed_nonhyperbolic_gradient_node_volume_fraction'], 1e-8)

        # Gauss-Codazzi 4D equivalence, zero-parameter B=0 reciprocal holonomy floor, and SymPy Audit 6:
        self.assertTrue(sw['nonlinear_4d_gauss_codazzi_residual_zero'])
        self.assertTrue(sw['single_field_conformal_time_clock_factorization_verified'])
        b0_floor = s88['zero_parameter_B0_eq_0_reciprocal_cmb_holonomy_floor']
        self.assertGreater(b0_floor['meo_20000km_60deg_continental']['direction_reversed_CW_minus_CCW_s'], 3.0e-20)
        self.assertLess(b0_floor['wettzell_gring_4mx4m_control']['ratio_to_earth_sagnac'], 1.0e-12)
        nodes = fh88['stellar_gradient_node_crossover_radii']
        self.assertLess(nodes['sun_core_saddle']['enclosed_volume_fraction'], 1.0e-17)
        self.assertLess(nodes['white_dwarf_core_saddle']['enclosed_volume_fraction'], 1.0e-13)


if __name__ == '__main__':
    unittest.main()
