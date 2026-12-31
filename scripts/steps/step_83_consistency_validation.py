#!/usr/bin/env python3
"""Fail on numerical or scope regressions in the selected consistency repairs.
This validates specified calculations, not the full TEP framework.
"""
import hashlib
import json
import re
from pathlib import Path
import numpy as np
from step_20_landscape_existence import build_landscape, fd_laplacian, solve_landscape, M_PL

ROOT = Path(__file__).resolve().parents[2]


def read(name):
    return json.loads((ROOT/'results'/name).read_text())


def validate():
    checks = {}
    lapse = read('step_21_lapse_solvability.json')
    checks['physical_CMC_initial_slices'] = all(
        x['hamiltonian_converged'] and x['hamiltonian_max_residual'] < 1e-8
        and x['evolving_cmc_initial_slice']['lapse_range'][0] > 0
        and x['evolving_cmc_initial_slice']['lapse_equation_relative_residual'] < 1e-8
        and not x['maximal_slice_diagnostic']['canonical_closure_established']
        for x in lapse['grids'])
    checks['khronon_imposed_stress_lapse_equation_solved'] = all(
        x.get('noncanonical_khronon_static_slice', {}).get('static_maximal_slice_established_on_khronon_branch', False)
        for x in lapse['grids'])
    congruence = read('step_21_congruence_preservation.json')
    checks['negative_kinetic_density_cannot_pass'] = not (
        congruence['joint_solution']['Pi_star2'] < 0 and congruence['verdict'] == 'PASS')
    spectra = read('step_79_inhomogeneous_eigenmodes.json')
    checks['homogeneous_gauge_status_not_overclaimed'] = (
        'UNRESOLVED' in spectra['classification_verdict']['homogeneous_secular_mode'])
    checks['saved_lowest_coupled_eigenpairs_resolved'] = all(
        np.isfinite(value) and value < 1e-4
        for run in (spectra['primary_run_N24'], spectra['convergence_check_N32'])
        for value in run['full_coupled_einstein_scalar_operator']['eigenpair_residual_norms'].values())
    bloch = spectra['supercell_bloch_and_gauge_reduction_audit']
    checks['actual_scalar_Bloch_eigenpairs_obey_bound'] = all(
        x['lowest_scalar_eigenvalue'] >= bloch['all_twist_scalar_lower_bound'] - 1e-8
        and x['eigenpair_absolute_residual'] < 1e-6 and x['hermitian_error'] < 1e-8
        for x in bloch['sampled_bloch_eigenpairs'])
    checks['conditional_Bloch_scope_explicit'] = not (
        bloch['full_coupled_infinite_volume_stability_established']
        or bloch['background_resolved_for_quartic']
        or bloch['gauge_reduction_established'])
    checks['resolved_quartic_coupled_spectrum_positive_unprojected'] = bool(
        spectra.get('resolved_quartic_two_branch_coupled_audit', {}).get('all_grids_strictly_positive_unprojected', False))
    quartic = spectra['resolved_quartic_two_branch_coupled_audit']
    checks['quartic_benchmark_scope_and_residuals_verified'] = (
        not quartic.get('scalar_background_equation_solved', True)
        and not quartic.get('full_action_stability_established', True)
        and all(r['hamiltonian_max_residual'] < 1e-8
                and min(r['unprojected_coupled_lowest_evals']) >= r['all_twist_coupled_lower_bound']
                and all(v < 1e-5 for v in r['eigenpair_residual_norms'].values())
                for r in quartic['grids']))
    joint_q = spectra.get('joint_on_shell_quartic_two_branch_coupled_audit', {})
    checks['joint_on_shell_quartic_coupled_spectrum_positive_unprojected'] = bool(
        joint_q.get('scalar_background_equation_solved', False)
        and joint_q.get('background_resolved_for_quartic', False)
        and joint_q.get('all_grids_strictly_positive_unprojected', False)
        and all(r['scalar_euler_lagrange_max_residual'] < 1e-10
                and r['hamiltonian_max_residual'] < 1e-10
                and r['all_twist_coupled_lower_bound'] > 0
                and min(r['unprojected_coupled_lowest_evals']) >= r['all_twist_coupled_lower_bound']
                and all(v < 1e-7 for v in r['eigenpair_residual_norms'].values())
                for r in joint_q.get('grids', [])))
    comp_c = spectra.get('completed_canonical_reconstructed_coupled_audit', {})
    checks['completed_canonical_reconstructed_matter_second_variation_positive'] = bool(
        comp_c.get('includes_matter_coupling_second_variation', False)
        and comp_c.get('includes_metric_constraint_response', False)
        and not comp_c.get('requires_homogeneous_mode_projection', True)
        and comp_c.get('all_grids_strictly_positive_unprojected', False)
        and all(r['hamiltonian_max_residual'] < 1e-10
                and r['bare_V_rec_pp_mean'] < 0
                and r['complete_V_eff_pp_mean'] > 0
                and r['lowest_unprojected_euclidean_lambda_0'] > 0.4
                and r['lowest_unprojected_coupled_lambda_0'] > 0.4
                and all(v < 1e-7 for v in r['eigenpair_residual_norms'].values())
                for r in comp_c.get('grids', [])))
    bound = read('step_82_stability_lower_bound.json')
    checks['ambient_discrete_bounds_positive'] = all(
        x['branches']['ambient']['operator_lower_bound'] > 0 for x in bound['grids'])
    checks['pure_local_discrete_bounds_positive'] = all(
        x['branches']['pure_local']['operator_lower_bound'] > 0 for x in bound['grids'])
    # Independently check the background sign against the original Hamiltonian
    # equation, rather than accepting a converged flag for the wrong sign.
    background_residuals = {}
    for n in (24, 32):
        data = build_landscape(n, 1., 4, .05, 1., .8, 2., .05, 2., 1., 15.)
        delta = fd_laplacian(n, 1/n)
        sol = solve_landscape(data['S0'], data['g'], delta, verbose=False)
        psi = sol['psi']
        if n == 24:
            saved = spectra['primary_run_N24']
            checks['saved_spectrum_uses_physical_Hamiltonian_background'] = bool(
                abs(sol['lam'] - saved['lambda_offset']) < 1e-9
                and abs(float(psi.min()) - saved['psi_min']) < 1e-9
                and abs(float(psi.max()) - saved['psi_max']) < 1e-9)
        residual = ((delta @ psi.ravel()).reshape(psi.shape)
                    + psi**5*(data['S0']+sol['lam'])/(4*M_PL**2)
                    + psi*data['g']/(8*M_PL**2))
        background_residuals[str(n)] = float(np.max(np.abs(residual)))
    checks['physical_Hamiltonian_sign_verified'] = all(v < 1e-8 for v in background_residuals.values())
    rays = read('step_80_shared_lapse_action_derivation.json')['ppn_and_matter_sector']
    ray = rays['ray_integrated_cassini_shapiro_and_doppler']
    threshold = rays['cassini_bound_abs_gamma_minus_1']
    checks['specified_solar_ray_benchmarks_pass'] = all(
        abs(ray[k]) < threshold for k in
        ('gamma_PPN_minus_1_ray_doppler_observable', 'gamma_PPN_minus_1_ray_shapiro_observable'))
    action_audit = read('step_81_action_contract_audit.json')
    checks['acoustic_shell_flux_and_prescription_values_verified'] = bool(
        action_audit.get('acoustic_shell_reduction', {}).get('matches_bbn_step20_within_1e12', False)
        and action_audit['acoustic_shell_reduction']['flux_law_residual'] < 1e-12)
    shell = action_audit['acoustic_shell_reduction']
    checks['native_shell_hessian_not_conflated_with_effective_prescription'] = (
        shell['native_secant_identity_verified']
        and abs(shell['native_secant_value'] - 1/shell['y_s_sound_horizon']) < 1e-12
        and shell['native_longitudinal_value'] > shell['native_secant_value']
        and not shell['quadratic_perturbation_mapping_established'])
    checks['spherical_shell_hessian_invariants_verified'] = bool(
        shell.get('spherical_rms_ir_limit_equals_sqrt2_over_ys', False)
        and abs(shell['spherical_frobenius_rms_value'] - shell['K_sp_spatial_sound_shell_derived']) / shell['K_sp_spatial_sound_shell_derived'] < 1e-3)
    two_inv = action_audit.get('two_invariant_chronometric_closure', {})
    checks['two_invariant_chronometric_outskirt_and_acoustic_closure'] = bool(
        two_inv.get('galaxy_outskirt_rolling_cosmos_closed', False)
        and two_inv.get('retains_local_time_derivative_for_waves_steps_69_85', False)
        and two_inv.get('sound_horizon_frobenius_rms_closure_verified', False))
    charges = read('step_24_compact_body_charge_closure.json')
    dipole = read('step_69_dipole_transmission.json')
    unified = read('step_53b_unified_compact_bodies.json')
    checks['r15_outgoing_and_scale_separated_controls'] = bool(
        charges.get('constraint', {}).get('lambda_cassini', {}).get('passes_without_refitting', False)
        and charges.get('preferred_frame_alpha1_hat', {}).get('branches', {}).get('lambda_cassini', {}).get('passes_charge_only', False)
        and dipole.get('verdict', {}).get('selected_two_branch_step24_coupled_passes', False)
        and dipole.get('selected_two_branch_outgoing_dipole_evaluation', {}).get('j0337_hierarchical_y3_passes', False))
    flux_channels = [branch['static_flux_response_dipole']
                     for branch in unified['branches'].values()]
    checks['r15_static_surface_flux_response_grid_family_validated'] = bool(
        len(unified.get('response_scan_grids', [])) >= 4
        and all(row['passes_KD_0p5_flux_response_proxy']
                and row['delta_R_surface_grid_family_max'] == max(
                    scan['delta_R_surface']
                    for scan in row['response_grid_scan'].values())
                and abs(row['delta_alpha_eff_flux_response_grid_family_proxy']
                        - row['alpha0_DEF']
                        * row['delta_R_surface_grid_family_max']
                        * row['T_amp_two_branch']) < 1e-15
                and abs(row['margin_KD_0p5_flux_response_grid_family_proxy']
                        - row['bound_KD_0p5']
                        / row['delta_alpha_eff_flux_response_grid_family_proxy']) < 1e-8
                and all(scan['NS_uniform_cross_check_abs_difference'] < 2e-9
                        and scan['WD_uniform_cross_check_abs_difference'] < 2e-9
                        for scan in row['response_grid_scan'].values())
                and all(surface['uniform_cross_check_abs_difference'] < 2e-9
                        and surface['decomposition_abs_residual'] < 1e-12
                        and not surface['orbital_zone_flux_used_for_margin']
                        for surface in row['surface_response_decomposition'].values())
                and not row['numerical_residual_is_physical_prediction']
                and not row['grid_family_max_is_rigorous_continuum_upper_bound']
                and not row['orbital_zone_flux_used_for_margin']
                for row in flux_channels))
    j1738 = next(s for s in dipole['selected_two_branch_outgoing_dipole_evaluation']['systems']
                 if s['system'] == 'J1738+0333')
    alpha1_control = j1738['preferred_frame_alpha1_hat_shell_shear_control']
    checks['pulsar_alpha1_shell_shear_control_arithmetic'] = bool(
        alpha1_control['passes_shell_shear']
        and abs(alpha1_control['alpha1_hat_abs_shell_shear']
                - 8.0 * alpha1_control['S_Sigma_pair_shell_y_tb_at_a_orb']) < 1e-15
        and not alpha1_control['strong_field_sensitivity_mapping_established'])
    checks['r15_full_def_closure_not_overclaimed'] = bool(
        not unified['full_def_equilibrium_sensitivity_computed']
        and not dipole['verdict']['full_def_strong_field_closure_established']
        and all(not row['full_def_equilibrium_sensitivity_computed']
                and not row['multi_centre_conservativeness_proven']
                for row in flux_channels))
    s85 = read('step_85_ambient_clock_transfer.json')
    checks['step85_ambient_clock_transfer_validated'] = bool(
        s85['static_limit']['gate_pass']
        and abs(s85['static_limit']['T_surface'] - 1.0) < 1e-5
        and all(abs(r['T_surface'] - 1.0) < 5e-2 for r in s85['rows'] if r['freq_hz'] <= 1e-5))
    s86 = read('step_86_unified_lensing_and_local_covariant_closure.json')
    s86_sw = s86.get('split_weight_local_nonlinear_adm_closure', {})
    checks['step86_unified_lensing_and_local_covariant_closure'] = bool(
        s86['status'] == 'PASS'
        and s86['unified_lensing_and_shared_cone']['M_lens_over_M_dyn_sigma1'] == '1'
        and s86['unified_lensing_and_shared_cone']['W_EM_kin_equals_W_TT_kin']
        and s86['unified_lensing_and_shared_cone']['W_EM_grad_equals_W_TT_grad']
        and s86['unified_lensing_and_shared_cone']['c_GW_sq_equals_c_EM_sq_identically']
        and s86['unified_lensing_and_shared_cone']['WKB_tensor_measure_identically_one']
        and s86['preferred_frame_ppn_general_sigma']['alpha2_eff_general_sigma'] == '0'
        and s86['preferred_frame_ppn_general_sigma']['quantitative_checks_sigma1']['LLR_canonical_potential_charge_control']['passes']
        and s86['preferred_frame_ppn_general_sigma']['quantitative_checks_sigma1']['J1738_shell_shear_control']['passes']
        and s86['local_covariant_cuscuton_khronon_completion']['extra_propagating_scalar_DOF_on_SVT_cuscuton_branch'] == 0
        and s86['local_covariant_cuscuton_khronon_completion']['strictly_local_covariant_action']
        and s86_sw.get('split_weight_static_Psi_sp_equals_Phi_dyn_exact', False)
        and s86_sw.get('c_GW_sq_equals_c_EM_sq_everywhere', False)
        and s86_sw.get('curved_inhomogeneous_gauge_fixed_det_omega_degree') == 2)
    s87 = read('step_87_coupled_horizon_and_secular_pinning.json')
    checks['step87_coupled_horizon_and_secular_diagnostics'] = bool(
        s87['status'] == 'PASS'
        and s87['coupled_3d_horizon_matching']['all_3D_slice_hamiltonian_residuals_below_1e8']
        and s87['coupled_3d_horizon_matching']['horizon_invariants_decay_to_zero']
        and bool(s87['secular_cancellation_diagnostics']['two_branch_landscape_ratios']))
    s70 = read('step_70_siren_invariant.json')
    rays = s70['raytrace_sweep_at_z0p1'] + s70['absorber_sweep']
    checks['reciprocal_optical_quadrature'] = (
        len(rays) == 7 and rays[2]['fixed_distance_delay'] > rays[1]['fixed_distance_delay'] > 0
        and all(abs(x['ln_1pz_traced']-x['ln_1pz_quadrature']) < 1e-10
                and abs(x['ln_1pz_traced']-x['arrival']-x['endpoint']) < 1e-10 for x in rays))
    checks['inspiral_endpoint_normalization'] = (s70['I_det_over_I_src'] == '1'
        and all(read('step_21_waveform_inference.json')['symbolic_verification'].values()))
    orbital = s70['bound_controls']
    def order(mode):
        return (orbital[mode+'_mu_H_0.002']['max_abs_departure'] /
                orbital[mode+'_mu_H_0.001']['max_abs_departure'])
    checks['bound_source_normalization_controls'] = (
        abs(order('physical')-4) < .01 and abs(order('coordinate')-2) < .1
        and s70['observational_closure']['LLR'] == 'OPEN')
    s90 = read('step_90_two_zone_secular_drift_closure.json')
    checks['step90_relative_excursion_static_diagnostic'] = bool(
        s90['status'] == 'PASS' and not s90['order_unity_lapse_driver_supported'])
    s88 = read('step_88_microscopic_disformal_eft_closure.json')
    s88_sf = s88['bounds_on_B0_for_B_of_u_grav']['strong_field_envelope_damping']
    s88_fh = s88.get('fluid_hyperbolicity_audit_B0_eq_1', {})
    checks['step88_microscopic_disformal_eft_closure'] = bool(
        s88['status'] == 'PASS'
        and s88['single_scale_eft_identification']['admissible_window_B0_at_Lambda_X'][1] > 0
        and s88['bounds_on_B0_for_B_of_u_grav']['IGM_cosmological_lapse_safety_for_B_of_u_grav']['lapse_safe_all_z']
        and s88_sf['u=5.0'] < s88_sf['u=3.0']
        and s88_sf['u=10.0'] <= s88_sf['u=5.0']
        and s88_fh.get('vacuum_solar_earth_ns_surface_strictly_hyperbolic', False)
        and s88_fh.get('ns_core_bulk_at_gsurf_strictly_hyperbolic_variational_exact', False)
        and s88_fh.get('ns_core_exceeds_unity_defining_ir_eft_boundary', False))
    s89 = read('step_89_relativistic_tov_binary_pulsar_closure.json')
    cov_thm = s89['symbolic_tolman_charge_theorem'].get('covariant_two_channel_stress_variation_theorem', {})
    s89_fh = s89['two_branch_interior_backreaction'].get('step_88_disformal_fluid_hyperbolicity_tov_audit', {})
    checks['step89_relativistic_tov_binary_pulsar_closure'] = bool(
        s89['status'] == 'PASS'
        and s89['symbolic_tolman_charge_theorem']['theorem_verified']
        and cov_thm.get('arbitrary_boost_and_eos_verified', False)
        and cov_thm.get('dS_m_du_grav_sigma1_equals_minus_beta_A_m_Tolman', False)
        and cov_thm.get('two_channel_sum_recovers_conformal_trace_beta_A_T_mu_mu', False)
        and s89['unified_two_branch_sigma1_binary_pulsar_closure']['all_four_binary_pulsars_pass_both_branches']
        and s89['unified_two_branch_sigma1_binary_pulsar_closure']['j0337_triple_pulsar_sep']['passes']
        and s89['full_def_strong_field_closure_established_spherical_tov']
        and s89_fh.get('B_eff_eq_0_canonical_sigma1_sector', {}).get('strictly_hyperbolic_all_r', False)
        and s89_fh.get('core_bulk_r_ge_0p0013_strictly_hyperbolic_variational_exact', False)
        and s89_fh.get('ir_B0_eq_1_hyperbolicity_boundary_identified', False))
    appendix_e_html = (ROOT / 'site/components/20_appendix_e.html').read_text()
    cited_artifacts = sorted(set(re.findall(r'results/[a-zA-Z0-9_]+\.json', appendix_e_html)))
    checks['appendix_e_local_artifacts_present'] = bool(
        cited_artifacts and all((ROOT / rel).exists() for rel in cited_artifacts))
    paths = list((ROOT/'scripts/steps').glob('step_21_*.py')) + [
        ROOT/'scripts/steps'/f for f in (
            'step_21_waveform_inference.py', 'step_70_siren_invariant.py',
            'step_20_landscape_existence.py',
            'step_24_compact_body_charges.py', 'step_69_dipole_transmission.py',
            'step_53b_compact_body_unified.py',
            'step_79_inhomogeneous_eigenmodes.py', 'step_80_shared_lapse_action_derivation.py',
            'step_81_action_contract_audit.py', 'step_82_stability_lower_bound.py',
            'step_85_ambient_clock_transfer.py', 'step_86_unified_lensing_and_local_covariant_closure.py',
            'step_87_coupled_horizon_and_secular_pinning.py', 'step_88_microscopic_disformal_eft_closure.py',
            'step_89_relativistic_tov_binary_pulsar_closure.py', 'step_90_two_zone_secular_drift_closure.py', Path(__file__).name)]
    paths += [ROOT/'results'/name for name in (
        'step_21_waveform_inference.json', 'step_70_siren_invariant.json',
        'step_21_lapse_solvability.json', 'step_21_congruence_preservation.json',
        'step_24_compact_body_charge_closure.json', 'step_69_dipole_transmission.json',
        'step_53b_unified_compact_bodies.json',
        'step_79_inhomogeneous_eigenmodes.json', 'step_80_shared_lapse_action_derivation.json',
        'step_81_action_contract_audit.json', 'step_82_stability_lower_bound.json',
        'step_85_ambient_clock_transfer.json', 'step_86_unified_lensing_and_local_covariant_closure.json',
        'step_87_coupled_horizon_and_secular_pinning.json', 'step_88_microscopic_disformal_eft_closure.json',
        'step_89_relativistic_tov_binary_pulsar_closure.json', 'step_90_two_zone_secular_drift_closure.json')]
    result = {
        'scope': __doc__, 'checks': checks,
        'hamiltonian_max_residuals': background_residuals,
        'status': 'PASS' if all(checks.values()) else 'FAIL',
        'provenance': {str(p.relative_to(ROOT)): hashlib.sha256(p.read_bytes()).hexdigest() for p in paths},
        'limitations': [
            'Lowest-mode checks do not certify convergence of every higher eigenmode.',
            'Positive finite-grid bounds do not establish a full continuum coupled theory.',
            'CMC initial lapse consistency does not establish eternal zero expansion.',
            'Shared-action observational transfer and absolute loop normalization retain their stated conditional scope.',
            'R15 validates outgoing, scale-separated, and static fixed-structure controls, while R23 (step_89) closes spherical relativistic TOV fixed-N_b DEF compact-body sensitivities on the unified sigma=1 metric; full 3+1 multi-centre dynamical error bounds remain future work.',
            'The pulsar alpha_1 shell-shear value is a weak-field control evaluated at the pulsar orbit, not a derived strong-field hat-alpha_1 coefficient.'],
    }
    (ROOT/'results/step_83_consistency_validation.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    if not all(checks.values()):
        raise RuntimeError('Failed checks: '+', '.join(k for k,v in checks.items() if not v))
    print(json.dumps(result, indent=2))


if __name__ == '__main__':
    validate()
