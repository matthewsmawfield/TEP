# TEP Analysis and Verification Pipeline Scripts

This directory contains the reproducible computational and symbolic verification pipeline for Paper 0 (*The Temporal Equivalence Principle: Dynamic Time, Two-Metric Geometry, and the Foundations of Emergent Light Speed*).

## Pinned Environment and Dependencies

All numerical and symbolic verification steps are validated on **Python 3.12.16** with pinned runtime dependencies declared in the repository-root `requirements.txt` (and test/PDF build tools in `requirements-dev.txt`):

| Package | Pinned Version | Role |
|---|---|---|
| `numpy` | `2.4.4` | Array numerics, FFT/sparse linear algebra, finite-volume grids |
| `scipy` | `1.18.1` | BVP/ODE solvers, sparse eigensolvers (`eigsh`), root finding, quadrature |
| `sympy` | `1.14.0` | Symbolic ADM/DHOST action variation, waveform inference, contract audits |
| `mpmath` | `1.3.0` | High-precision special-function evaluation |
| `PyYAML` | `6.0.3` | Structured metadata and configuration parsing |

Install the pinned runtime environment from the repository root:

```bash
pip install -r requirements.txt
```

To also run the automated regression suite (`pytest`) and publication PDF build (`generate_site_pdf.py`), install the development lockfile:

```bash
pip install -r requirements-dev.txt
```

## Canonical Execution Order and Master Orchestrator

All active pipeline steps are registered in dependency order in `scripts/run_pipeline.py`. Every step writes its reproducible JSON artifact to the repository-root `results/` directory.

### Non-Destructive Validation and Regression Verification

To inspect the complete ordered manifest, verify the pinned environment, confirm that every Appendix E record artifact (`R1`–`R24`) is present and valid, and run the automated consistency and unit-test checks without overwriting heavy PDE solves:

```bash
# Print the canonical dependency-ordered step manifest
python3 scripts/run_pipeline.py --list

# Non-destructive environment, manifest, path, and artifact validation
python3 scripts/run_pipeline.py --validate

# Re-execute Step 83 live consistency checks and SHA-256 provenance verification
python3 scripts/run_pipeline.py --validate --run-step83

# Run the automated physics and reproducibility regression suite
pytest
```

### Re-Executing Pipeline Stages or Specific Steps

The full computational pipeline is organized into five dependency-ordered stages (note that Stage 2/4 3D elliptic and eigenmode solvers such as `step_20`, `step_51`, `step_75`, and `step_79` are computationally intensive):

1. **Stage 1 (Foundational profiles, transport geometry, and screening scalings):** `step_01`–`step_03`, `step_06`–`step_19`.
2. **Stage 2 (Inhomogeneous constraints, ADM lapse, weak-field ledger, and compact-body charges):** `step_20`, `step_21_congruence_preservation`, `step_21_lapse_solvability`, `step_21_waveform_inference`, `step_24`, `step_26`–`step_32`, `step_51`.
3. **Stage 3 (Two-branch master sector, unified radial profiles, PPN, embedded/two-centre PDEs, and GNSS covariance):** `step_52`, `step_53` (`--operator two_branch` and `--operator baseline`), `step_54`, `step_56`, `step_56b`, `step_57`–`step_59`, `step_04`, `step_61`–`step_68`.
4. **Stage 4 (Pulsar dipole/SEP controls and static flux-response evaluation, standard-siren and SN Ia bounds, 3D pairs, ambient susceptibility, shared-lapse ADM action, channel projectors, coupled eigenmode stability, and unified closures):** `step_69`, `step_53b`, `step_70`–`step_75`, `step_76` (`--operator two_branch` and `--operator baseline`), `step_78`–`step_80`, `step_05`, `step_81`–`step_82`, `step_85`–`step_90`.
5. **Stage 5 (End-to-end numerical, symbolic, and SHA-256 provenance validation):** `step_83`, `step_99_sympy_core_audit`.

Run individual stages, specific steps, or the full chain via the master orchestrator:

```bash
# Re-run selected steps in canonical order (e.g., R15 controls, static response, and validation)
python3 scripts/run_pipeline.py --steps step_24 step_69 step_53b step_83

# Re-run a single stage (1, 2, 3, 4, or 5/validation)
python3 scripts/run_pipeline.py --phase validation

# Re-run all stages from scratch in canonical execution order
python3 scripts/run_pipeline.py --phase all
```

## Top-Level Utilities

- `run_pipeline.py` — Master pipeline orchestrator and non-destructive validator enforcing the pinned environment, canonical execution order, and Appendix E artifact contract.
- `generate_site_pdf.py` — Renders the built HTML manuscript (`site/dist/index.html`) into the publication PDF (`A0-TEP-v0.20-Jakarta.pdf`) with embedded XMP/DOI metadata.
- `utils/` — PDF rendering, compression, and post-processing utilities (`html_to_pdf.py`, `process_pdf.py`, `compress_pdf.py`).

## Shared Pipeline Modules (`steps/`)

- `tep_model.py` — Shared radial boundary-value solver, physical constants, and master-potential definitions used across the canonical potential and compact-body steps.
- `legacy_screening.py` — Normalized-field comparison routines (three-potential comparison, three-zone PREM profile, stellar-population scan, and nested hierarchy) called by `step_01_radial_ode.py`.

## Full Step Registry (`steps/`)

All step scripts write their reproducible JSON artifacts to `results/` at the repository root.

### 1. Radial Profiles, Projectors, and Foundational Formalization (`step_01`–`step_19`)

- `step_01_radial_ode.py` — Radial scalar-field boundary-value solver across Earth, Sun, neutron-star, black-hole, and galactic scales, evaluating the screened-source PPN slip $\gamma_{\rm PPN}-1$ against the Cassini bound. Outputs `results/step_01_radial_ode.json`.
- `step_02_earth_topology_closure.py` — Cross-scale Earth PREM boundary-value evaluation of the mantle Compton wavelength and maximum scalar-gradient radius across quartic coupling branches. Outputs `results/step_02_earth_topology_closure.json`.
- `step_03_rho_T_derivation.py` — Derivation of the universal dimensionless ratio $\lambda_c / R_T \approx 4.07$ and self-consistency analysis of the topological saturation density $\rho_T \simeq 20\text{ g cm}^{-3}$. Outputs `results/step_03_rho_t_derivation.json`.
- `step_04_gamma_derivation.py` — Linearized scalar fluctuation Green's function derivation of the terrestrial GNSS geometric projector $\Gamma_{\rm GNSS}$, two-point covariance $1/e$ correlation scale ($\approx 4{,}003\text{–}4{,}012\text{ km}$ canonical; $\approx 5{,}230\text{ km}$ unattenuated and $\approx 3{,}504\text{ km}$ ITRF datum-filtered on the two-branch kinetic Earth background), and ITRF datum-filtered quadrupole reconciliation. Outputs `results/step_04_gamma_derivation.json`.
- `step_05_gamma_all_channels.py` — Derivation of the dimensionless channel projectors $\Gamma_X$ across all seven canonical channels: GNSS, Cepheid ($+P^2$ envelope carrier), millisecond-pulsar ($+\Gamma_{\rm TEP}=\Gamma_N/2$ density scaling), wide-binary ($\Gamma_{\rm WB}=4\sqrt{2}/k$), galactic, Lunar Laser Ranging (LLR), and unstretched-space gravitational lensing ($\Gamma_{\rm lens}=1/2$). Outputs `results/step_05_gamma_all_channels.json`.
- `step_06_strong_field_hyperbolicity.py` — Strong-hyperbolicity analysis of the conformal and disformal subsystems, establishing the positivity conditions $Z_t > 0$ and $Z_s > 0$ and the GW170817 propagation-cone bound. Outputs `results/step_06_strong_field_hyperbolicity.json`.
- `step_07_quantum_formalization.py` — Formalization of the quantum-mechanical tangent limit from the proper-time postulate, separating established kinematic results (Schrödinger/Dirac evolution, unitarity, universal clock scaling) from candidate dynamical extensions. Outputs `results/step_07_quantum_formalization.json`.
- `step_08_empirical_tensions.py` — Quantitative evaluation of cross-corpus empirical diagnostics (MGEX correlation length and annual-direction projection degeneracy, JWST Bayesian model comparison spaces, and LLR/flyby residual structure). Outputs `results/step_08_empirical_tensions.json`.
- `step_09_transport_geometry.py` — Symbolic verification of the conformal–disformal ADM decomposition, synchronization connection $\theta = dt + \tilde\sigma_i dx^i$, horizontal curvature, and temporal-horizon geodesic regularity conditions ($0 < p \le 1/2$). Outputs `results/step_09_transport_geometry.json`.
- `step_10_cassini_quartic.py` — Single-body quartic potential wide-binary evaluation at $2{,}646\text{ AU}$, demonstrating that potential-only screening cannot simultaneously satisfy Cassini and wide-binary recovery without kinetic derivative screening. Outputs `results/step_10_wb_quartic.json`.
- `step_11_derivative_screening.py` — Analytical scaling derivation of noncanonical derivative screening $P_{,X}(\xi)$, connecting Solar-System suppression ($\mathcal{S}_\Sigma < 10^{-5}$) with wide-binary and galactic recovery. Outputs `results/step_11_derivative_screening.json`.
- `step_12_cosmology_solution.py` — Closed static Einstein-frame background benchmark and matter-frame conformal curvature identity verification (Section 8). Outputs `results/step_12_cosmology_solution.json`.
- `step_13_disformal_closure.py` — Single-action admissibility evaluation for the disformal metric completion $B(u)$, demonstrating the $Q \to -1$ signature obstruction on the negative-$B$ branch. Outputs `results/step_13_disformal_closure.json`.
- `step_14_horizon_balance.py` — Depth-stratified integration of the $A^{-1}$-weighted drift and infall balance across composite temporal-well profiles approaching the horizon ($A \to 0$). Outputs `results/step_14_horizon_balance.json`.
- `step_15_holonomy_amplitude.py` — Synchronization-holonomy loop integration around terrestrial–MEO satellite triangles with exact-connection and orientation controls (Section 6, Appendix E R6). Outputs `results/step_15_holonomy_amplitude.json`.
- `step_16_interior_roll.py` — Interior rolling-floor consistency solution on a Painlevé–Gullstrand background for deep temporal wells ($A \to 0$, Appendix E R3). Outputs `results/step_16_interior_roll.json`.
- `step_17_inhomogeneous_closure.py` — Algebraic closure of the Lichnerowicz Hamiltonian constraint for the master potential family on a non-expanding spatial slice. Outputs `results/step_17_inhomogeneous_closure.json`.
- `step_18_landscape_accommodation.py` — Radial Lichnerowicz boundary-value solution demonstrating spatial-curvature quarantine inside high-density temporal wells with an asymptotically flat exterior. Outputs `results/step_18_landscape_accommodation.json`.
- `step_19_operator_evaluation.py` — Evaluation of the nested two-body kinetic screening operator $\mathcal{R} = \mathcal{S}_\Sigma(X_{\rm env})^2\,y(s)$ across Cassini, Saturn, LLR, Gravity Probe B, and wide-binary benchmarks (Appendix E R2). Outputs `results/step_19_operator_evaluation.json`.

### 2. Inhomogeneous Landscape, ADM Lapse, Compact-Body Charges, and Two-Body Operators (`step_20`–`step_51`)

- `step_20_landscape_existence.py` — Three-dimensional periodic-cell Lichnerowicz Hamiltonian constraint solver using direct bordered Newton steps on small grids and projected FFT-preconditioned GMRES Newton iterations on $N \ge 32$ grids, together with the matter-frame conformal curvature ledger (Appendix E R8). Outputs `results/step_20_landscape_existence.json`.
- `step_21_congruence_preservation.py` — Maximal-slicing diagnostic on the inhomogeneous periodic landscape, demonstrating that exact static maximal closure ($\partial_t K = 0$) on the canonical scalar branch requires inadmissible negative kinetic density ($\Pi_*^2 < 0$). Outputs `results/step_21_congruence_preservation.json`.
- `step_21_lapse_solvability.py` — Constructive constant-mean-curvature (CMC) initial-slice lapse solver $(-D_h^2 + q)N = C$ with $\Pi = 0$ and unmodified source $q > 0$, proving existence and positivity ($N > 0$) on $16^3$ and $48^3$ grids alongside the canonical static shift obstruction (Appendix E R13). Outputs `results/step_21_lapse_solvability.json`.
- `step_21_waveform_inference.py` — Symbolic four-stage derivation of gravitational-wave emission, static-space WKB transport, interferometer readout, and detector-frame chirp-mass and luminosity-distance inference ($\Xi(z) = d_L^{\rm GW}/d_L^{\rm EM} = 1/(1+z)$, Appendix E R10). Outputs `results/step_21_waveform_inference.json`.
- `step_24_compact_body_charges.py` — Exact static radial BVP solver extracting neutron-star and white-dwarf effective scalar charges ($|S_{\rm NS} - S_{\rm WD}|$ both asymptotically and at physical orbital separation $a_{\rm orb}$) and charge-only strong-field preferred-frame polarization $|\hat\alpha_1|$ across $\lambda_{\rm ref}$ and operative $\lambda_{\rm Cassini}$ branches for PSR J1738+0333 (Appendix E R15). Outputs `results/step_24_compact_body_charge_closure.json`.
- `step_26_weak_field_lapse_ledger.py` — Canonical weak-field normalization ledger deriving $\delta\phi/M_{\rm Pl} = 2\beta_A\Phi_N/c^2$, the unscreened matter lapse $\tilde N/\tilde N_\infty = \exp[(1+2\beta_A^2)\Phi_N/c^2]$, $G_{\rm eff}/G = 3$ at $\beta_A = -1$, and screened GR recovery as $\mathcal{S}_\Sigma \to 0$ (Appendix E R9). Outputs `results/step_26_weak_field_lapse_ledger.json`.
- `step_27_master_action_screening_closure.py` — Action-level derivation of the kinetic screening factor $\mathcal{S}_\Sigma(\xi) = P_{,X}^{-1}$ and spherical flux profile $y(s)$ from $P(X,\phi)$ (Appendix E R11). Outputs `results/step_27_master_action_screening_closure.json`.
- `step_28_momentum_shear_sector.py` — Coupled momentum and Hamiltonian constraint solver for the nonvanishing extrinsic shear sector ($A_{ij} \neq 0$) on the inhomogeneous periodic landscape, verifying positivity and linearized uniqueness (Appendix E R13). Outputs `results/step_28_momentum_shear.json`.
- `step_30_nested_two_body_operator.py` — Bi-directional nested two-body screening operator $\mathcal{R} = q_1 q_2\,y(s)$ with exact flux-conserving transition profile ($s^{4/3}$ interior scaling) across Solar-System and wide-binary systems. Outputs `results/step_30_nested_two_body_operator.json`.
- `step_32_embedded_propagator.py` — Axisymmetric finite-volume Newton solver for the nonlinear elliptic PDE $\nabla\cdot[P_{,X}\nabla\phi] = \rho$ of a point mass embedded in a uniform Galactic background gradient, quantifying external-field suppression and transition-scale compression. Outputs `results/step_32_embedded_propagator.json`.
- `step_51_onshell_landscape_evolution.py` — Constrained time evolution of on-shell inhomogeneous initial data under the canonical scalar equation of motion and re-solved Hamiltonian/lapse constraints (Appendix E R14). Outputs `results/step_51_onshell_landscape_evolution.json`.

### 3. Two-Branch Master Sector, Unified Profiles, Stability, and Action Closures (`step_52`–`step_90`)

- `step_52_admissibility_margin.py` — Pointwise disformal admissibility ledger evaluating Lorentzian signature ($1 + D > 0$), fluid hyperbolicity ($Z_t, Z_s > 0$), and propagation causality across realized astrophysical profiles and cosmological drift epochs. Outputs `results/step_52_admissibility_margin.json`.
- `step_53_unified_profile.py` — Conservative radial finite-volume Newton solver for the unified kinetic and quartic boundary-value problem $\frac{1}{r^2}\frac{d}{dr}[r^2 P_{,X}(u')u'] = V_{{\rm eff},u}$ across stratified bodies (`--operator {two_branch,baseline}`). Outputs `results/step_53_unified_profile_two_branch.json` and `results/step_53_unified_profile_baseline.json`.
- `step_54_master_sector_admissibility.py` — Master-sector admissibility evaluation across candidate functional forms for $\{P(X,\phi), V(\phi), B(\phi)\}$, proving uniqueness of the $p = 1/2$ flat-tail exponent, deriving $k = 4\sqrt{2}\,g_t/a_0 \simeq 16.03$ with zero free parameters, and selecting the two-branch kinetic operator $P_{,X}(\xi) = k\sqrt{\xi} + 2\xi$ and master potential family. Outputs `results/step_54_master_sector_admissibility.json`.
- `step_56_embedded_two_branch.py` — Axisymmetric finite-volume nonlinear elliptic solver for a gravitational source embedded in an ambient scalar gradient under the two-branch kinetic operator $P_{,X}(\xi) = k\sqrt{\xi} + 2\xi$. Outputs `results/step_56_embedded_two_branch.json`.
- `step_56b_wb_operator_closure.py` — Wide-binary operator closure verifying the embedded two-branch mutual-force normalization and transition-scale compression against Gaia DR3 kinematics (Appendix E R11). Outputs `results/step_56b_wb_operator_closure.json`.
- `step_57_ppn_two_branch.py` — Solar-System PPN evaluation under the two-branch kinetic operator, locating the solar branch crossover at $r_c \simeq 78\text{ AU}$ and verifying that Cassini conjunction ($1.6\,R_\odot$) passes by a margin of $270\times\text{–}530\times$. Outputs `results/step_57_ppn_two_branch.json`.
- `step_58_well_family.py` — Fixed-charge uniform-sphere compaction sweep over eight decades in radius, establishing the double-logarithmic central field scaling $u_c(R) \propto \ln\ln(1/R)$ and strictly positive asymptotic lapse $N_{\rm min} = e^{-u_c} > 0$ at all finite radii. Outputs `results/step_58_well_family.json`.
- `step_59_two_center.py` — Interacting axisymmetric two-centre finite-volume solver under the two-branch flux law, extracting mutual two-body forces via stress-tensor surface integrals and direct matter-density integration. Outputs `results/step_59_two_center.json`.
- `step_61_stability_certificate.py` — Elliptic and hyperbolic stability certificate across $\xi \in [10^{-12}, 10^6]$ (static branch) and out to $z = 100$ (timelike cosmological branch), verifying $P_{,X} > 0$, $Z_\parallel > 0$, $Z_\perp > 0$, and subluminal sound speed $c_s^2 \in [1/3, 1/2]$. Outputs `results/step_61_stability_certificate.json`.
- `step_62_growth_fsigma8.py` — Quasi-static linear structure growth ODE integration under $G_{\rm eff}(z) = G[1 + 2\beta_A^2/P_{,X}(\xi_{\rm cosmo}(z))]$ confronted with BOSS/eBOSS $f\sigma_8$ and DES/KiDS $S_8$ measurements. Outputs `results/step_62_growth_fsigma8.json`.
- `step_64_ambient_junction.py` — Piecewise $C^1$ cosmological ambient drift construction matching the late-time conformal clock history onto an asymptotically regular temporal-horizon power-law tail $A_{\rm clock}(\eta) = C_{\rm tail}\,\eta^{-p}$ ($0 < p \le 1/2$, bounding the junction epoch to $z_j \le 0.687$). Outputs `results/step_64_ambient_junction.json`.
- `step_65_acoustic_junction.py` — Deep-ambient well-nesting analysis demonstrating exponential source starvation $u_{\rm loc} \simeq u_{\rm loc}(0)\,e^{-0.45\,u_{\rm amb}}$ and relational invariance of the sound horizon $r_s$ across the ambient junction. Outputs `results/step_65_acoustic_junction.json`.
- `step_67_inmedium_constraint_slice.py` — In-medium scalar propagator and planar $k$-branch density-response derivation $u_{\rm amb}(\rho) = \sqrt{4\sqrt{2}\pi G\rho L/(k g_t)} \propto \rho^{1/2}$ ($L = 837\text{ pc}$), predicting the vertical wide-binary screening strata across the Galactic disk within $10.1\%$. Outputs `results/step_67_inmedium_constraint_slice.json`.
- `step_68_gw_ambient_baseline.py` — Multimessenger GW170817 cone-split and transit-wall lapse-margin evaluation under the piecewise $C^1$ ambient drift junction. Outputs `results/step_68_gw_ambient_baseline.json`.
- `step_69_dipole_transmission.py` — Action-derived $\ell = 1$ radial wave-transmission solver on the anisotropic pair-shell background ($Z_\parallel = 1 + 6u$, $Z_\perp = 1 + 2u$) and the selected two-branch kinetic background, evaluating binary-pulsar dipole radiation constraints across PSR J1738+0333, J0348+0432, J0737$-$3039, J0437$-$4715, exact two-branch nested $y^3$ SEP screening on PSR J0337+1715, and the explicitly weak-field pulsar preferred-frame shell-shear control (Appendix E R15). Outputs `results/step_69_dipole_transmission.json`.
- `step_53b_compact_body_unified.py` — Unified two-branch kinetic+potential NS/WD solve for PSR J1738+0333. Computes the selected action's static, fixed-structure **stellar-surface Gauss-flux derivative** $d\ln Q(R_A)/du_{\rm loc}$ from the linearized discrete flux balance on both $\lambda$ branches, with matter/potential decomposition and a uniform-field-shift cross-check; the former field-tracking average is diagnostic-only. A mandatory 3,000–40,000-node grid family supplies the conservative scan maximum (formal static-channel proxy margins $9.17\times10^5$ on $\lambda_{\rm ref}$ and $54.7$ on $\lambda_{\rm Cassini}$), not a rigorous continuum bound. The surface output avoids double-counting Step 69's exterior shell. Full relativistic DEF equilibrium sensitivities, time-dependent sourcing, and a multi-centre error bound remain explicitly open (Appendix E R15). Outputs `results/step_53b_unified_compact_bodies.json`.
- `step_70_siren_invariant.py` — Symbolic and numerical verification of the dimensionless inspiral invariant $I = G_{\rm loc}\mathcal{M}_c f / c^3$, continuous radial LLR drift bounds, and unstretched-space Hubble redshift integration (Appendix E R16, R17). Outputs `results/step_70_siren_invariant.json`.
- `step_71_intrinsic_mass_drift.py` — Population-level backreaction analysis of epoch-dependent local gravitational coupling $G_{\rm loc}(z)$ on detector-frame binary-black-hole chirp-mass scaling $\mathcal{M}_{\rm det} \propto (1+z)^{3\epsilon - 1}$ (Appendix E R16). Outputs `results/step_71_intrinsic_mass_drift.json`.
- `step_72_mutual_screening_topology.py` — Unequal two-centre ($1:81$ mass ratio) finite-volume screening topology and kinetic-current curl diagnostic under the two-branch operator. Outputs `results/step_72_mutual_screening_topology.json`.
- `step_73_sn_luminosity_bound.py` — Cross-sector Chandrasekhar luminosity-drift constraint $\Delta m(z) = -7.5\epsilon\log_{10}(1+z)$ bounding interior host-galaxy tracking $\epsilon$ from Type Ia supernova residuals (Appendix E R16). Outputs `results/step_73_sn_luminosity_bound.json`.
- `step_74_fs8_inwell_convolution.py` — Cosmological linear growth evolution convolved with the Press–Schechter collapsed halo fraction (within which $G_{\rm eff} \to G$), reducing the 7-point $f\sigma_8 + S_8$ $\chi^2$ to $26.8\text{–}27.0$. Outputs `results/step_74_fs8_inwell_convolution.json`.
- `step_75_offaxis_pair_3d.py` — Three-dimensional Cartesian ($64^3$) Newton solver for an off-axis binary pair inclined at $\theta \in \{0^\circ, 30^\circ, 45^\circ, 60^\circ, 90^\circ\}$ to the external Galactic scalar gradient. Outputs `results/step_75_offaxis_pair_3d.json`.
- `step_76_ambient_transmission.py` — Static outer-boundary Dirichlet susceptibility and finite-excursion secant solver on the unified radial profiles for the Moon, Earth, Sun, and Cepheid envelopes across both kinetic operators (Appendix E R17). Outputs `results/step_76_ambient_transmission_two_branch.json` and `results/step_76_ambient_transmission.json`.
- `step_78_landscape_transport.py` — Sector-resolved constrained evolution of a nested periodic landscape comparing canonical, unit-term baseline, and two-branch kinetic operators. Outputs `results/step_78_landscape_transport.json`.
- `step_79_inhomogeneous_eigenmodes.py` — Linear fluctuation spectrum and stability solver on the inhomogeneous periodic landscape across the reduced Euclidean scalar operator, the metric-weighted ($\sqrt{h} = \psi_0^6$) nonlinear scalar operator, the Lichnerowicz-constraint-reduced coupled Einstein–scalar operator ($N = 24, 32$), and the twisted-boundary Hermitian Bloch operator (Appendix E R18). Outputs `results/step_79_inhomogeneous_eigenmodes.json`.
- `step_80_shared_lapse_action_derivation.py` — Symbolic derivation of the unified matter metric $\tilde g_{\mu\nu}$, the spatially covariant preferred-foliation ADM/DHOST gravitational action on static space, the shared GW/EM principal wave operator $\Box_{\rm TEP}$ ($c_{\rm GW} = c_\gamma$, zero WKB Hubble friction), and reverse-cumulative ray-integrated Cassini Shapiro and Doppler PPN observables (Appendix E R19). Outputs `results/step_80_shared_lapse_action_derivation.json`.
- `step_81_action_contract_audit.py` — Symbolic verification of local $P(X)$ principal perturbation coefficients and static constant-$M_{\rm Pl}$ tensor normalization alongside coarse-grained acoustic-shell parameters (Appendix E R19). Outputs `results/step_81_action_contract_audit.json`.
- `step_82_stability_lower_bound.py` — Conservative discrete Poincaré and Schur-complement lower-bound calculator for the Lichnerowicz-coupled fluctuation operator at $N = 24, 32,$ and $40$ (Appendix E R18). Outputs `results/step_82_stability_lower_bound.json`.
- `step_85_ambient_clock_transfer.py` — Radial two-branch wave transmission on the Earth background across $1\text{ nHz}$–$10\,\mu\text{Hz}$ (Appendix E R17). Outputs `results/step_85_ambient_clock_transfer.json`.
- `step_86_unified_lensing_and_local_covariant_closure.py` — Unified $\sigma=1$ reciprocal light-cone lensing closure, shared $S_{\rm TT}^{(2)}/S_{\rm EM}^{(2)}$ wave operator, PPN/preferred-frame invariants, and strictly local covariant temporal-foliation completion (Appendix E R20). Outputs `results/step_86_unified_lensing_and_local_covariant_closure.json`.
- `step_87_coupled_horizon_and_secular_pinning.py` — Coupled 3D Lichnerowicz horizon-branch matching ($u_{\rm bar}=0\to 22$) and coherent-tracking secular diagnostics (Appendix E R21). Outputs `results/step_87_coupled_horizon_and_secular_pinning.json`.
- `step_88_microscopic_disformal_eft_closure.py` — Single-scale kinetically dressed microscopic disformal EFT closure anchored to $\Lambda_T \simeq 1.91\text{ meV}$, Cassini/GW170817 bounds (including bare $P_{,X}$ comparator), and Earth–MEO triangle holonomy benchmarks (Appendix E R22). Outputs `results/step_88_microscopic_disformal_eft_closure.json`.
- `step_89_relativistic_tov_binary_pulsar_closure.py` — Symbolic and numerical relativistic TOV Tolman–Komar scalar-charge equivalence theorem at $\sigma=+1$, two-branch interior backreaction, Step 88 disformal metric compatibility check, and four-pulsar plus triple-pulsar SEP closure (Appendix E R23). Outputs `results/step_89_relativistic_tov_binary_pulsar_closure.json`.
- `step_90_two_zone_secular_drift_closure.py` — Static spherical Earth relative-excursion quartic control at the Galactic offset $u_{\rm amb} = 2.8\times 10^{-7}$ (Appendix E R24). Outputs `results/step_90_two_zone_secular_drift_closure.json`.
- `step_83_consistency_validation.py` and `step_99_sympy_core_audit.py` — End-to-end automated validation suite verifying Hamiltonian residuals, CMC initial-slice lapse positivity, coupled eigenpair residuals, Bloch operator bounds, discrete stability bounds, ray-integrated Cassini PPN margins, R15 outgoing/scale-separated controls and static grid-envelope scope, preferred-frame control arithmetic, first-principles SymPy symbolic contracts, Appendix E artifact presence, and SHA-256 artifact provenance (Appendix E R19). Outputs `results/step_83_consistency_validation.json` and `results/step_99_sympy_core_audit.json`.

### 4. Optional and Legacy Diagnostics (Not Cited in Appendix E)

- `step_23_binary_pulsar_dipole.py` — Early order-of-magnitude dipole scaling diagnostic for PSR J1738+0333; superseded by the solved compact-body charge BVP (`step_24_compact_body_charges.py`) and the full outgoing $\ell = 1$ wave-transmission solver (`step_69_dipole_transmission.py`). Outputs `results/step_23_binary_pulsar_dipole.json` if invoked directly.
- `step_25_macroscopic_shear_bvp.py` — Early phenomenological amplitude-screening BVP diagnostic; superseded by the action-derived two-branch kinetic operator selection (`step_54_master_sector_admissibility.py`) and Solar-System PPN closure (`step_57_ppn_two_branch.py`). Outputs `results/step_25_macroscopic_shear_bvp.json` if invoked directly.
