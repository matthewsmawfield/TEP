#!/usr/bin/env python3
"""Master pipeline orchestrator and non-destructive validator for Paper 0 (TEP).

Usage:
    python3 scripts/run_pipeline.py --validate
    python3 scripts/run_pipeline.py --list
    python3 scripts/run_pipeline.py --phase validation
    python3 scripts/run_pipeline.py --steps step_24 step_69 step_83
    python3 scripts/run_pipeline.py --phase all
"""

from __future__ import annotations

import argparse
import json
import py_compile
import re
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
STEPS_DIR = ROOT / "scripts" / "steps"
RESULTS_DIR = ROOT / "results"
APPENDIX_E_PATH = ROOT / "site" / "components" / "20_appendix_e.html"
REQUIREMENTS_PATH = ROOT / "requirements.txt"

# Canonical dependency-ordered execution manifest for all Paper 0 pipeline steps.
# Stages run sequentially; steps within later stages consume artifacts from earlier stages
# (e.g., step_05 reads step_80, step_52 reads step_13, step_69 reads step_24,
# step_76 reads step_53, step_82 reads step_79, step_83 validates all key artifacts).
PIPELINE_MANIFEST: list[dict[str, Any]] = [
    # Stage 1: Foundational radial profiles, transport geometry, and screening scalings
    {"id": "step_01", "stage": 1, "script": "step_01_radial_ode.py", "args": [], "outputs": ["results/step_01_radial_ode.json"], "records": ["R1"]},
    {"id": "step_02", "stage": 1, "script": "step_02_earth_topology_closure.py", "args": [], "outputs": ["results/step_02_earth_topology_closure.json"], "records": []},
    {"id": "step_03", "stage": 1, "script": "step_03_rho_T_derivation.py", "args": [], "outputs": ["results/step_03_rho_t_derivation.json"], "records": []},
    {"id": "step_06", "stage": 1, "script": "step_06_strong_field_hyperbolicity.py", "args": [], "outputs": ["results/step_06_strong_field_hyperbolicity.json"], "records": []},
    {"id": "step_07", "stage": 1, "script": "step_07_quantum_formalization.py", "args": [], "outputs": ["results/step_07_quantum_formalization.json"], "records": []},
    {"id": "step_08", "stage": 1, "script": "step_08_empirical_tensions.py", "args": [], "outputs": ["results/step_08_empirical_tensions.json"], "records": []},
    {"id": "step_09", "stage": 1, "script": "step_09_transport_geometry.py", "args": [], "outputs": ["results/step_09_transport_geometry.json"], "records": []},
    {"id": "step_10", "stage": 1, "script": "step_10_cassini_quartic.py", "args": [], "outputs": ["results/step_10_wb_quartic.json"], "records": []},
    {"id": "step_11", "stage": 1, "script": "step_11_derivative_screening.py", "args": [], "outputs": ["results/step_11_derivative_screening.json"], "records": []},
    {"id": "step_12", "stage": 1, "script": "step_12_cosmology_solution.py", "args": [], "outputs": ["results/step_12_cosmology_solution.json"], "records": ["R4"]},
    {"id": "step_13", "stage": 1, "script": "step_13_disformal_closure.py", "args": [], "outputs": ["results/step_13_disformal_closure.json"], "records": ["R5"]},
    {"id": "step_14", "stage": 1, "script": "step_14_horizon_balance.py", "args": [], "outputs": ["results/step_14_horizon_balance.json"], "records": []},
    {"id": "step_15", "stage": 1, "script": "step_15_holonomy_amplitude.py", "args": [], "outputs": ["results/step_15_holonomy_amplitude.json"], "records": ["R6"]},
    {"id": "step_16", "stage": 1, "script": "step_16_interior_roll.py", "args": [], "outputs": ["results/step_16_interior_roll.json"], "records": ["R3"]},
    {"id": "step_17", "stage": 1, "script": "step_17_inhomogeneous_closure.py", "args": [], "outputs": ["results/step_17_inhomogeneous_closure.json"], "records": []},
    {"id": "step_18", "stage": 1, "script": "step_18_landscape_accommodation.py", "args": [], "outputs": ["results/step_18_landscape_accommodation.json"], "records": []},
    {"id": "step_19", "stage": 1, "script": "step_19_operator_evaluation.py", "args": [], "outputs": ["results/step_19_operator_evaluation.json"], "records": ["R2"]},

    # Stage 2: Inhomogeneous landscape constraints, ADM lapse, weak-field & compact-body charges
    {"id": "step_20", "stage": 2, "script": "step_20_landscape_existence.py", "args": [], "outputs": ["results/step_20_landscape_existence.json"], "records": ["R8"]},
    {"id": "step_21a", "stage": 2, "script": "step_21_congruence_preservation.py", "args": [], "outputs": ["results/step_21_congruence_preservation.json"], "records": []},
    {"id": "step_21b", "stage": 2, "script": "step_21_lapse_solvability.py", "args": [], "outputs": ["results/step_21_lapse_solvability.json"], "records": ["R13"]},
    {"id": "step_21c", "stage": 2, "script": "step_21_waveform_inference.py", "args": [], "outputs": ["results/step_21_waveform_inference.json"], "records": ["R10"]},
    {"id": "step_24", "stage": 2, "script": "step_24_compact_body_charges.py", "args": [], "outputs": ["results/step_24_compact_body_charge_closure.json"], "records": ["R15"]},
    {"id": "step_26", "stage": 2, "script": "step_26_weak_field_lapse_ledger.py", "args": [], "outputs": ["results/step_26_weak_field_lapse_ledger.json"], "records": ["R9"]},
    {"id": "step_27", "stage": 2, "script": "step_27_master_action_screening_closure.py", "args": [], "outputs": ["results/step_27_master_action_screening_closure.json"], "records": ["R11"]},
    {"id": "step_28", "stage": 2, "script": "step_28_momentum_shear_sector.py", "args": [], "outputs": ["results/step_28_momentum_shear.json"], "records": ["R13"]},
    {"id": "step_30", "stage": 2, "script": "step_30_nested_two_body_operator.py", "args": [], "outputs": ["results/step_30_nested_two_body_operator.json"], "records": ["R2"]},
    {"id": "step_32", "stage": 2, "script": "step_32_embedded_propagator.py", "args": [], "outputs": ["results/step_32_embedded_propagator.json"], "records": []},
    {"id": "step_51", "stage": 2, "script": "step_51_onshell_landscape_evolution.py", "args": [], "outputs": ["results/step_51_onshell_landscape_evolution.json"], "records": ["R14"]},

    # Stage 3: Two-branch master sector, unified profiles, PPN, embedded/two-centre PDEs, and channel projectors
    {"id": "step_52", "stage": 3, "script": "step_52_admissibility_margin.py", "args": [], "outputs": ["results/step_52_admissibility_margin.json"], "records": []},
    {"id": "step_53_tb", "stage": 3, "script": "step_53_unified_profile.py", "args": ["--operator", "two_branch"], "outputs": ["results/step_53_unified_profile_two_branch.json"], "records": ["R11"]},
    {"id": "step_53_bl", "stage": 3, "script": "step_53_unified_profile.py", "args": ["--operator", "baseline"], "outputs": ["results/step_53_unified_profile_baseline.json"], "records": []},
    {"id": "step_54", "stage": 3, "script": "step_54_master_sector_admissibility.py", "args": [], "outputs": ["results/step_54_master_sector_admissibility.json"], "records": ["R11"]},
    {"id": "step_56", "stage": 3, "script": "step_56_embedded_two_branch.py", "args": [], "outputs": ["results/step_56_embedded_two_branch.json"], "records": ["R11"]},
    {"id": "step_56b", "stage": 3, "script": "step_56b_wb_operator_closure.py", "args": [], "outputs": ["results/step_56b_wb_operator_closure.json"], "records": ["R11"]},
    {"id": "step_57", "stage": 3, "script": "step_57_ppn_two_branch.py", "args": [], "outputs": ["results/step_57_ppn_two_branch.json"], "records": ["R19"]},
    {"id": "step_58", "stage": 3, "script": "step_58_well_family.py", "args": [], "outputs": ["results/step_58_well_family.json"], "records": ["R11"]},
    {"id": "step_59", "stage": 3, "script": "step_59_two_center.py", "args": [], "outputs": ["results/step_59_two_center.json"], "records": ["R11"]},
    {"id": "step_04", "stage": 3, "script": "step_04_gamma_derivation.py", "args": [], "outputs": ["results/step_04_gamma_derivation.json"], "records": ["R12"]},
    {"id": "step_61", "stage": 3, "script": "step_61_stability_certificate.py", "args": [], "outputs": ["results/step_61_stability_certificate.json"], "records": []},
    {"id": "step_62", "stage": 3, "script": "step_62_growth_fsigma8.py", "args": [], "outputs": ["results/step_62_growth_fsigma8.json"], "records": []},
    {"id": "step_64", "stage": 3, "script": "step_64_ambient_junction.py", "args": [], "outputs": ["results/step_64_ambient_junction.json"], "records": []},
    {"id": "step_65", "stage": 3, "script": "step_65_acoustic_junction.py", "args": [], "outputs": ["results/step_65_acoustic_junction.json"], "records": []},
    {"id": "step_67", "stage": 3, "script": "step_67_inmedium_constraint_slice.py", "args": [], "outputs": ["results/step_67_inmedium_constraint_slice.json"], "records": []},
    {"id": "step_68", "stage": 3, "script": "step_68_gw_ambient_baseline.py", "args": [], "outputs": ["results/step_68_gw_ambient_baseline.json"], "records": []},

    # Stage 4: Pulsar dipole/SEP closure, siren & SN bounds, 3D pairs, ambient susceptibility, ADM action, and stability spectra
    {"id": "step_69", "stage": 4, "script": "step_69_dipole_transmission.py", "args": [], "outputs": ["results/step_69_dipole_transmission.json"], "records": ["R15"]},
    {"id": "step_53b", "stage": 4, "script": "step_53b_compact_body_unified.py", "args": ["--write"], "outputs": ["results/step_53b_unified_compact_bodies.json"], "records": ["R15"]},
    {"id": "step_70", "stage": 4, "script": "step_70_siren_invariant.py", "args": [], "outputs": ["results/step_70_siren_invariant.json"], "records": ["R16", "R17"]},
    {"id": "step_71", "stage": 4, "script": "step_71_intrinsic_mass_drift.py", "args": [], "outputs": ["results/step_71_intrinsic_mass_drift.json"], "records": ["R16"]},
    {"id": "step_72", "stage": 4, "script": "step_72_mutual_screening_topology.py", "args": [], "outputs": ["results/step_72_mutual_screening_topology.json"], "records": []},
    {"id": "step_73", "stage": 4, "script": "step_73_sn_luminosity_bound.py", "args": [], "outputs": ["results/step_73_sn_luminosity_bound.json"], "records": ["R16"]},
    {"id": "step_74", "stage": 4, "script": "step_74_fs8_inwell_convolution.py", "args": [], "outputs": ["results/step_74_fs8_inwell_convolution.json"], "records": []},
    {"id": "step_75", "stage": 4, "script": "step_75_offaxis_pair_3d.py", "args": [], "outputs": ["results/step_75_offaxis_pair_3d.json"], "records": []},
    {"id": "step_76_tb", "stage": 4, "script": "step_76_ambient_transmission.py", "args": ["--operator", "two_branch"], "outputs": ["results/step_76_ambient_transmission_two_branch.json"], "records": ["R17"]},
    {"id": "step_76_bl", "stage": 4, "script": "step_76_ambient_transmission.py", "args": ["--operator", "baseline"], "outputs": ["results/step_76_ambient_transmission.json"], "records": []},
    {"id": "step_78", "stage": 4, "script": "step_78_landscape_transport.py", "args": [], "outputs": ["results/step_78_landscape_transport.json"], "records": ["R17"]},
    {"id": "step_79", "stage": 4, "script": "step_79_inhomogeneous_eigenmodes.py", "args": [], "outputs": ["results/step_79_inhomogeneous_eigenmodes.json"], "records": ["R18"]},
    {"id": "step_80", "stage": 4, "script": "step_80_shared_lapse_action_derivation.py", "args": [], "outputs": ["results/step_80_shared_lapse_action_derivation.json"], "records": ["R19"]},
    {"id": "step_05", "stage": 4, "script": "step_05_gamma_all_channels.py", "args": [], "outputs": ["results/step_05_gamma_all_channels.json"], "records": ["R12"]},
    {"id": "step_81", "stage": 4, "script": "step_81_action_contract_audit.py", "args": [], "outputs": ["results/step_81_action_contract_audit.json"], "records": ["R19"]},
    {"id": "step_82", "stage": 4, "script": "step_82_stability_lower_bound.py", "args": [], "outputs": ["results/step_82_stability_lower_bound.json"], "records": ["R18"]},
    {"id": "step_85", "stage": 4, "script": "step_85_ambient_clock_transfer.py", "args": [], "outputs": ["results/step_85_ambient_clock_transfer.json"], "records": ["R17"]},
    {"id": "step_86", "stage": 4, "script": "step_86_unified_lensing_and_local_covariant_closure.py", "args": [], "outputs": ["results/step_86_unified_lensing_and_local_covariant_closure.json"], "records": ["R20"]},
    {"id": "step_87", "stage": 4, "script": "step_87_coupled_horizon_and_secular_pinning.py", "args": [], "outputs": ["results/step_87_coupled_horizon_and_secular_pinning.json"], "records": ["R21"]},
    {"id": "step_88", "stage": 4, "script": "step_88_microscopic_disformal_eft_closure.py", "args": [], "outputs": ["results/step_88_microscopic_disformal_eft_closure.json"], "records": ["R22"]},
    {"id": "step_89", "stage": 4, "script": "step_89_relativistic_tov_binary_pulsar_closure.py", "args": [], "outputs": ["results/step_89_relativistic_tov_binary_pulsar_closure.json"], "records": ["R23"]},

    {"id": "step_90", "stage": 4, "script": "step_90_two_zone_secular_drift_closure.py", "args": [], "outputs": ["results/step_90_two_zone_secular_drift_closure.json"], "records": ["R24"]},
    {"id": "step_91", "stage": 4, "script": "step_91_bns_contact_saddle_and_adm_bracket.py", "args": [], "outputs": ["results/step_91_bns_contact_saddle_and_adm_bracket.json"], "records": ["R25"]},

    # Stage 5: End-to-end automated numerical and provenance validation
    {"id": "step_83", "stage": 5, "script": "step_83_consistency_validation.py", "args": [], "outputs": ["results/step_83_consistency_validation.json"], "records": ["R19"]},
    {"id": "step_99", "stage": 5, "script": "step_99_sympy_core_audit.py", "args": [], "outputs": ["results/step_99_sympy_core_audit.json"], "records": []},
]

# Optional and legacy diagnostic scripts retained for transparency (not cited in Appendix E;
# step_23/step_25 are superseded by step_24/step_69 and step_54/step_57).
LEGACY_DIAGNOSTICS: list[str] = [
    "step_23_binary_pulsar_dipole.py",
    "step_25_macroscopic_shear_bvp.py",
]


def parse_pinned_requirements() -> list[tuple[str, str]]:
    pinned: list[tuple[str, str]] = []
    for raw in REQUIREMENTS_PATH.read_text().splitlines():
        line = raw.strip()
        if not line or line.startswith("#") or line.startswith("-r"):
            continue
        if "==" in line:
            pkg, ver = line.split("==", 1)
            pinned.append((pkg.strip(), ver.strip()))
    return pinned


def validate_pipeline(run_step83: bool = False) -> dict[str, Any]:
    errors: list[str] = []
    warnings: list[str] = []

    if not REQUIREMENTS_PATH.exists():
        errors.append("Missing root requirements.txt")
        pinned: list[tuple[str, str]] = []
    else:
        pinned = parse_pinned_requirements()
        if not pinned:
            errors.append("requirements.txt contains no pinned package versions")

    # Verify installed runtime packages
    import importlib.metadata as im

    installed_versions: dict[str, str] = {}
    for pkg, expected_ver in pinned:
        try:
            ver = im.version(pkg)
            installed_versions[pkg] = ver
            if ver != expected_ver:
                warnings.append(f"Package {pkg} version {ver} differs from pinned {expected_ver}")
        except im.PackageNotFoundError:
            errors.append(f"Required package not installed: {pkg}=={expected_ver}")

    # Verify every step_*.py on disk is accounted for in manifest or legacy list
    manifest_scripts = {entry["script"] for entry in PIPELINE_MANIFEST}
    disk_scripts = {p.name for p in sorted(STEPS_DIR.glob("step_*.py"))}
    unregistered = sorted(disk_scripts - manifest_scripts - set(LEGACY_DIAGNOSTICS))
    if unregistered:
        errors.append(f"Unregistered step scripts found: {unregistered}")

    # Verify all manifest and legacy scripts exist, compile cleanly, and never target scripts/results
    for script_name in sorted(manifest_scripts | set(LEGACY_DIAGNOSTICS)):
        script_path = STEPS_DIR / script_name
        if not script_path.exists():
            errors.append(f"Missing step script: scripts/steps/{script_name}")
            continue
        try:
            py_compile.compile(str(script_path), doraise=True)
        except py_compile.PyCompileError as exc:
            errors.append(f"Syntax error in {script_name}: {exc}")
        src = script_path.read_text()
        if "scripts/results" in src:
            errors.append(f"Script still references deprecated scripts/results path: {script_name}")

    # Verify misplaced scripts/results directory does not exist
    misplaced_dir = ROOT / "scripts" / "results"
    if misplaced_dir.exists() and any(misplaced_dir.iterdir()):
        errors.append("Unexpected files present in deprecated scripts/results/ directory")

    # Verify all manifest outputs exist and parse as valid JSON
    missing_outputs: list[str] = []
    invalid_outputs: list[str] = []
    for entry in PIPELINE_MANIFEST:
        for rel in entry["outputs"]:
            p = ROOT / rel
            if not p.exists():
                missing_outputs.append(rel)
            else:
                try:
                    json.loads(p.read_text())
                except Exception as exc:
                    invalid_outputs.append(f"{rel}: {exc}")
    if missing_outputs:
        errors.append(f"Missing manifest output artifacts: {missing_outputs}")
    if invalid_outputs:
        errors.append(f"Invalid JSON artifacts: {invalid_outputs}")

    # Verify all local artifacts cited in Appendix E exist and parse
    appendix_html = APPENDIX_E_PATH.read_text()
    cited_artifacts = sorted(set(re.findall(r"results/[a-zA-Z0-9_]+\.json", appendix_html)))
    for rel in cited_artifacts:
        p = ROOT / rel
        if not p.exists():
            errors.append(f"Missing Appendix E cited artifact: {rel}")

    # Optionally re-run step_83 live; otherwise inspect saved step_83 report
    if run_step83:
        proc = subprocess.run(
            [sys.executable, str(STEPS_DIR / "step_83_consistency_validation.py")],
            cwd=str(ROOT),
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            errors.append(f"step_83_consistency_validation.py failed: {proc.stderr.strip() or proc.stdout.strip()}")

    s83_path = RESULTS_DIR / "step_83_consistency_validation.json"
    if s83_path.exists():
        s83 = json.loads(s83_path.read_text())
        if s83.get("status") != "PASS":
            errors.append(f"step_83_consistency_validation.json status is {s83.get('status')!r}, expected 'PASS'")
        prov = s83.get("provenance", {})
        for req_prov in (
            "results/step_24_compact_body_charge_closure.json",
            "results/step_69_dipole_transmission.json",
            "results/step_53b_unified_compact_bodies.json",
        ):
            if req_prov not in prov:
                errors.append(f"Missing provenance entry in step_83_consistency_validation.json: {req_prov}")
    else:
        errors.append("Missing results/step_83_consistency_validation.json")

    return {
        "valid": len(errors) == 0,
        "python_version": sys.version.split()[0],
        "installed_pinned_packages": installed_versions,
        "manifest_step_count": len(PIPELINE_MANIFEST),
        "legacy_diagnostic_count": len(LEGACY_DIAGNOSTICS),
        "appendix_e_local_artifact_count": len(cited_artifacts),
        "warnings": warnings,
        "errors": errors,
    }


def run_selected_entries(entries: list[dict[str, Any]]) -> None:
    for entry in entries:
        cmd = [sys.executable, str(STEPS_DIR / entry["script"]), *entry["args"]]
        print(f"[stage {entry['stage']}] Running {entry['id']}: {' '.join(cmd)}", flush=True)
        subprocess.run(cmd, cwd=str(ROOT), check=True)


def main() -> int:
    parser = argparse.ArgumentParser(description="Paper 0 (TEP) master pipeline orchestrator and validator.")
    parser.add_argument("--validate", action="store_true", help="Non-destructively validate environment, manifest, scripts, and all cited artifacts.")
    parser.add_argument("--run-step83", action="store_true", help="When used with --validate, also re-execute step_83_consistency_validation.py live.")
    parser.add_argument("--list", action="store_true", help="Print the canonical dependency-ordered execution manifest.")
    parser.add_argument(
        "--phase",
        choices=["1", "2", "3", "4", "5", "validation", "all"],
        help="Execute a specific pipeline stage (1-5), validation (stage 5), or all stages in canonical order.",
    )
    parser.add_argument("--steps", nargs="+", help="Execute specific step IDs (e.g. step_24 step_69 step_83) in canonical order.")
    args = parser.parse_args()

    if args.list:
        for idx, entry in enumerate(PIPELINE_MANIFEST, 1):
            arg_str = (" " + " ".join(entry["args"])) if entry["args"] else ""
            recs = ",".join(entry["records"]) if entry["records"] else "-"
            print(f"{idx:02d}. [stage {entry['stage']}] {entry['id']:10s}  scripts/steps/{entry['script']}{arg_str}  (records: {recs})")
        print(f"\nLegacy diagnostics (superseded, not cited in Appendix E): {', '.join(LEGACY_DIAGNOSTICS)}")
        return 0

    if args.validate or (not args.phase and not args.steps):
        report = validate_pipeline(run_step83=args.run_step83)
        print(json.dumps(report, indent=2))
        return 0 if report["valid"] else 1

    if args.steps:
        wanted = set(args.steps)
        selected = [e for e in PIPELINE_MANIFEST if e["id"] in wanted or e["script"] in wanted]
        found_ids = {e["id"] for e in selected} | {e["script"] for e in selected}
        missing = sorted(wanted - found_ids)
        if missing:
            print(f"Unknown step IDs: {missing}", file=sys.stderr)
            return 2
        run_selected_entries(selected)
        return 0

    if args.phase == "all":
        run_selected_entries(PIPELINE_MANIFEST)
    elif args.phase == "validation":
        run_selected_entries([e for e in PIPELINE_MANIFEST if e["stage"] == 5])
    else:
        stage_num = int(args.phase)
        run_selected_entries([e for e in PIPELINE_MANIFEST if e["stage"] == stage_num])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
