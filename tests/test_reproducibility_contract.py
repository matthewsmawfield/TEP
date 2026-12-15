"""Regression tests for Paper 0 (TEP) reproducibility contract and R15 provenance."""

from __future__ import annotations

import json
import re
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def test_requirements_pinned_and_present():
    req = ROOT / "requirements.txt"
    assert req.exists(), "Root requirements.txt must exist"
    lines = [l.strip() for l in req.read_text().splitlines() if l.strip() and not l.startswith("#")]
    assert len(lines) >= 5
    for line in lines:
        assert "==" in line, f"Dependency must be pinned with ==: {line}"


def test_appendix_e_artifacts_exist_and_step24_in_root_results():
    appendix_e = (ROOT / "site/components/20_appendix_e.html").read_text()
    cited = sorted(set(re.findall(r"results/[a-zA-Z0-9_]+\.json", appendix_e)))
    assert "results/step_24_compact_body_charge_closure.json" in cited
    for rel in cited:
        path = ROOT / rel
        assert path.exists(), f"Missing Appendix E cited artifact: {rel}"
        json.loads(path.read_text())

    # Deprecated scripts/results directory must not hold outputs
    misplaced = ROOT / "scripts/results"
    assert not (misplaced.exists() and any(misplaced.iterdir()))

    # Legacy and active step scripts must target repository-root results/
    for script in (
        "step_23_binary_pulsar_dipole.py",
        "step_24_compact_body_charges.py",
        "step_25_macroscopic_shear_bvp.py",
    ):
        src = (ROOT / "scripts/steps" / script).read_text()
        assert "scripts/results" not in src
        assert src.count("os.path.dirname(") >= 3 or "parents[2]" in src


def test_run_pipeline_validate_and_step83_provenance():
    proc = subprocess.run(
        [sys.executable, str(ROOT / "scripts/run_pipeline.py"), "--validate"],
        cwd=str(ROOT),
        capture_output=True,
        text=True,
    )
    assert proc.returncode == 0, proc.stderr or proc.stdout
    report = json.loads(proc.stdout)
    assert report["valid"] is True
    assert report["errors"] == []

    s83 = json.loads((ROOT / "results/step_83_consistency_validation.json").read_text())
    assert s83["status"] == "PASS"
    assert s83["checks"]["r15_outgoing_and_scale_separated_controls"] is True
    assert s83["checks"]["r15_static_surface_flux_response_grid_family_validated"] is True
    assert s83["checks"]["pulsar_alpha1_shell_shear_control_arithmetic"] is True
    assert s83["checks"]["r15_full_def_closure_not_overclaimed"] is True
    assert s83["checks"]["appendix_e_local_artifacts_present"] is True
    assert "results/step_24_compact_body_charge_closure.json" in s83["provenance"]
    assert "results/step_69_dipole_transmission.json" in s83["provenance"]
    assert "results/step_53b_unified_compact_bodies.json" in s83["provenance"]


def test_r15_active_pipeline_and_preferred_frame_control_scope():
    sys.path.insert(0, str(ROOT / "scripts"))
    from run_pipeline import LEGACY_DIAGNOSTICS, PIPELINE_MANIFEST

    entries = {entry["id"]: entry for entry in PIPELINE_MANIFEST}
    assert "step_53b" in entries
    assert entries["step_53b"]["args"] == ["--write"]
    assert "step_53b_compact_body_unified.py" not in LEGACY_DIAGNOSTICS
    ids = [entry["id"] for entry in PIPELINE_MANIFEST]
    assert ids.index("step_69") < ids.index("step_53b") < ids.index("step_83")

    dipole = json.loads((ROOT / "results/step_69_dipole_transmission.json").read_text())
    systems = dipole["selected_two_branch_outgoing_dipole_evaluation"]["systems"]
    j1738 = next(s for s in systems if s["system"] == "J1738+0333")
    control = j1738["preferred_frame_alpha1_hat_shell_shear_control"]
    assert control["strong_field_sensitivity_mapping_established"] is False
    assert control["passes_shell_shear"] is True
    assert control["alpha1_hat_abs_shell_shear"] == \
           8.0 * control["S_Sigma_pair_shell_y_tb_at_a_orb"]
    assert dipole["verdict"]["full_def_strong_field_closure_established"] is False
