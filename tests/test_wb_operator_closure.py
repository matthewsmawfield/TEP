"""Regression tests for Issue #76: Paper 0 wide-binary operator-split theorem and closure."""

import json
import re
from pathlib import Path

TEP_ROOT = Path(__file__).resolve().parents[1]


def test_step_56b_operator_split_and_exact_sibling_reproduction():
    path = TEP_ROOT / "results" / "step_56b_wb_operator_closure.json"
    assert path.exists(), "Paper 0-native step_56b_wb_operator_closure.json missing"
    d = json.loads(path.read_text())

    tb = d["sectors"]["two_branch"]
    # 1. Self-consistent scalar-shear ambient u0 != naive 0.57
    assert abs(tb["ambient"]["u0"] - 0.16291037) < 1e-5
    assert abs(tb["ambient"]["P_X_env"] - 1.873116) < 1e-4

    # 2. Gauss flux conservation proves q_star == 1 (no compact-body flux renormalization)
    gc = tb["gauss_flux_conservation_check"]
    assert gc["passed"] is True
    assert abs(gc["q_star_implied"] - 1.0) < 1e-4

    # 3. Linearized anisotropic Green's function theorem matches nonlinear PDE y_far to < 1%
    lt = tb["linearized_green_function_theorem"]
    assert abs(lt["pde_over_analytic_rad_ratio"] - 1.0) < 0.01

    # 4. Canonical pure-propagator reading vs double-counted S_Sigma^2 reading
    assert tb["canonical_wide_binary_reading"] == "pure_propagator_deprojected"
    pp = tb["readings"]["pure_propagator_deprojected"]
    s2 = tb["readings"]["corpus_vertex_S2_deprojected"]
    assert abs(pp["q2"] - 1.0) < 1e-12
    assert abs(pp["alpha"] - 0.3710265) < 1e-4
    assert abs(pp["Rs_AU"] - 3676.0) < 1.0
    assert abs(s2["alpha"] - 0.1194244) < 1e-4

    # 5. Exact SHA-256 cross-check against sibling TEP-WB step_020 artifact
    sib = d["sibling_tep_wb_step_020_crosscheck"]
    assert sib["present"] is True
    assert sib["exact_reproduction"] is True
    assert sib["max_alpha_diff"] < 1e-6


def test_paper0_components_free_of_operator_and_ambient_contradictions():
    axioms = (TEP_ROOT / "site" / "components" / "3_axioms.html").read_text()
    screening = (TEP_ROOT / "site" / "components" / "8_screening_ppn.html").read_text()
    appe = (TEP_ROOT / "site" / "components" / "20_appendix_e.html").read_text()

    # Must not claim propagator-plus-vertex predicts alpha_sat=0.371
    assert "propagator-plus-vertex reading predicts" not in screening
    assert "propagator-plus-vertex reading predicts" not in axioms

    # 3_axioms.html must separate comparable-mass pure-propagator (q^2=1) from hierarchical R_hier
    assert "step_56b_wb_operator_closure.py" in axioms
    assert r"\mathcal R_{\rm hier}(s)=\mathcal S_\Sigma(X_{\rm dom})^{2}\,y(s)" in axioms
    assert r"\langle y_{\rm rad}\rangle_\Omega" in axioms
    assert "is not the scalar-shear coordinate" in axioms

    # Appendix E R11 must include Paper 0-native step_56b provenance and sibling SHA-256
    assert "step_56b_wb_operator_closure.py" in appe
    assert "step_56b_wb_operator_closure.json" in appe
    assert "eb56451f" in appe
