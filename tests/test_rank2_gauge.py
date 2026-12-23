"""Tests for H08 rank-2 emergent gauge symmetry, cubic birefringence, and pinch points."""

from __future__ import annotations

import math

import numpy as np

from workbench.bounds import GW_DISPERSION_INDEX, GW_LINEAR_BIREFRINGENCE
from workbench.rank2_gauge import (
    evaluate_rank2_gauge_model,
    evaluate_spin1_photon_control,
    m1_symmetrized_curl_gauge_residual,
    m2_double_curl_trace_and_gauge_residual,
    pinch_point_structure_factor,
)


def test_h08_bounds_exist_with_honest_caveats() -> None:
    assert GW_LINEAR_BIREFRINGENCE.limit_value == 1.0e-15
    assert "2210.04481" in GW_LINEAR_BIREFRINGENCE.source
    assert "dimension-5" in GW_LINEAR_BIREFRINGENCE.notes
    assert GW_DISPERSION_INDEX.limit_value == 0.02
    assert "2112.06861" in GW_DISPERSION_INDEX.source
    assert "perturbation" in GW_DISPERSION_INDEX.notes.lower()


def test_spin1_photon_control_is_isotropic_with_twofold_pinch_point() -> None:
    ctrl = evaluate_spin1_photon_control(lattice_size=16)
    assert ctrl.polarization_count_100 == 2
    assert math.isclose(ctrl.dispersion_exponent_100, 1.0, abs_tol=1e-2)
    assert ctrl.fractional_birefringence_100 < 1e-12
    assert ctrl.gauss_law_residual < 1e-12
    assert ctrl.min_bz_eigenvalue >= -1e-12

    # Two-fold pinch point: S_xx(0, ky) = 1, S_xx(kx, 0) = 0.
    assert math.isclose(pinch_point_structure_factor("M0", 0.0, 0.3), 1.0, abs_tol=1e-12)
    assert math.isclose(pinch_point_structure_factor("M0", 0.3, 0.0), 0.0, abs_tol=1e-12)


def test_m1_symmetrized_curl_gauge_invariance_and_trace_freedom() -> None:
    long_res, trace_res, full_trace_res = m1_symmetrized_curl_gauge_residual(np.array([0.27, 0.53, 0.80]))
    assert long_res < 1e-12
    assert trace_res < 1e-12
    # Unsymmetrized curl fails trace-gauge invariance conjugate to Tr(E) = 0.
    assert full_trace_res > 0.5


def test_m2_double_curl_preserves_tracelessness_and_diff_gauge() -> None:
    diff_res, trace_res = m2_double_curl_trace_and_gauge_residual(np.array([0.27, 0.53, 0.80]))
    assert diff_res < 1e-12
    assert trace_res < 1e-12


def test_m1_and_m2_pinch_point_angular_signatures() -> None:
    # M1 scalar-charge S_xyxy = 1 - 3 nx^2 ny^2 (4-fold: 1 on axes, 0.25 at 45 deg).
    assert math.isclose(pinch_point_structure_factor("M1", 0.2, 0.0), 1.0, abs_tol=1e-12)
    assert math.isclose(pinch_point_structure_factor("M1", 0.0, 0.2), 1.0, abs_tol=1e-12)
    assert math.isclose(pinch_point_structure_factor("M1", 0.2, 0.2), 0.25, abs_tol=1e-12)

    # M2 vector-charge S_xyxy normalized = 4 nx^2 ny^2 (0 on axes, 1 at 45 deg).
    assert math.isclose(pinch_point_structure_factor("M2", 0.2, 0.0), 0.0, abs_tol=1e-12)
    assert math.isclose(pinch_point_structure_factor("M2", 0.2, 0.2), 1.0, abs_tol=1e-12)


def test_m1_generic_cubic_gates_and_analytic_birefringence() -> None:
    res = evaluate_rank2_gauge_model("M1", lattice_size=32, u_ratio=1.0, j_ratio=2.0)
    assert res.gate_g1_gapless is True
    assert res.tensor_mode_count_100 == 2
    assert res.extra_mode_count_100 == 2
    assert res.gate_g2_polarizations is False
    assert res.gate_g3_dispersion is True
    assert math.isclose(res.dispersion_exponents["[100]"], 1.0, abs_tol=0.02)

    # Analytic [100] M1 ratio: c_+ / c_x = sqrt(u / r).
    ratio = math.sqrt(1.0 / 2.0)
    expected_biref = abs(ratio - 1.0) / (0.5 * (ratio + 1.0))
    assert math.isclose(res.fractional_birefringence_100, expected_biref, rel_tol=1e-3)
    assert res.gate_g4_birefringence is False
    assert res.gate_g5_pinch_point is True
    assert res.gate_g6_stability is True

    # Fine-tuning u = r cancels M1 birefringence along [100].
    tuned = evaluate_rank2_gauge_model("M1", lattice_size=32, u_ratio=2.0, j_ratio=2.0)
    assert tuned.fractional_birefringence_100 < 1e-10


def test_m2_generic_cubic_gates_degeneracy_along_111_and_convergence() -> None:
    r32 = evaluate_rank2_gauge_model("M2", lattice_size=32, u_ratio=1.0, j_ratio=2.0)
    r48 = evaluate_rank2_gauge_model("M2", lattice_size=48, u_ratio=1.0, j_ratio=2.0)
    assert r32.gate_g1_gapless is True
    assert r32.tensor_mode_count_100 == 2
    assert r32.extra_mode_count_100 == 0
    assert r32.gate_g2_polarizations is True
    assert r32.gate_g3_dispersion is False
    assert math.isclose(r32.dispersion_exponents["[100]"], 2.0, abs_tol=0.02)

    # Analytic [100] M2 ratio: w_+ / w_x = sqrt(u * r).
    ratio = math.sqrt(2.0)
    expected_biref = abs(ratio - 1.0) / (0.5 * (ratio + 1.0))
    assert math.isclose(r32.fractional_birefringence_100, expected_biref, rel_tol=1e-3)
    assert math.isclose(r32.fractional_birefringence_100, r48.fractional_birefringence_100, rel_tol=1e-3)
    assert r32.gate_g4_birefringence is False
    assert r32.gate_g5_pinch_point is True
    assert r32.gate_g6_stability is True

    # Accidental C_{3v} degeneracy along [111]: both tensor modes share one frequency!
    assert r32.fractional_birefringence_111 < 1e-10

    # Isotropic control (assumed): u = j = 1 removes birefringence everywhere.
    iso = evaluate_rank2_gauge_model("M2", lattice_size=32, u_ratio=1.0, j_ratio=1.0)
    assert iso.fractional_birefringence_100 < 1e-10
    assert iso.fractional_birefringence_110 < 1e-10
    assert iso.gate_g4_birefringence is True
    # Still fails G3 because dispersion exponent is 2, not 1.
    assert iso.gate_g3_dispersion is False
