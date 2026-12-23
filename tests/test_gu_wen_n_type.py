"""Tests for Protocol H12: Gu & Wen (2012) strongly-interacting N-type model."""

import math

import numpy as np

from workbench.gu_wen_n_type import (
    build_n_type_operators,
    evaluate_n_type_near_pi,
    exact_diag_l1_n_type,
    hilbert_space_report,
    scan_n_type_bz,
)


def test_momentum_space_operators_and_commutators() -> None:
    ops = build_n_type_operators(0.7, 1.3, 2.1)
    assert ops.q_eta_commutator < 1e-13
    assert ops.vg_qt_residual < 1e-13
    # Non-commuting Hamiltonian terms [H_U, H_g] != 0 and [H_U, H_J] != 0.
    assert ops.q_rho_commutator > 1.0
    assert ops.eta_aj_commutator > 1.0
    # Published M_g matrix in lqgrv.tex matches real-space rho^a_b construction identically.
    cx, cy, cz = math.cos(0.35), math.cos(0.65), math.cos(1.05)
    cxy, cyz, czx = cx * cy, cy * cz, cz * cx
    mg_expected = np.array(
        [
            [0.0, -2.0 * cz * cz, -2.0 * cy * cy, 0.0, 2.0 * cyz, 0.0],
            [-2.0 * cz * cz, 0.0, -2.0 * cx * cx, 0.0, 0.0, 2.0 * czx],
            [-2.0 * cy * cy, -2.0 * cx * cx, 0.0, 2.0 * cxy, 0.0, 0.0],
            [0.0, 0.0, 2.0 * cxy, cz * cz, -czx, -cyz],
            [2.0 * cyz, 0.0, 0.0, -czx, cx * cx, -cxy],
            [0.0, 2.0 * czx, 0.0, -cyz, -cxy, cy * cy],
        ],
        dtype=float,
    )
    assert np.allclose(ops.v_g, mg_expected, atol=1e-14)


def test_near_pi_linear_isotropic_and_anisotropic_birefringence() -> None:
    iso = evaluate_n_type_near_pi(q=0.01, j_ratio=1.0, u1=1.0, u2=1.0)
    assert iso.n_zero_modes_100 == 4
    assert math.isclose(iso.birefringence_100, 0.0, abs_tol=1e-5)
    assert math.isclose(iso.eta_aj_eta_111, 0.0, abs_tol=1e-14)
    for label, (c1, c2) in iso.speeds_by_dir.items():
        assert math.isclose(c1, 1.0, abs_tol=1e-4), label
        assert math.isclose(c2, 1.0, abs_tol=1e-4), label
        assert math.isclose(iso.dispersion_exponents[label], 1.0, abs_tol=1e-3), label

    # U_1, U_2 decouple completely from the two physical modes at quadratic order.
    iso_u10 = evaluate_n_type_near_pi(q=0.01, j_ratio=1.0, u1=10.0, u2=10.0)
    assert math.isclose(iso_u10.speeds_by_dir["[100]"][0], iso.speeds_by_dir["[100]"][0], rel_tol=1e-9)

    # Generic cubic O_h coupling (j_T = 2 j_E) splits h_+ (E_g) and h_x (T_2g) and wakes up a [111] tachyon.
    aniso = evaluate_n_type_near_pi(q=0.02, j_ratio=2.0, u1=1.0, u2=1.0)
    assert math.isclose(aniso.birefringence_100, 0.3431, abs_tol=1e-3)
    assert math.isclose(aniso.speeds_by_dir["[111]"][0], aniso.speeds_by_dir["[111]"][1], abs_tol=1e-4)
    assert aniso.eta_aj_eta_111 > 0.0
    assert aniso.tachyonic_w2_over_qcomp2_111 < -0.9


def test_bz_scan_distinguishes_isotropic_stability_from_av_indefiniteness() -> None:
    scan_iso = scan_n_type_bz(n_grid=8, j_ratio=1.0, u1=1.0, u2=1.0)
    assert scan_iso.max_charpoly_zero_tail < 1e-8
    assert scan_iso.n_negative_physical == 0
    assert scan_iso.min_physical_w2 >= -1e-10
    # Unprojected 6D phase space retains the permanent trace/conformal-factor negative eigenvalue.
    assert math.isclose(scan_iso.min_aj_eig, -0.25, abs_tol=1e-12)
    assert math.isclose(scan_iso.min_a_full_eig, -0.25, abs_tol=1e-12)
    assert scan_iso.min_vg_eig < -4.0
    assert scan_iso.n_negative_a_full > 0

    scan_aniso = scan_n_type_bz(n_grid=16, j_ratio=2.0, u1=1.0, u2=1.0)
    assert scan_aniso.n_negative_physical > 0


def test_hilbert_space_memory_wall() -> None:
    r22 = hilbert_space_report(n_g=2, lattice_size=2)
    assert r22.n_qudits == 48
    assert r22.dim_exact == 2**48
    assert r22.petabytes_complex128 > 4.0

    r32 = hilbert_space_report(n_g=3, lattice_size=2)
    assert r32.dim_exact == 3**48
    assert r32.log10_dim > 22.0


def test_exact_diag_l1_n2_trivial_and_n3_noncommuting() -> None:
    ed2 = exact_diag_l1_n_type(2)
    assert ed2.dim == 64
    assert ed2.hermitian_err < 1e-12
    assert ed2.q_eta_commutator < 1e-12
    # Accidental triviality at n_G = 2 because W_L^2 = I, W_th^2 = I.
    assert ed2.hu_hj_commutator < 1e-12
    assert ed2.hu_hg_commutator < 1e-12
    assert math.isclose(ed2.e0, 0.0, abs_tol=1e-10)
    assert ed2.gap > 1.0

    ed3 = exact_diag_l1_n_type(3)
    assert ed3.dim == 729
    assert ed3.hermitian_err < 1e-12
    assert ed3.q_eta_commutator < 1e-12
    # Non-commuting compactified algebra at n_G = 3.
    assert ed3.hu_hj_commutator > 100.0
    assert ed3.hu_hg_commutator > 50.0
    assert ed3.gap > 1.0
