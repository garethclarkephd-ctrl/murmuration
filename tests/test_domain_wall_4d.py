"""Unit tests for the 4+1D Kaplan domain-wall Wilson-Dirac and 3+1D Weyl boundary model."""

from __future__ import annotations

import math
import numpy as np
import pytest

from workbench.domain_wall_4d import (
    ALPHA_5,
    ALPHA_X,
    ALPHA_Y,
    ALPHA_Z,
    BETA,
    GAMMA_0,
    GAMMA_1,
    GAMMA_2,
    GAMMA_3,
    GAMMA_5,
    TRIM_3D,
    TRIM_4D,
    analytic_wall_decay_rate,
    domain_wall_4d_chiral_index,
    domain_wall_4d_hamiltonian,
    evaluate_weyl_cone_dispersion_4d,
    evaluate_weyl_splitting_scaling_4d,
    kaplan_domain_wall_4d_spectrum,
    verify_dirac_algebra_4d,
    wilson_dirac_4d_second_chern_number,
    wilson_dirac_4d_winding_integral,
)


def test_dirac_algebra_4d_identities() -> None:
    check = verify_dirac_algebra_4d(tol=1e-12)
    assert check.is_valid is True
    assert check.euclidean_clifford_max_residual < 1e-14
    assert check.hamiltonian_clifford_max_residual < 1e-14
    assert check.hermiticity_max_residual < 1e-14
    assert check.unitarity_squares_max_residual < 1e-14
    assert check.gamma5_commutes_with_h3d_residual < 1e-14
    assert check.gamma5_anticommutes_with_s_chain_residual < 1e-14
    assert check.chiral_projector_identity_residual < 1e-14

    # Explicit generic-momentum check: GAMMA_5 commutes with H_3d(k_perp) everywhere in the 3D BZ.
    kx, ky, kz = 0.37, -1.13, 2.05
    h_3d = math.sin(kx) * ALPHA_X + math.sin(ky) * ALPHA_Y + math.sin(kz) * ALPHA_Z
    assert np.linalg.norm(GAMMA_5 @ h_3d - h_3d @ GAMMA_5) < 1e-14

    # Explicit check that GAMMA_0 @ GAMMA_5 is anti-Hermitian so ALPHA_5 = -i * GAMMA_0 @ GAMMA_5 is Hermitian.
    g0_g5 = GAMMA_0 @ GAMMA_5
    assert np.allclose(g0_g5.conj().T, -g0_g5, atol=1e-14)
    assert np.allclose(ALPHA_5, -1.0j * g0_g5, atol=1e-14)
    assert np.allclose(ALPHA_5.conj().T, ALPHA_5, atol=1e-14)
    assert np.allclose(ALPHA_5 @ ALPHA_5, np.eye(4), atol=1e-14)
    for mat in (GAMMA_1, GAMMA_2, GAMMA_3):
        assert np.allclose(GAMMA_5 @ mat + mat @ GAMMA_5, 0.0, atol=1e-14)
    for mat in (ALPHA_X, ALPHA_Y, ALPHA_Z, BETA):
        assert np.allclose(ALPHA_5 @ mat + mat @ ALPHA_5, 0.0, atol=1e-14)


def test_uniform_bulk_fourier_spectrum_and_trim_chiral_symmetry() -> None:
    # On a uniform periodic s-chain (m_first == m_second == m), Fourier modes k_s = 2*pi*n/N_5
    # must give exact 2-fold degenerate bands +-sqrt(sum_j sin^2(k_j) + sin^2(k_s) + M(k_perp, k_s)^2).
    n_fifth = 12
    mass = -0.6
    wilson_r = 1.3
    k_perp = (0.4, -0.7, 1.1)
    ham_uniform = domain_wall_4d_hamiltonian(k_perp, n_fifth, mass, mass, wilson_r=wilson_r)
    assert np.allclose(ham_uniform, ham_uniform.conj().T, atol=1e-14)

    evals = np.sort(np.linalg.eigvalsh(ham_uniform))
    expected: list[float] = []
    for n_idx in range(n_fifth):
        ks = 2.0 * math.pi * n_idx / n_fifth
        m_4d = mass + wilson_r * (
            4.0 - math.cos(k_perp[0]) - math.cos(k_perp[1]) - math.cos(k_perp[2]) - math.cos(ks)
        )
        mag = math.sqrt(
            math.sin(k_perp[0]) ** 2
            + math.sin(k_perp[1]) ** 2
            + math.sin(k_perp[2]) ** 2
            + math.sin(ks) ** 2
            + m_4d**2
        )
        expected.extend([-mag, -mag, mag, mag])
    assert np.allclose(evals, np.sort(np.asarray(expected)), atol=1e-12)

    # At all eight 3D TRIM, sin(K_j) == 0 so I_{N_5} (x) GAMMA_5 anticommutes with the inhomogeneous s-chain H(K).
    gamma5_chain = np.kron(np.eye(n_fifth), GAMMA_5)
    for k_trim in TRIM_3D:
        ham_kink = domain_wall_4d_hamiltonian(k_trim, n_fifth, -0.8, 0.8, wilson_r=1.0)
        assert np.linalg.norm(gamma5_chain @ ham_kink + ham_kink @ gamma5_chain) < 1e-13


def test_single_weyl_window_eight_trim_breakdown() -> None:
    assert len(TRIM_3D) == 8
    assert len(TRIM_4D) == 16

    res = domain_wall_4d_chiral_index(-0.8, 0.8, n_fifth=24, wilson_r=1.0)
    assert res.boundary_index == 1
    assert res.bulk_index == 1
    assert res.antiwall_index == -1
    assert abs(res.boundary_index_raw - 1.0) < 1e-3
    assert abs(res.antiwall_index_raw + 1.0) < 1e-3
    assert abs(res.boundary_index_raw + res.antiwall_index_raw) < 1e-12
    assert abs(res.bulk_winding_difference - 1.0) < 1e-8

    # Increasing N_5 from 24 to 36 widens near_wall from 6 to 9 sites per side, suppressing the tail by 1.8^6 ~ 34x.
    res_36 = domain_wall_4d_chiral_index(-0.8, 0.8, n_fifth=36, wilson_r=1.0)
    assert abs(res_36.boundary_index_raw - 1.0) < 3e-5
    assert abs(res_36.boundary_index_raw - 1.0) < abs(res.boundary_index_raw - 1.0) / 30.0

    # Only k_perp = (0, 0, 0) carries a Weyl cone; all other 7 TRIM are fully gapped with 0 zero modes.
    assert res.active_trim == ((0.0, 0.0, 0.0),)
    for contrib in res.trim_contributions:
        if contrib.k_perp == (0.0, 0.0, 0.0):
            assert contrib.zero_mode_count == 4  # 2 spin states on s=0 wall + 2 spin states on s=N_5/2 anti-wall
            assert math.isclose(contrib.wall_gamma5_expectation, 1.0, abs_tol=1e-3)
            assert math.isclose(contrib.wall_chiral_contribution, 1.0, abs_tol=1e-3)
            assert math.isclose(contrib.antiwall_chiral_contribution, -1.0, abs_tol=1e-3)
        else:
            assert contrib.zero_mode_count == 0
            assert contrib.wall_chiral_contribution == 0.0
            assert contrib.antiwall_chiral_contribution == 0.0


@pytest.mark.parametrize(
    ("m_first", "m_second", "expected_index", "expected_active_count", "expected_n_pi_set"),
    [
        (-0.8, 0.8, 1, 1, {0}),          # 1st GJK window: single Weyl cone at (0,0,0)
        (0.8, -0.8, -1, 1, {0}),         # reversed kink flips boundary chirality
        (0.8, 0.8, 0, 0, set()),         # no kink, trivial bulk
        (-0.8, -0.8, 0, 0, set()),       # no kink, topological bulk
        (0.8, 2.5, 0, 0, set()),         # both masses outside all topological windows (m > 0)
        (-2.8, 0.8, -3, 3, {1}),         # 2nd GJK window vs trivial: 3 Weyl cones at (pi,0,0), (0,pi,0), (0,0,pi)
        (-4.8, 0.8, 3, 3, {2}),          # 3rd GJK window vs trivial: 3 Weyl cones at (pi,pi,0), (pi,0,pi), (0,pi,pi)
        (-6.8, 0.8, -1, 1, {3}),         # 4th GJK window vs trivial: 1 Weyl cone at (pi,pi,pi)
        (-8.8, 0.8, 0, 0, set()),        # beyond all 4D windows (m < -8*r)
        (-2.8, -1.2, -4, 4, {0, 1}),     # inter-window wall across m/r = -2: C_2(-2.8) - C_2(-1.2) = -3 - 1 = -4
    ],
)
def test_golterman_jansen_kaplan_windows_and_kink_combinations(
    m_first: float,
    m_second: float,
    expected_index: int,
    expected_active_count: int,
    expected_n_pi_set: set[int],
) -> None:
    res = domain_wall_4d_chiral_index(m_first, m_second, n_fifth=24, wilson_r=1.0)
    assert res.boundary_index == expected_index
    assert res.bulk_index == expected_index
    assert res.antiwall_index == -expected_index
    assert abs(res.boundary_index_raw - expected_index) < 3e-3
    assert abs(res.bulk_winding_difference - expected_index) < 1e-6
    # Nielsen-Ninomiya holds for the closed periodic 4+1D slab.
    assert abs(res.boundary_index_raw + res.antiwall_index_raw) < 1e-11

    assert len(res.active_trim) == expected_active_count
    observed_n_pi = {sum(1 for c in k if c > 1.0) for k in res.active_trim}
    assert observed_n_pi == expected_n_pi_set


def test_inter_window_minus_2p8_to_minus_1p2_jacobian_sign_consistency() -> None:
    # Detailed audit of m_first = -2.8, m_second = -1.2:
    # At K = (0,0,0) (n_pi = 0, jac = +1), the k_s = pi doubler gives wall <gamma_5>/2 = -1 -> contribution -1.
    # At the three n_pi = 1 TRIM (jac = -1), the k_s = 0 doublers give wall <gamma_5>/2 = +1 -> contribution -1 each.
    # Without the 3D Weyl velocity Jacobian (-1)^{n_pi}, the raw <gamma_5>/2 sum would be -1 + 3 = +2 (wrong);
    # with (-1)^{n_pi}, all four cones share left-handed 3+1D chirality (-1 - 3 = -4 == C_2(-2.8) - C_2(-1.2)).
    res = domain_wall_4d_chiral_index(-2.8, -1.2, n_fifth=24, wilson_r=1.0)
    by_trim = {c.k_perp: c for c in res.trim_contributions}

    origin = by_trim[(0.0, 0.0, 0.0)]
    assert origin.jacobian_sign == 1
    assert math.isclose(origin.wall_gamma5_expectation, -1.0, abs_tol=1e-3)
    assert math.isclose(origin.wall_chiral_contribution, -1.0, abs_tol=1e-3)

    for k_one_pi in ((math.pi, 0.0, 0.0), (0.0, math.pi, 0.0), (0.0, 0.0, math.pi)):
        rec = by_trim[k_one_pi]
        assert rec.jacobian_sign == -1
        assert math.isclose(rec.wall_gamma5_expectation, 1.0, abs_tol=1e-3)
        assert math.isclose(rec.wall_chiral_contribution, -1.0, abs_tol=1e-3)


@pytest.mark.parametrize(
    ("mass", "wilson_r", "expected_c2"),
    [
        (2.5, 1.0, 0),
        (0.02, 1.0, 0),
        (-0.02, 1.0, 1),
        (-0.8, 1.0, 1),
        (-1.98, 1.0, 1),
        (-2.02, 1.0, -3),
        (-2.8, 1.0, -3),
        (-4.8, 1.0, 3),
        (-6.8, 1.0, -1),
        (-8.8, 1.0, 0),
        (-1.6, 2.0, 1),
        (-5.6, 2.0, -3),
        (-0.05, 0.05, 1),
    ],
)
def test_bulk_second_chern_number_matches_4d_winding_integral(
    mass: float,
    wilson_r: float,
    expected_c2: int,
) -> None:
    c2 = wilson_dirac_4d_second_chern_number(mass, wilson_r=wilson_r)
    winding = wilson_dirac_4d_winding_integral(mass, wilson_r=wilson_r, n_grid=20)
    assert c2 == expected_c2
    assert abs(winding - expected_c2) < 5e-2
    delta_mu = min(abs(mass / wilson_r + s) for s in (0.0, 2.0, 4.0, 6.0, 8.0))
    if wilson_r == 1.0 and delta_mu >= 0.5:
        assert abs(winding - expected_c2) < 1e-12
    elif wilson_r >= 1.0 and delta_mu >= 0.5:
        assert abs(winding - expected_c2) < 1e-7


def test_weyl_cone_isotropic_linear_dispersion_and_helicity() -> None:
    disp = evaluate_weyl_cone_dispersion_4d(n_fifth=32, m0=0.8, wilson_r=1.0)
    assert math.isclose(disp.mean_velocity, 1.0, abs_tol=1e-5)
    assert disp.max_velocity_anisotropy < 1e-5
    assert disp.zero_mode_splitting < 2e-4
    assert disp.bulk_gap > 0.75

    half_split = 0.5 * disp.zero_mode_splitting
    for label in ("100", "110", "111"):
        d_res = disp.directions[label]
        assert math.isclose(d_res.phase_velocity_small_k, 1.0, abs_tol=1e-5)
        assert math.isclose(d_res.group_velocity_fit, 1.0, abs_tol=5e-4)
        assert math.isclose(d_res.wall_gamma5_mean, 1.0, abs_tol=1e-4)
        assert math.isclose(d_res.positive_branch_helicity, 1.0, abs_tol=1e-4)
        assert np.allclose(d_res.wall_energy_minus, -d_res.wall_energy_plus, atol=1e-12)

        # Full periodic Hamiltonian eigenvalues obey sqrt(sum_j sin^2(k_j) + (Delta_0 / 2)^2).
        u_vec = np.asarray(d_res.unit_vector)
        sin_sq = np.sum(np.sin(d_res.k_magnitudes[:, None] * u_vec[None, :]) ** 2, axis=1)
        expected_full = np.sqrt(sin_sq + half_split**2)
        assert np.allclose(d_res.full_energy_plus, expected_full, rtol=1e-4, atol=1e-6)


def test_wall_antiwall_splitting_decays_exponentially_with_n_fifth() -> None:
    scaling = evaluate_weyl_splitting_scaling_4d(
        n_fifth_values=(8, 12, 16, 20, 24, 32, 40),
        m0=0.8,
        wilson_r=1.0,
    )
    splits = scaling.splittings
    assert all(splits[i] > splits[i + 1] for i in range(len(splits) - 1))
    assert splits[0] > 1e-1
    assert splits[-1] < 2e-5

    expected_kappa = math.log(1.8)
    assert math.isclose(scaling.analytic_decay_rate_per_site, expected_kappa, rel_tol=1e-12)
    assert math.isclose(scaling.fitted_decay_rate_per_site, expected_kappa, rel_tol=1e-2)
    # Asymptotic 8-site step (Delta N_5 / 2 = 4 sites per bulk half) decays by (1 + m0)^4 = 1.8^4 = 10.4976.
    assert math.isclose(splits[-2] / splits[-1], 1.8**4, rel_tol=1e-4)

    # Localization ratio grows exponentially with N_5 and density integrates to 1.
    spec_24 = kaplan_domain_wall_4d_spectrum((0.0, 0.0, 0.0), n_fifth=24, m0=0.8, wilson_r=1.0)
    spec_36 = kaplan_domain_wall_4d_spectrum((0.0, 0.0, 0.0), n_fifth=36, m0=0.8, wilson_r=1.0)
    assert math.isclose(float(spec_24.density_profile.sum()), 1.0, rel_tol=1e-12)
    assert spec_36.wall_localization_ratio > spec_24.wall_localization_ratio > 20.0


def test_invalid_inputs_raise_value_error() -> None:
    with pytest.raises(ValueError):
        verify_dirac_algebra_4d(tol=0.0)
    with pytest.raises(ValueError):
        domain_wall_4d_hamiltonian((0.0, 0.0), n_fifth=12, m_first=-0.8, m_second=0.8)
    with pytest.raises(ValueError):
        domain_wall_4d_hamiltonian((0.0, 0.0, 0.0), n_fifth=5, m_first=-0.8, m_second=0.8)
    with pytest.raises(ValueError):
        wilson_dirac_4d_second_chern_number(-2.0, wilson_r=1.0)
    with pytest.raises(ValueError):
        wilson_dirac_4d_second_chern_number(-0.8, wilson_r=0.0)
    with pytest.raises(ValueError):
        wilson_dirac_4d_winding_integral(-2.0001, wilson_r=1.0)
    with pytest.raises(ValueError):
        domain_wall_4d_chiral_index(-0.8, 0.8, n_fifth=10)
    with pytest.raises(ValueError, match="not resolved"):
        domain_wall_4d_chiral_index(-0.02, 0.02, n_fifth=24)
    with pytest.raises(ValueError):
        kaplan_domain_wall_4d_spectrum((0.0, 0.0, 0.0), n_fifth=16, m0=2.2, wilson_r=1.0)
    with pytest.raises(ValueError):
        analytic_wall_decay_rate(m0=0.0, wilson_r=1.0)
    with pytest.raises(ValueError):
        evaluate_weyl_cone_dispersion_4d(n_fifth=16, m0=0.8, k_magnitudes=(0.01, 0.9))
