"""Analytical and numerical tests for H07 Part B interacting lattice spin-2 RPA collective modes."""

import math
import numpy as np
import pytest
from scipy.integrate import quad

from workbench.lattice_spin2 import (
    evaluate_lattice_spin2_run,
    free_response_matrix,
    minimum_static_stability_eigenvalue,
    run_h07_part_b_convergence,
    solve_collective_modes,
    spin2_frobenius_basis,
)


def test_spin2_frobenius_basis_is_traceless_symmetric_and_orthonormal() -> None:
    basis = spin2_frobenius_basis()
    assert basis.shape == (5, 3, 3)
    for a in range(5):
        assert np.allclose(basis[a], basis[a].T, atol=1e-15)
        assert math.isclose(float(np.trace(basis[a])), 0.0, abs_tol=1e-15)
        for b in range(5):
            inner = float(np.sum(basis[a] * basis[b]))
            expected = 1.0 if a == b else 0.0
            assert math.isclose(inner, expected, abs_tol=1e-14)

    # Completeness check: sum_a (Tr[e^a M])^2 == Tr[M_traceless^2] for an arbitrary symmetric 3x3 matrix.
    mat = np.array([[1.7, -0.4, 0.9], [-0.4, -0.5, 1.2], [0.9, 1.2, 0.8]])
    traceless = mat - (np.trace(mat) / 3.0) * np.eye(3)
    proj_norm_sq = sum(float(np.sum(basis[a] * mat)) ** 2 for a in range(5))
    assert math.isclose(proj_norm_sq, float(np.sum(traceless * traceless)), rel_tol=1e-13)


def test_free_response_matches_numerical_frequency_integral_and_oh_symmetry() -> None:
    # Cross-check analytic contour integral for Pi_{ab}(omega, q) against direct Euclidean-frequency quadrature on L=6.
    lattice_size = 6
    mass = 0.5
    shift = (1, 2, 0)
    omega_lorentz = 0.4
    omega_euclid = 0.35

    # Analytic continuation check: evaluate at imaginary omega = i * omega_euclid (so omega^2 = -omega_euclid^2).
    q1d = 2.0 * np.pi * np.arange(lattice_size) / lattice_size
    kx, ky, kz = np.meshgrid(q1d, q1d, q1d, indexing="ij")
    w1 = np.sqrt(mass**2 + 4.0 * (np.sin(kx / 2.0) ** 2 + np.sin(ky / 2.0) ** 2 + np.sin(kz / 2.0) ** 2))
    d1 = 1j * np.sin(np.stack([kx, ky, kz], axis=0))
    ix = (shift[0] - np.arange(lattice_size))[:, None, None] % lattice_size
    iy = (shift[1] - np.arange(lattice_size))[None, :, None] % lattice_size
    iz = (shift[2] - np.arange(lattice_size))[None, None, :] % lattice_size
    w2 = w1[ix, iy, iz]
    d2 = d1[:, ix, iy, iz]
    basis = spin2_frobenius_basis()
    v0 = np.einsum("ij,ixyz,jxyz->xyz", basis[0], d1, d2)

    def integrand(nu: float) -> float:
        prop = 1.0 / ((nu**2 + w1**2) * (((omega_euclid - nu) ** 2) + w2**2))
        return float(2.0 * np.mean(np.abs(v0) ** 2 * prop) / (2.0 * math.pi))

    quad_val, _ = quad(integrand, -np.inf, np.inf, limit=120)
    analytic_euclid = float(
        np.mean(np.abs(v0) ** 2 * (w1 + w2) / (w1 * w2 * ((w1 + w2) ** 2 + omega_euclid**2)))
    )
    assert math.isclose(quad_val, analytic_euclid, rel_tol=1e-9)

    # At q = 0, O_h cubic symmetry makes Pi diagonal with 2-fold E_g and 3-fold T_{2g} blocks.
    pi_0, w_cont = free_response_matrix(12, mass, (0, 0, 0), omega=omega_lorentz)
    assert math.isclose(w_cont, 2.0 * mass, rel_tol=1e-12)
    off_diag = pi_0 - np.diag(np.diag(pi_0))
    assert float(np.max(np.abs(off_diag))) < 1e-14
    assert math.isclose(pi_0[0, 0].real, pi_0[1, 1].real, rel_tol=1e-13)
    assert math.isclose(pi_0[2, 2].real, pi_0[3, 3].real, rel_tol=1e-13)
    assert math.isclose(pi_0[2, 2].real, pi_0[4, 4].real, rel_tol=1e-13)
    assert pi_0[2, 2].real > pi_0[0, 0].real


def test_free_control_has_zero_modes_below_continuum_and_roots_annihilate_determinant() -> None:
    modes_free, ev_free, w_cont = solve_collective_modes(16, 0.5, g_e=0.0, g_t=0.0, momentum_index=(1, 0, 0))
    assert modes_free == ()
    assert np.allclose(ev_free, np.ones(5))
    assert w_cont > 1.0

    # At critical couplings, every bound pole found must satisfy det[I - g Pi(omega, q)] == 0.
    run2 = evaluate_lattice_spin2_run(lattice_size=32, mass=0.5, coupling_mode="tuned")
    g_mat = np.diag([run2.g_e, run2.g_e, run2.g_t, run2.g_t, run2.g_t])
    for mode in run2.dispersions["[100]"].modes_step1:
        pi_mat, _ = free_response_matrix(32, 0.5, (1, 0, 0), omega=mode.omega)
        det_val = abs(complex(np.linalg.det(np.eye(5) - g_mat @ pi_mat)))
        assert det_val < 1e-9


def test_fft_static_stability_matches_exact_brillouin_zone_scan() -> None:
    # Verify the 3D FFT all-q B5 scanner against an exhaustive exact-sum scan on L = 8 for both stencils.
    lattice_size = 8
    mass = 0.5
    for stencil in ("central", "forward"):
        pi0, _ = free_response_matrix(lattice_size, mass, (0, 0, 0), omega=0.0, stencil=stencil)
        g_e = 1.0 / float(pi0[0, 0].real)
        g_t = 1.0 / float(pi0[2, 2].real)
        sg = np.sqrt(np.array([g_e, g_e, g_t, g_t, g_t]))

        exact_min = math.inf
        for ix in range(lattice_size):
            for iy in range(lattice_size):
                for iz in range(lattice_size):
                    p_q, _ = free_response_matrix(lattice_size, mass, (ix, iy, iz), omega=0.0, stencil=stencil)
                    m_q = np.eye(5) - sg[:, None] * p_q * sg[None, :]
                    exact_min = min(exact_min, float(np.linalg.eigvalsh(m_q)[0]))

        fft_min, _ = minimum_static_stability_eigenvalue(lattice_size, mass, g_e=g_e, g_t=g_t, stencil=stencil)
        assert math.isclose(fft_min, exact_min, rel_tol=1e-12)
        assert fft_min < -1.0


def test_h07_part_b_gates_converge_across_l16_to_l48_and_controls() -> None:
    conv = run_h07_part_b_convergence(lattice_sizes=(16, 24, 32, 48), mass=0.5)
    for mode_name in ("shared", "tuned"):
        runs = conv[mode_name]
        r32, r48 = runs[-2], runs[-1]
        assert (r32.lattice_size, r48.lattice_size) == (32, 48)
        # Rule 1: every gate verdict must agree across the two largest lattice sizes L = 32 and L = 48.
        assert (
            r32.gate_b1_existence,
            r32.gate_b2_protection,
            r32.gate_b3_polarizations,
            r32.gate_b4_dispersion,
            r32.gate_b5_stability,
            r32.emergent_candidate,
        ) == (
            r48.gate_b1_existence,
            r48.gate_b2_protection,
            r48.gate_b3_polarizations,
            r48.gate_b4_dispersion,
            r48.gate_b5_stability,
            r48.emergent_candidate,
        )
        assert math.isclose(r32.g_e_critical, r48.g_e_critical, rel_tol=1e-5)
        assert math.isclose(r32.g_t_critical, r48.g_t_critical, rel_tol=1e-6)
        assert r48.gate_b1_existence is True
        assert r48.gate_b2_protection is False
        assert r48.gate_b3_polarizations is False
        assert r48.gate_b5_stability is False
        assert r48.emergent_candidate is False
        assert r48.detuned_minus_1pct_min_gap > 0.3
        assert r48.detuned_plus_1pct_min_static_eig < -1e-3
        assert r48.min_static_eigenvalue < -0.5

    shared_48 = conv["shared"][-1]
    tuned_48 = conv["tuned"][-1]
    assert (shared_48.tensor_mode_count_100, shared_48.extra_mode_count_100) == (1, 2)
    assert (tuned_48.tensor_mode_count_100, tuned_48.extra_mode_count_100) == (2, 3)

    # Discretization control (forward difference at L = 24) and mass control (ma = 0.25 at L = 32) also fail B5.
    fwd_24 = evaluate_lattice_spin2_run(lattice_size=24, mass=0.5, coupling_mode="shared", stencil="forward")
    assert fwd_24.gate_b5_stability is False
    assert fwd_24.min_static_eigenvalue < -1.0

    light_32 = evaluate_lattice_spin2_run(lattice_size=32, mass=0.25, coupling_mode="tuned", stencil="central")
    assert light_32.gate_b5_stability is False
    assert (light_32.tensor_mode_count_100, light_32.extra_mode_count_100) == (2, 3)


def test_lattice_spin2_invalid_inputs_raise() -> None:
    with pytest.raises(ValueError):
        free_response_matrix(3, 0.5, (0, 0, 0))
    with pytest.raises(ValueError):
        free_response_matrix(8, 0.0, (0, 0, 0))
    with pytest.raises(ValueError):
        free_response_matrix(8, 0.5, (0, 0, 0), omega=1.0)
    with pytest.raises(ValueError):
        evaluate_lattice_spin2_run(lattice_size=15, mass=0.5)
