"""Tests for H10 non-cubic, icosahedral, and disordered rank-2 gauge geometries."""

from __future__ import annotations

import math

from workbench.bounds import GW_LINEAR_BIREFRINGENCE
from workbench.noncubic_gauge import (
    character_multiplicity_so3,
    count_spin2_quadratic_invariants,
    evaluate_geometry_birefringence,
    evaluate_random_bond_scaling,
)


def test_point_group_spin2_invariants_and_character_multiplicities() -> None:
    assert count_spin2_quadratic_invariants("O") == 2
    assert count_spin2_quadratic_invariants("T") == 2
    assert count_spin2_quadratic_invariants("D6") == 3
    assert count_spin2_quadratic_invariants("I") == 1

    # Cubic O has an l=4 invariant; icosahedral I has NO l=4 invariant and starts at l=6.
    assert [character_multiplicity_so3("O", ell) for ell in (0, 2, 4, 6)] == [1, 0, 1, 1]
    assert [character_multiplicity_so3("I", ell) for ell in (0, 2, 4, 6)] == [1, 0, 0, 1]


def test_periodic_crystals_fail_rank4_birefringence_while_icosahedral_passes() -> None:
    fcc = evaluate_geometry_birefringence("FCC", n_dirs=256)
    bcc = evaluate_geometry_birefringence("BCC", n_dirs=256)
    tet = evaluate_geometry_birefringence("tetrahedral", n_dirs=256)
    hex_g = evaluate_geometry_birefringence("hexagonal", n_dirs=256)
    ico = evaluate_geometry_birefringence("icosahedral", n_dirs=256)

    for res in (fcc, bcc, tet, hex_g):
        assert res.max_biref_rank4 > 0.3
        assert res.gate_g10_2_rank4_isotropic is False

    # Icosahedral eliminates l=4 anisotropy to machine precision (< 1e-14) across all of S^2.
    assert ico.max_biref_rank4 <= GW_LINEAR_BIREFRINGENCE.limit_value
    assert ico.rank4_iso_residual < 1e-14
    assert ico.gate_g10_2_rank4_isotropic is True

    # At rank-6 (l=6, leading order in 6-index k_m k_n h_ij h_kl operators), icosahedral breaks isotropy sharply.
    assert ico.max_biref_rank6 > 1.0
    assert ico.gate_g10_3_rank6_isotropic is False


def test_rank6_isotropic_reference_value_and_single_shell_symmetries() -> None:
    import numpy as np

    from workbench.noncubic_gauge import _tt_polarization_frames, bond_shell_directions

    # Exact isotropic limit of M^(6) = e^a T6 k k e^b is (2/105) I_2; verify against random uniform shell.
    rng = np.random.default_rng(7)
    u = rng.normal(size=(80_000, 3))
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    ep = np.diag([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    ep_u = np.einsum("ni,ij,nj->n", u, ep, u)
    assert math.isclose(float(np.mean((ep_u**2) * (u[:, 2] ** 2))), 2.0 / 105.0, rel_tol=2e-2)

    # BCC and tetrahedral share the exact same inversion-even rank-4 tensor T4.
    bcc_b = bond_shell_directions("BCC")
    tet_b = bond_shell_directions("tetrahedral")
    t4_bcc = np.einsum("ni,nj,nk,nl->ijkl", bcc_b, bcc_b, bcc_b, bcc_b) / len(bcc_b)
    t4_tet = np.einsum("ni,nj,nk,nl->ijkl", tet_b, tet_b, tet_b, tet_b) / len(tet_b)
    assert np.allclose(t4_bcc, t4_tet, atol=1e-15)

    # Hexagonal is exact C_6-degenerate along [001].
    hex_b = bond_shell_directions("hexagonal")
    t4_hex = np.einsum("ni,nj,nk,nl->ijkl", hex_b, hex_b, hex_b, hex_b) / len(hex_b)
    f_z = _tt_polarization_frames(np.array([[0.0, 0.0, 1.0]]))[0]
    m_z = np.einsum("aij,ijkl,bkl->ab", f_z, t4_hex, f_z)
    ev_z = np.linalg.eigvalsh(m_z)
    assert math.isclose(float(ev_z[0]), float(ev_z[1]), rel_tol=1e-12)


def test_random_bond_network_decays_as_inverse_sqrt_n() -> None:
    scaling = evaluate_random_bond_scaling(
        bond_counts=(12, 32, 128, 512, 2048),
        n_trials=32,
        n_dirs=128,
        seed=42,
    )
    # Ensemble mean of max rank-4 fractional split decays close to N^(-1/2).
    assert math.isclose(scaling.log_log_slope, -0.5, abs_tol=0.08)
    assert scaling.mean_max_biref[-1] < scaling.mean_max_biref[0]
    # Finite-sample variance stays strictly positive (disorder is statistical, not exact SO(3)).
    assert all(std > 0.0 for std in scaling.std_max_biref)
