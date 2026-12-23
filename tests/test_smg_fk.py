"""Exact-diagonalisation tests of the 1+1D Fidkowski-Kitaev 8-Majorana SMG model."""

# new-file: covers the new workbench/smg_fk.py module; test_fermions.py is outside this change's scope.

from itertools import combinations

import numpy as np
import pytest

from workbench.smg_fk import (
    FK_W_TERMS,
    FkSmgSummary,
    build_fk_0d_hamiltonian,
    build_fk_chain_hamiltonian,
    evaluate_cluster_symmetry,
    evaluate_fk_0d,
    evaluate_fk_chain_point,
    evaluate_fk_chain_sweep,
    evaluate_smg_ed_summary,
    fk_time_reversal_unitary,
    solve_free_chain,
)


@pytest.fixture(scope="module")
def summary() -> FkSmgSummary:
    return evaluate_smg_ed_summary()


def test_w_terms_are_the_fourteen_words_of_the_extended_hamming_code() -> None:
    words = [set(indices) for _, indices in FK_W_TERMS]
    assert len({frozenset(word) for word in words}) == 14
    # Even overlaps make all 14 quartics commute, which is what fixes W's integer spectrum.
    assert all(len(a & b) in (0, 2) for a, b in combinations(words, 2))


def test_free_cluster_is_sixteen_fold_and_allows_a_condensate(summary: FkSmgSummary) -> None:
    free = summary.free_cluster
    assert free.degeneracy == 16
    assert free.gap == 0.0
    assert free.max_bilinear == pytest.approx(1.0)


def test_interacting_cluster_has_unique_symmetric_gapped_ground_state(summary: FkSmgSummary) -> None:
    res = summary.interacting_cluster
    levels, counts = np.unique(np.round(res.energies, 9), return_counts=True)
    assert levels.tolist() == [-14.0, 0.0, 2.0]
    assert counts.tolist() == [1, 8, 7]
    assert res.degeneracy == 1
    assert res.gap == pytest.approx(14.0)
    assert res.max_bilinear < 1e-12  # all 28 i c_a c_b
    assert res.hermiticity_residual < 1e-12
    assert res.parity_commutator < 1e-12
    assert res.time_reversal_residual < 1e-12
    assert res.time_reversal_square == 1
    assert res.so7_dimension == 21
    assert res.so7_commutator < 1e-12
    assert res.fk_singlet_overlap == pytest.approx(1.0)


def test_wrong_sign_of_w_leaves_a_seven_fold_ground_state() -> None:
    res = evaluate_fk_0d(-1.0)
    assert res.degeneracy == 7
    assert res.gap == pytest.approx(2.0)
    np.testing.assert_allclose(build_fk_0d_hamiltonian(-1.0), -build_fk_0d_hamiltonian(1.0))


@pytest.mark.parametrize("n_majoranas", [2, 4, 6, 8])
def test_time_reversal_fixes_every_majorana(n_majoranas: int) -> None:
    unitary = fk_time_reversal_unitary(n_majoranas)
    np.testing.assert_allclose(unitary @ unitary.conj().T, np.eye(1 << (n_majoranas // 2)), atol=1e-12)


def test_eight_is_the_first_count_with_a_unique_symmetric_ground_state(summary: FkSmgSummary) -> None:
    table = {
        s.n_majoranas: (s.time_reversal_square, s.time_reversal_parity_sign, s.min_ground_degeneracy)
        for s in summary.cluster_symmetries
    }
    # (T^2, T P T^-1 / P, smallest degeneracy): n = 4 is a Kramers doublet, n = 2 and 6 pair the parities.
    assert table == {2: (1, -1, 2), 4: (-1, 1, 2), 6: (-1, -1, 2), 8: (1, 1, 1)}
    assert all(s.bilinear_time_reversal_sign == -1 for s in summary.cluster_symmetries)


def test_bulk_bond_stays_gapped_and_symmetric_across_the_sweep(summary: FkSmgSummary) -> None:
    sweep = summary.bulk_sweep
    assert sweep[0].w == 0.0
    assert sweep[0].gap == pytest.approx(2.0)
    assert sweep[0].max_hopping_bilinear == pytest.approx(1.0)
    assert summary.min_bulk_gap_over_t == pytest.approx(2.0)
    for point in sweep:
        assert point.degeneracy == 1
        assert point.max_onsite_bilinear < 1e-10
        assert point.max_forbidden_bilinear < 1e-10
        assert point.hermiticity_residual < 1e-12
        assert point.parity_commutator < 1e-12
        assert point.time_reversal_residual == 0.0
    # The free bond energy fades as the on-site interaction takes over.
    hopping = [point.max_hopping_bilinear for point in sweep]
    assert hopping == sorted(hopping, reverse=True)
    assert hopping[-1] < 0.02


def test_bulk_gap_stays_open_on_the_fidkowski_kitaev_path() -> None:
    gaps = []
    for s in np.linspace(0.0, 1.0, 21):
        levels = np.linalg.eigvalsh(build_fk_chain_hamiltonian(2, 1.0 - s, 0.0, float(s)).toarray())
        gaps.append(levels[1] - levels[0])
    assert min(gaps) > 1.8


def test_edge_clusters_are_gapped_by_any_positive_w(summary: FkSmgSummary) -> None:
    free, *interacting = summary.edge_sweep
    assert free.degeneracy == 256  # 16 unpaired Majoranas
    assert free.max_forbidden_bilinear == pytest.approx(1.0)
    for point in interacting:
        assert point.degeneracy == 1
        assert point.gap == pytest.approx(14.0 * point.w)
        assert point.max_forbidden_bilinear < 1e-10
        assert point.max_hopping_bilinear < 1e-10


def test_coupled_chain_open_has_edge_modes_and_periodic_does_not(summary: FkSmgSummary) -> None:
    assert summary.coupled_open_free.zero_modes_per_flavor == 2
    assert summary.coupled_open_free.degeneracy == 256
    assert summary.coupled_periodic_free.degeneracy == 1
    assert summary.coupled_periodic_free.gap == pytest.approx(2.0)
    for point in (summary.coupled_open, summary.coupled_periodic):
        assert point.n_sites == 4
        assert point.degeneracy == 1
        assert point.gap > 6.0
        assert point.max_onsite_bilinear < 1e-6
        assert point.max_forbidden_bilinear < 1e-6
        assert point.parity_commutator == 0.0
        assert point.time_reversal_residual == 0.0


def test_free_chain_solution_matches_exact_diagonalisation(summary: FkSmgSummary) -> None:
    for t_intra, exact in ((1.0, summary.bulk_sweep[0]), (0.0, summary.edge_sweep[0])):
        free = solve_free_chain(2, t_intra, 0.0)
        assert exact.w == 0.0
        assert exact.degeneracy == free.degeneracy
        assert exact.ground_energy == pytest.approx(free.ground_energy)
        assert exact.gap == pytest.approx(free.gap)


def test_summary_is_scoped_to_one_plus_one_dimensions(summary: FkSmgSummary) -> None:
    assert summary.spacetime_dimension == "1+1D"
    assert summary.computes_ew_oblique_s is False
    assert summary.computes_z_pole_n_nu is False


def test_invalid_inputs_raise() -> None:
    with pytest.raises(ValueError):
        build_fk_chain_hamiltonian(3)
    with pytest.raises(ValueError):
        build_fk_chain_hamiltonian(6)
    with pytest.raises(ValueError):
        build_fk_chain_hamiltonian(2, boundary="twisted")
    with pytest.raises(ValueError):
        evaluate_fk_chain_point(4, 0.0, 1.0, 0.0)
    with pytest.raises(ValueError):
        evaluate_fk_chain_sweep((-0.1,))
    with pytest.raises(ValueError):
        evaluate_cluster_symmetry(10)
