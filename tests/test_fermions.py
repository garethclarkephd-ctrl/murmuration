"""Unit tests for Wall 3 lattice fermion doubling, domain-wall, and SMG models."""

import math
import numpy as np
import pytest

from workbench.fermions import (
    MIRROR_DOUBLETS_PER_GENERATION,
    check_u1y_cubic_anomaly,
    count_naive_doublers,
    domain_wall_chiral_index,
    evaluate_yukawa_mirror_oblique_s,
    kaplan_domain_wall_spectrum,
    naive_dirac_dispersion,
    smg_fidkowski_kitaev_gap,
    wilson_dirac_chern_number,
)


def test_naive_doublers_count_and_zero_net_chirality() -> None:
    assert count_naive_doublers(1) == 2
    assert count_naive_doublers(3) == 8
    assert count_naive_doublers(4) == 16

    k = np.linspace(-math.pi, math.pi, 401)
    res = naive_dirac_dispersion(k, mass=0.0, spacing=1.0)
    assert res.doubler_count == 2
    assert res.net_chirality == 0
    assert len(res.zero_crossings_k) == 2
    assert np.isclose(res.energy_plus[len(k) // 2], 0.0, atol=1e-12)
    assert np.isclose(res.energy_plus[0], 0.0, atol=1e-12)


def test_kaplan_domain_wall_exponential_splitting_and_localization() -> None:
    small = kaplan_domain_wall_spectrum(k_perp=0.0, n_fifth=12, m0=0.8, wilson_r=1.0)
    large = kaplan_domain_wall_spectrum(k_perp=0.0, n_fifth=36, m0=0.8, wilson_r=1.0)

    assert small.zero_mode_splitting > large.zero_mode_splitting
    assert large.zero_mode_splitting < 1e-4
    assert large.wall_localization_ratio > 5.0
    # The spectrum is defined across the whole window, even where the walls are too close to resolve an index.
    for m0 in (0.05, 1.95):
        assert kaplan_domain_wall_spectrum(k_perp=0.0, n_fifth=24, m0=m0).zero_mode_splitting >= 0.0


@pytest.mark.parametrize(
    ("mass", "wilson_r", "expected"),
    [
        (0.02, 1.0, 0),
        (-0.02, 1.0, 1),
        (-1.98, 1.0, 1),
        (-2.02, 1.0, -1),
        (-3.98, 1.0, -1),
        (-4.02, 1.0, 0),
        (-0.5, 100.0, 1),     # large r: narrow k_0 = sqrt(2|m|/r) = 0.10 sign-flip ring
        (-300.0, 100.0, -1),  # large r: second topological window (-4r, -2r)
        (-0.004, 0.004, 1),   # small r: midpoint m/r = -1 of (-2r, 0)
    ],
)
def test_chern_number_near_phase_boundaries(mass: float, wilson_r: float, expected: int) -> None:
    assert wilson_dirac_chern_number(mass, wilson_r=wilson_r) == expected


def test_chern_number_rejects_unresolvable_inputs() -> None:
    with pytest.raises(ValueError):
        wilson_dirac_chern_number(-2.0)
    with pytest.raises(ValueError):
        wilson_dirac_chern_number(-0.05, wilson_r=100.0)
    with pytest.raises(ValueError):
        wilson_dirac_chern_number(0.8, wilson_r=0.0)


@pytest.mark.parametrize(
    ("m_first", "m_second", "expected"),
    [
        (-0.8, 0.8, 1),    # kink inside the topological window
        (0.8, -0.8, -1),   # reversed kink flips the chirality
        (0.8, 0.8, 0),     # no kink, trivial bulk
        (-0.8, -0.8, 0),   # no kink, topological bulk
        (-3.2, 0.8, -1),   # next window: only the k = pi doubler pair survives, with opposite sign
        (-5.0, 0.8, 0),    # mass beyond every window
    ],
)
def test_domain_wall_index_matches_bulk_topology(m_first: float, m_second: float, expected: int) -> None:
    res = domain_wall_chiral_index(m_first, m_second, n_fifth=24, wilson_r=1.0)
    assert res.boundary_index == expected
    assert res.bulk_index == expected
    assert abs(res.boundary_index_raw - expected) < 1e-2
    # The opposite wall carries the opposite chirality, so the closed system still obeys Nielsen-Ninomiya.
    assert abs(res.boundary_index_raw + res.antiwall_index_raw) < 1e-9


def test_fermions_invalid_inputs_raise() -> None:
    k = np.linspace(-math.pi, math.pi, 21)
    with pytest.raises(ValueError):
        count_naive_doublers(0)
    with pytest.raises(ValueError):
        naive_dirac_dispersion(k, spacing=0.0)
    with pytest.raises(ValueError):
        kaplan_domain_wall_spectrum(0.0, n_fifth=2)
    with pytest.raises(ValueError):
        kaplan_domain_wall_spectrum(0.0, n_fifth=16, m0=2.2, wilson_r=1.0)
    with pytest.raises(ValueError):
        smg_fidkowski_kitaev_gap(-0.1)
    with pytest.raises(ValueError):
        domain_wall_chiral_index(-0.8, 0.8, n_fifth=10)
    with pytest.raises(ValueError, match="not resolved"):
        domain_wall_chiral_index(-0.02, 0.02, n_fifth=24)
    with pytest.raises(ValueError):
        evaluate_yukawa_mirror_oblique_s(-1)


def test_smg_gap_and_yukawa_mirror_oblique_s() -> None:
    weak = smg_fidkowski_kitaev_gap(coupling_g=0.5, critical_g=1.0, n_flavors=8)
    assert weak.gap == 0.0
    assert weak.is_gapped is False
    assert weak.delta_n_nu == 0.0

    strong = smg_fidkowski_kitaev_gap(coupling_g=1.8, critical_g=1.0, n_flavors=8)
    assert strong.gap > 0.0
    assert strong.is_gapped is True
    assert strong.delta_oblique_s == 0.0
    assert strong.delta_n_nu == 0.0

    s_mirror = evaluate_yukawa_mirror_oblique_s(n_doublets=12)
    assert math.isclose(s_mirror, 12.0 / (6.0 * math.pi), rel_tol=1e-12)
    assert s_mirror > 0.23

    # One generation is N_c = 3 quark doublets plus one lepton doublet, so 12 doublets is three.
    # It sits marginally below the PDG 2024 free-U 2-sigma bound (0.23), while three generations fail by 2.77x.
    assert MIRROR_DOUBLETS_PER_GENERATION == 4
    s_one = evaluate_yukawa_mirror_oblique_s(n_doublets=MIRROR_DOUBLETS_PER_GENERATION)
    assert math.isclose(3.0 * s_one, s_mirror, rel_tol=1e-12)
    assert s_one < 0.23


def test_standard_model_u1y_cubic_anomaly_cancels() -> None:
    # One generation of left-handed Weyl fermions: (multiplicity, Y)
    sm_gen = [
        (6, 1.0 / 6.0),     # Q_L (3 colours x 2 weak)
        (3, -2.0 / 3.0),    # u_R^c
        (3, 1.0 / 3.0),     # d_R^c
        (2, -1.0 / 2.0),    # L_L
        (1, 1.0),           # e_R^c
    ]
    assert math.isclose(check_u1y_cubic_anomaly(sm_gen), 0.0, abs_tol=1e-12)

    broken = [(1, 1.0)]
    assert math.isclose(check_u1y_cubic_anomaly(broken), 1.0, rel_tol=1e-12)
