"""Unit tests for Wall 3 lattice fermion doubling, domain-wall, and SMG models."""

import math
import numpy as np
import pytest

from workbench.fermions import (
    MIRROR_DOUBLETS_PER_GENERATION,
    check_u1y_cubic_anomaly,
    count_naive_doublers,
    evaluate_yukawa_mirror_oblique_s,
    kaplan_domain_wall_spectrum,
    naive_dirac_dispersion,
    smg_fidkowski_kitaev_gap,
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
    assert large.single_wall_chiral_index == 1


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
    assert s_mirror > 0.18

    # One generation is N_c = 3 quark doublets plus one lepton doublet, so 12 doublets is three.
    assert MIRROR_DOUBLETS_PER_GENERATION == 4
    s_one = evaluate_yukawa_mirror_oblique_s(n_doublets=MIRROR_DOUBLETS_PER_GENERATION)
    assert math.isclose(3.0 * s_one, s_mirror, rel_tol=1e-12)
    assert s_one > 0.18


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
