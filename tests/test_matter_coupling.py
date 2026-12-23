"""Tests for H09 matter coupling, static potentials, GW170817 speed, and MICROSCOPE WEP."""

from __future__ import annotations

import math

import pytest

from workbench.bounds import GW170817_SPEED, WEP_MICROSCOPE_ETA
from workbench.matter_coupling import (
    TI_PT_NEUTRON_FRACTION_DIFF,
    compute_lattice_static_potential,
    evaluate_h09_matter_coupling,
    microscope_eotvos_eta,
    required_coupling_universality,
)


def test_wep_microscope_bound_matches_touboul_2022() -> None:
    # Touboul et al. (2022): eta = [-1.5 +- 2.3 (stat) +- 1.5 (syst)]e-15; conservative 2-sigma cap = 7.0e-15.
    sigma_comb = math.hypot(2.3e-15, 1.5e-15)
    assert math.isclose(1.5e-15 + 2.0 * sigma_comb, 7.0e-15, rel_tol=0.01)
    assert WEP_MICROSCOPE_ETA.limit_value == 7.0e-15
    assert "Touboul" in WEP_MICROSCOPE_ETA.source
    assert "129, 121102" in WEP_MICROSCOPE_ETA.source


def test_lattice_static_potentials_distinguish_confining_m1_from_newtonian_gr() -> None:
    gr_32 = compute_lattice_static_potential("GR", lattice_size=32)
    gr_48 = compute_lattice_static_potential("GR", lattice_size=48)
    m1_32 = compute_lattice_static_potential("M1", lattice_size=32)
    m1_48 = compute_lattice_static_potential("M1", lattice_size=48)
    m2_32 = compute_lattice_static_potential("M2", lattice_size=32)

    # GR / Newtonian 1/k^2 converges toward p = -1.00.
    assert abs(gr_32.exponent_p + 1.0) < 0.05
    assert abs(gr_48.exponent_p + 1.0) < 0.03
    assert abs(gr_48.exponent_p + 1.0) < abs(gr_32.exponent_p + 1.0)

    # M1 scalar-charge 1/k^4 is linearly confining: V(0) - V(r) ~ A*r with A -> 1/(8*pi).
    exact_slope = 1.0 / (8.0 * math.pi)
    assert m1_32.exponent_p > 0.75
    assert abs(m1_48.continuum_coefficient - exact_slope) < abs(m1_32.continuum_coefficient - exact_slope)
    assert math.isclose(m1_48.continuum_coefficient, exact_slope, rel_tol=0.06)

    # M2 vector-charge couples to momentum density T_{0j}, yielding zero static force between rest masses (T_{0j}=0).
    assert m2_32.rest_mass_coupling_nonzero is False
    assert m2_32.exponent_p is None


def test_microscope_eotvos_formula_and_threshold() -> None:
    assert math.isclose(TI_PT_NEUTRON_FRACTION_DIFF, 0.0598, rel_tol=0.01)
    assert microscope_eotvos_eta(0.0) == 0.0
    assert math.isclose(microscope_eotvos_eta(0.1), 0.1 * TI_PT_NEUTRON_FRACTION_DIFF, rel_tol=1e-12)

    max_delta_g = required_coupling_universality(WEP_MICROSCOPE_ETA.limit_value)
    assert math.isclose(microscope_eotvos_eta(max_delta_g), WEP_MICROSCOPE_ETA.limit_value, rel_tol=1e-12)
    assert 1.0e-13 < max_delta_g < 1.3e-13

    with pytest.raises(ValueError):
        required_coupling_universality(-1.0)


def test_h09_suite_gate_verdicts() -> None:
    m1 = evaluate_h09_matter_coupling("M1", lattice_size=32, bare_speed_split=0.1, bare_coupling_split=0.1)
    m2 = evaluate_h09_matter_coupling("M2", lattice_size=32, bare_speed_split=0.1, bare_coupling_split=0.1)
    gr = evaluate_h09_matter_coupling("GR", lattice_size=32, bare_speed_split=0.0, bare_coupling_split=0.0)

    # M1 fails Newtonian potential, GW170817_SPEED (photon-only QED frozen at m_e -> 0.0923), and MICROSCOPE WEP.
    assert m1.gate_mg1_potential is False
    assert math.isclose(m1.speed_split_ir, 0.0923, rel_tol=1e-2)
    assert m1.speed_split_ir > GW170817_SPEED.limit_value
    assert m1.gate_mg2_speed is False
    assert m1.eotvos_eta > WEP_MICROSCOPE_ETA.limit_value
    assert m1.gate_mg3_wep is False

    # M2 has no monopole rest-mass attraction (T_{00} uncoupled).
    assert m2.gate_mg1_potential is False
    assert m2.gate_mg2_speed is False
    assert m2.gate_mg3_wep is False

    # GR control passes all four gates as reference.
    assert gr.gate_mg1_potential is True
    assert gr.gate_mg2_speed is True
    assert gr.gate_mg3_wep is True
    assert gr.gate_mg4_cassini is True
