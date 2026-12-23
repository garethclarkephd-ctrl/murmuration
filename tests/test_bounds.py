"""Unit tests for astrophysical Lorentz-invariance violation bounds."""

import math
import pytest

from workbench.bounds import (
    CASSINI_PPN_GAMMA,
    CHIRAL_GAUGE_ANOMALY_U1Y3,
    CRAB_CHERENKOV_1P4PEV,
    E_PL_GEV,
    EW_OBLIQUE_S,
    GM_SUN_OVER_C2_M,
    GRB_LIV_N1,
    GRB_LIV_N2,
    GW170817_SPEED,
    GW_EXTRA_POLARIZATIONS,
    GW_TENSOR_POLARIZATIONS,
    INDUCED_G_SIGN,
    LEP_SYNCHROTRON,
    M_E_GEV,
    NET_CHIRAL_INDEX,
    RHO_VAC_OBS_GEV4,
    R_SUN_M,
    VACUUM_ENERGY,
    VLBI_SOLAR_DEFLECTION,
    Z_POLE_N_NU,
    evaluate_lower_bound,
    evaluate_upper_bound,
    vacuum_cherenkov_bound,
)


def test_crab_cherenkov_matches_analytic_formula() -> None:
    energy_gev = 1.4e6
    expected = (M_E_GEV**2) / (2.0 * energy_gev**2)
    computed = vacuum_cherenkov_bound(energy_gev)
    assert math.isclose(computed, expected, rel_tol=1e-12)
    assert math.isclose(CRAB_CHERENKOV_1P4PEV.limit_value, expected, rel_tol=1e-12)
    assert math.isclose(computed, 6.66122e-20, rel_tol=1e-4)


def test_bounds_pass_fail_open_classification() -> None:
    res_pass = evaluate_upper_bound("H02-strong", CRAB_CHERENKOV_1P4PEV, 1.0e-21)
    assert res_pass.status == "pass"
    assert res_pass.ratio is not None and res_pass.ratio < 1.0

    res_fail = evaluate_upper_bound("H02-qed", LEP_SYNCHROTRON, 0.08)
    assert res_fail.status == "fail"
    assert res_fail.ratio is not None and res_fail.ratio > 1.0

    res_open = evaluate_upper_bound("H02-tbd", LEP_SYNCHROTRON, None)
    assert res_open.status == "open"
    assert res_open.ratio is None

    res_low_pass = evaluate_lower_bound("H01-sym", GRB_LIV_N2, 1.22e19)
    assert res_low_pass.status == "pass"
    assert res_low_pass.ratio is not None and res_low_pass.ratio > 1.0

    res_low_fail = evaluate_lower_bound("H01-broken", GRB_LIV_N1, 1.0e14)
    assert res_low_fail.status == "fail"
    assert res_low_fail.ratio is not None and res_low_fail.ratio < 1.0


def test_wall1_limits_match_published_values() -> None:
    # LHAASO GRB 221009A (arXiv:2402.06009): E_QG,1 > 10 E_Pl and E_QG,2 > 6e-8 E_Pl at 95% CL.
    assert math.isclose(GRB_LIV_N1.limit_value, 10.0 * E_PL_GEV, rel_tol=1e-12)
    assert math.isclose(GRB_LIV_N2.limit_value, 6.0e-8 * E_PL_GEV, rel_tol=1e-12)
    # Altschul 2009 (arXiv:0905.4346): |kappa_tr - (4/3) c_00| < 5e-15.
    assert math.isclose(LEP_SYNCHROTRON.limit_value, 5.0e-15, rel_tol=1e-12)
    # Fermi GRB 090510 (Abdo et al. 2009, Nature 462, 331): E_QG,1 > 1.2 E_Pl.
    from workbench.bounds import GRB_LIV_N1_CONSERVATIVE
    assert math.isclose(GRB_LIV_N1_CONSERVATIVE.limit_value, 1.2 * E_PL_GEV, rel_tol=1e-12)


def test_non_positive_energy_raises() -> None:
    with pytest.raises(ValueError):
        vacuum_cherenkov_bound(0.0)
    with pytest.raises(ValueError):
        vacuum_cherenkov_bound(-100.0)


def test_wall2_ppn_and_gw_bounds_values_and_scoring() -> None:
    assert math.isclose(GM_SUN_OVER_C2_M, 1476.625038, rel_tol=1e-9)
    assert math.isclose(R_SUN_M, 6.957e8, rel_tol=1e-9)
    assert math.isclose(CASSINI_PPN_GAMMA.limit_value, 2.3e-5, rel_tol=1e-12)
    assert math.isclose(VLBI_SOLAR_DEFLECTION.limit_value, 1.2e-4, rel_tol=1e-12)
    assert math.isclose(GW170817_SPEED.limit_value, 3.0e-15, rel_tol=1e-12)
    assert math.isclose(GW_TENSOR_POLARIZATIONS.limit_value, 2.0, rel_tol=1e-12)

    assert evaluate_upper_bound("H03-static-acoustic", CASSINI_PPN_GAMMA, 1.0).status == "fail"
    assert evaluate_upper_bound("H03-einstein-gr", CASSINI_PPN_GAMMA, 0.0).status == "pass"
    assert evaluate_lower_bound("H04-scalar-bec", GW_TENSOR_POLARIZATIONS, 0.0).status == "fail"
    assert evaluate_lower_bound("H04-spin2-gr", GW_TENSOR_POLARIZATIONS, 2.0).status == "pass"
    assert evaluate_upper_bound("H04-spin2-gr", GW170817_SPEED, 0.0).status == "pass"


def test_wall3_electroweak_and_anomaly_bounds_values_and_scoring() -> None:
    # PDG 2024 / Janot & Jadach (2020): N_nu = 2.9963 +/- 0.0074 -> one-sided 2-sigma extra species = +0.0111.
    assert math.isclose(Z_POLE_N_NU.limit_value, (2.9963 + 2 * 0.0074) - 3.0, rel_tol=1e-9)
    # PDG 2024 free-U oblique fit: S = 0.03 +/- 0.10 -> 2-sigma upper limit 0.23.
    assert math.isclose(EW_OBLIQUE_S.limit_value, 0.23, rel_tol=1e-12)
    assert math.isclose(CHIRAL_GAUGE_ANOMALY_U1Y3.limit_value, 1e-12, rel_tol=1e-12)
    assert math.isclose(NET_CHIRAL_INDEX.limit_value, 1.0, rel_tol=1e-12)

    assert evaluate_lower_bound("H05-naive-lattice", NET_CHIRAL_INDEX, 0.0).status == "fail"
    assert evaluate_lower_bound("H05-domain-wall", NET_CHIRAL_INDEX, 1.0).status == "pass"
    assert evaluate_upper_bound("H06-yukawa-mirror", EW_OBLIQUE_S, 12.0 / (6.0 * math.pi)).status == "fail"
    assert evaluate_upper_bound("H06-smg-gap", EW_OBLIQUE_S, 0.0).status == "pass"
    assert evaluate_upper_bound("H06-smg-gap", Z_POLE_N_NU, 0.0).status == "pass"
    assert evaluate_upper_bound("H05-domain-wall", CHIRAL_GAUGE_ANOMALY_U1Y3, 0.0).status == "pass"


def test_h07_induced_gravity_bounds_values_and_scoring() -> None:
    # Planck 2018 VI (H_0 = 67.36 km/s/Mpc, Omega_Lambda = 0.6847): rho_Lambda = 2.5152e-47 GeV^4.
    assert math.isclose(RHO_VAC_OBS_GEV4, 2.5152e-47, rel_tol=1e-4)
    assert math.isclose(VACUUM_ENERGY.limit_value, RHO_VAC_OBS_GEV4, rel_tol=1e-12)
    assert math.isclose(INDUCED_G_SIGN.limit_value, 1.0, rel_tol=1e-12)

    assert evaluate_lower_bound("H07-induced-gravity", INDUCED_G_SIGN, 1.0).status == "pass"
    assert evaluate_lower_bound("H07-induced-gravity", INDUCED_G_SIGN, -1.0).status == "fail"
    assert evaluate_upper_bound("H07-induced-gravity", VACUUM_ENERGY, 3.1e78).status == "fail"

    # Zero upper bound (GW_EXTRA_POLARIZATIONS) must score cleanly without division by zero.
    assert GW_EXTRA_POLARIZATIONS.limit_value == 0.0
    extra_pass = evaluate_upper_bound("H04-spin2-gr", GW_EXTRA_POLARIZATIONS, 0.0)
    assert extra_pass.status == "pass"
    assert extra_pass.ratio == 0.0
    extra_fail = evaluate_upper_bound("H07-lattice-spin2-tuned", GW_EXTRA_POLARIZATIONS, 3.0)
    assert extra_fail.status == "fail"
    assert extra_fail.ratio is not None and math.isinf(extra_fail.ratio)
