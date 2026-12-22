"""Analytical and numerical tests for Wall 2 PPN lensing, sonic horizon, and BEC backreaction."""

import math
import numpy as np
import pytest

from workbench.gravity import (
    bec_yukawa_potential,
    ppn_light_deflection_arcsec,
    simulate_1d_sonic_horizon,
    trace_weak_field_ray,
)


def test_ppn_solar_limb_light_deflection_exact_cases() -> None:
    gr = ppn_light_deflection_arcsec(1.0)
    static_acoustic = ppn_light_deflection_arcsec(0.0)
    nordstrom = ppn_light_deflection_arcsec(-1.0)

    assert math.isclose(gr, 1.7512, rel_tol=1e-3)
    assert math.isclose(static_acoustic, 0.5 * gr, rel_tol=1e-12)
    assert math.isclose(nordstrom, 0.0, abs_tol=1e-15)

    with pytest.raises(ValueError):
        ppn_light_deflection_arcsec(1.0, gm_over_c2_m=0.0)
    with pytest.raises(ValueError):
        ppn_light_deflection_arcsec(1.0, impact_param_m=-1.0)


@pytest.mark.parametrize("gamma_ppn", [-1.0, 0.0, 1.0])
def test_weak_field_ray_tracer_matches_analytic_deflection(gamma_ppn: float) -> None:
    # Weak-field regime (r_g / b = 0.002) keeps O((r_g/b)^2) second-order terms well under 1%.
    r_g = 1.0
    impact_param = 500.0
    res = trace_weak_field_ray(gamma_ppn=gamma_ppn, impact_param=impact_param, r_g=r_g)
    expected_rad = ((1.0 + gamma_ppn) / 2.0) * (4.0 * r_g / impact_param)
    if expected_rad == 0.0:
        assert abs(res.deflection_rad) < 1e-12
    else:
        assert math.isclose(res.deflection_rad, expected_rad, rel_tol=0.01)


def test_weak_field_ray_tracer_rejects_strong_field_or_short_span() -> None:
    with pytest.raises(ValueError):
        trace_weak_field_ray(gamma_ppn=1.0, impact_param=10.0, r_g=1.0)  # r_g / b = 0.1 > 0.05
    with pytest.raises(ValueError):
        trace_weak_field_ray(gamma_ppn=1.0, impact_param=100.0, r_g=1.0, x_span=500.0)  # < 20*b


def test_1d_sonic_horizon_cfl_guard_raises() -> None:
    # With alpha=0.8 and c_s=1.0, |v|_max = 1.8 so c_s + |v|_max = 2.8; dt=0.25 gives nu=0.7 > 0.5.
    with pytest.raises(ValueError):
        simulate_1d_sonic_horizon(
            n_sites=200,
            steps=50,
            dt=0.25,
            x_h=100.0,
            width=12.0,
            pulse_x0=120.0,
            alpha=0.8,
        )
    with pytest.raises(ValueError):
        simulate_1d_sonic_horizon(
            n_sites=200,
            steps=50,
            dt=0.1,
            x_h=100.0,
            width=12.0,
            pulse_x0=120.0,
            alpha=1.2,
        )


def test_1d_sonic_horizon_outside_escapes_and_inside_traps() -> None:
    outside = simulate_1d_sonic_horizon(
        n_sites=220,
        steps=360,
        dt=0.12,
        x_h=110.0,
        width=12.0,
        pulse_x0=128.0,
        alpha=0.8,
    )
    inside = simulate_1d_sonic_horizon(
        n_sites=220,
        steps=360,
        dt=0.12,
        x_h=110.0,
        width=12.0,
        pulse_x0=92.0,
        alpha=0.8,
    )
    assert outside.escaped is True
    assert outside.centroid_final - outside.centroid_initial > 15.0
    assert inside.escaped is False
    assert inside.centroid_final - inside.centroid_initial < -15.0


def test_bec_yukawa_potential_screens_exponentially() -> None:
    r = np.array([0.5, 2.0, 10.0, 20.0])
    xi = 2.0
    phi_y, phi_n = bec_yukawa_potential(r, healing_length=xi, g_eff=1.0)
    ratios = phi_y / phi_n
    assert np.allclose(ratios, np.exp(-r / xi), rtol=1e-12)
    assert ratios[-1] < 1e-4

    with pytest.raises(ValueError):
        bec_yukawa_potential(np.array([0.0, 1.0]), healing_length=1.0)
    with pytest.raises(ValueError):
        bec_yukawa_potential(np.array([1.0, 2.0]), healing_length=-1.0)
