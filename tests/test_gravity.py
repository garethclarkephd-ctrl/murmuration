"""Analytical and numerical tests for Wall 2 PPN lensing, sonic horizon, and BEC backreaction."""

import math
import numpy as np
import pytest
from scipy.integrate import quad

from workbench.bounds import E_PL_GEV, RHO_VAC_OBS_GEV4
from workbench.gravity import (
    SINGLE_SCALAR_CONTENT,
    SM_NO_NU_R_CONTENT,
    SM_WITH_3NU_R_CONTENT,
    MatterFieldContent,
    bec_yukawa_potential,
    evaluate_sakharov_induced_gravity,
    heat_kernel_curvature_weights,
    ppn_light_deflection_arcsec,
    run_h07_part_a_sweep,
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


def test_heat_kernel_weights_and_proper_time_integrals_from_traces() -> None:
    # Derive 1/G and rho_vac weights from 4D Seeley-DeWitt traces tr(R/6 * I - E) on a test manifold with curvature R.
    scalar_curvature = 2.4
    ricci_diag = np.array([0.3, 0.5, 0.7, 0.9])  # Tr(R^mu_nu) = R = 2.4

    # 1. Minimally coupled real scalar: Delta = -nabla^2, bundle rank 1, E = 0, bosonic loop sign +1.
    a1_scalar = float(np.trace((scalar_curvature / 6.0) * np.eye(1) - np.zeros((1, 1))))
    c_r_scalar = (+1.0) * (a1_scalar / scalar_curvature)

    # 2. Weyl fermion: half of a 4-component Dirac spinor with Lichnerowicz D^2 = -nabla^2 + (R/4) I_4,
    #    fermionic loop sign -1 and factor 1/2 for 2-component Weyl.
    e_dirac = 0.25 * scalar_curvature * np.eye(4)
    a1_dirac = float(np.trace((scalar_curvature / 6.0) * np.eye(4) - e_dirac))
    c_r_weyl = (-0.5) * (a1_dirac / scalar_curvature)

    # 3. Feynman-gauge massless vector: 1-form Hodge-de Rham (-delta^mu_nu nabla^2 + R^mu_nu)
    #    minus two real Faddeev-Popov scalar ghosts.
    e_vec = np.diag(ricci_diag)
    a1_vec = float(np.trace((scalar_curvature / 6.0) * np.eye(4) - e_vec))
    a1_ghost = float(np.trace((scalar_curvature / 6.0) * np.eye(1)))
    c_r_vector = ((+1.0) * a1_vec + 2.0 * (-1.0) * a1_ghost) / scalar_curvature

    # Matching Gamma_E = -(1 / 32 pi^2) int (ds/s^3) f(s Lambda^2) [a0 + s a1] to -(1 / 16 pi G) R + rho_vac
    # gives 1/G = (Lambda^2 / 12 pi) * (6 c_R) * I_1[f] and |rho_vac| = (c / 32 pi^2) |n_B - n_F| Lambda^4.
    derived_weights = (6.0 * c_r_scalar, 6.0 * c_r_weyl, 6.0 * c_r_vector)
    w0, w12, w1 = heat_kernel_curvature_weights()
    assert math.isclose(w0, derived_weights[0], rel_tol=1e-12)
    assert math.isclose(w12, derived_weights[1], rel_tol=1e-12)
    assert math.isclose(w1, derived_weights[2], rel_tol=1e-12)
    assert (round(w0, 9), round(w12, 9), round(w1, 9)) == (1.0, 1.0, -4.0)

    # Both hard u >= 1 and smooth exp(-1/u) cutoffs give I_1 = int u^-2 f(u) du = 1 for 1/G,
    # while I_2 = int u^-3 f(u) du gives c = 1/2 (hard) and c = 1 (smooth) for rho_vac.
    i1_hard, _ = quad(lambda u: u**-2, 1.0, np.inf)
    i1_smooth, _ = quad(lambda u: (u**-2) * math.exp(-1.0 / u), 0.0, np.inf)
    i2_hard, _ = quad(lambda u: u**-3, 1.0, np.inf)
    i2_smooth, _ = quad(lambda u: (u**-3) * math.exp(-1.0 / u), 0.0, np.inf)
    assert math.isclose(i1_hard, 1.0, rel_tol=1e-10)
    assert math.isclose(i1_smooth, 1.0, rel_tol=1e-10)
    assert math.isclose(i2_hard, 0.5, rel_tol=1e-10)
    assert math.isclose(i2_smooth, 1.0, rel_tol=1e-10)


def test_h07_part_a_sweep_matches_expected_gates() -> None:
    sweep = run_h07_part_a_sweep()
    assert len(sweep) == 10

    # Gate A2: 1/G > 0 across all pre-registered field contents, with near-cancellation N = 1 in minimal SM.
    assert all(r.inv_g_sign == 1 and r.n_eff > 0.0 for r in sweep)
    sm_vec = evaluate_sakharov_induced_gravity(SM_NO_NU_R_CONTENT, cutoff_shape="hard", include_vectors=True)
    sm_3nu_vec = evaluate_sakharov_induced_gravity(SM_WITH_3NU_R_CONTENT, cutoff_shape="hard", include_vectors=True)
    sm_novec = evaluate_sakharov_induced_gravity(SM_NO_NU_R_CONTENT, cutoff_shape="hard", include_vectors=False)
    sm_3nu_novec = evaluate_sakharov_induced_gravity(SM_WITH_3NU_R_CONTENT, cutoff_shape="hard", include_vectors=False)
    assert sm_vec.n_eff == 1.0
    assert sm_3nu_vec.n_eff == 4.0
    assert sm_novec.n_eff == 49.0
    assert sm_3nu_novec.n_eff == 52.0

    # Gate A1: Lambda / E_Pl ranges [3.07, 6.14] with vectors and [0.85, 0.88] without; cutoff shape leaves 1/G unchanged.
    with_vec = [r.cutoff_over_planck for r in sweep if r.include_vectors and r.cutoff_over_planck is not None]
    without_vec = [r.cutoff_over_planck for r in sweep if not r.include_vectors and r.cutoff_over_planck is not None]
    assert math.isclose(min(with_vec), math.sqrt(12.0 * math.pi / 4.0), rel_tol=1e-12)
    assert math.isclose(max(with_vec), math.sqrt(12.0 * math.pi / 1.0), rel_tol=1e-12)
    assert 3.0 < min(with_vec) < 3.15 and 6.1 < max(with_vec) < 6.2
    assert 0.85 < min(without_vec) < 0.86 and 0.87 < max(without_vec) < 0.88

    hard_scalar = evaluate_sakharov_induced_gravity(SINGLE_SCALAR_CONTENT, cutoff_shape="hard")
    smooth_scalar = evaluate_sakharov_induced_gravity(SINGLE_SCALAR_CONTENT, cutoff_shape="smooth")
    assert hard_scalar.cutoff_gev == smooth_scalar.cutoff_gev
    assert hard_scalar.rho_vac_abs_gev4 is not None and smooth_scalar.rho_vac_abs_gev4 is not None
    assert math.isclose(smooth_scalar.rho_vac_abs_gev4, 2.0 * hard_scalar.rho_vac_abs_gev4, rel_tol=1e-12)

    # Gate A3: |rho_vac| exceeds rho_obs by ~10^121 to 10^126 across all inputs.
    ratios = [r.rho_vac_abs_gev4 / RHO_VAC_OBS_GEV4 for r in sweep if r.rho_vac_abs_gev4 is not None]
    assert len(ratios) == 10
    assert 121.0 < math.log10(min(ratios)) < 122.5
    assert 125.0 < math.log10(max(ratios)) < 126.0


def test_sakharov_negative_n_eff_and_invalid_inputs() -> None:
    # Pure Yang-Mills (N_1 = 12, no matter) gives N = -48 < 0: wrong sign for 1/G, so no real cutoff fits G > 0.
    pure_ym = evaluate_sakharov_induced_gravity(
        MatterFieldContent("pure-su3-su2-u1", n_real_scalars=0, n_weyl_fermions=0, n_gauge_vectors=12)
    )
    assert pure_ym.n_eff == -48.0
    assert pure_ym.inv_g_sign == -1
    assert pure_ym.cutoff_gev is None
    assert pure_ym.rho_vac_abs_gev4 is None

    # Exact cancellation (4 real scalars + 1 vector -> N = 0) gives inv_g_sign == 0 without float drift.
    cancelled = evaluate_sakharov_induced_gravity(
        MatterFieldContent("exact-zero", n_real_scalars=4, n_weyl_fermions=0, n_gauge_vectors=1)
    )
    assert cancelled.n_eff == 0.0
    assert cancelled.inv_g_sign == 0
    assert cancelled.cutoff_gev is None

    with pytest.raises(ValueError):
        evaluate_sakharov_induced_gravity(MatterFieldContent("bad", -1, 0, 0))
    with pytest.raises(ValueError):
        evaluate_sakharov_induced_gravity(SINGLE_SCALAR_CONTENT, cutoff_shape=" Pauli-Villars")  # type: ignore[arg-type]
    with pytest.raises(ValueError):
        evaluate_sakharov_induced_gravity(SINGLE_SCALAR_CONTENT, e_pl_gev=0.0)
