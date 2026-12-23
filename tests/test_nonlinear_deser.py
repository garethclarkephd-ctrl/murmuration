"""Tests for H11 nonlinear self-interaction, Deser gauge closure, and MESSENGER PPN beta."""

from __future__ import annotations

import math

from workbench.bounds import MESSENGER_PPN_BETA
from workbench.nonlinear_deser import (
    evaluate_deser_closure,
    mercury_perihelion_precession_arcsec_per_century,
    ppn_perihelion_factor,
)


def test_messenger_ppn_beta_bound_matches_park_2017() -> None:
    # Park et al. (2017): (beta - 1) = (-2.7 +/- 3.9)e-5 -> conservative 2-sigma |beta - 1| <= 1.05e-4.
    assert math.isclose(MESSENGER_PPN_BETA.limit_value, 2.7e-5 + 2.0 * 3.9e-5, rel_tol=1e-12)
    assert "Park" in MESSENGER_PPN_BETA.source
    assert "153, 121" in MESSENGER_PPN_BETA.source


def test_ppn_perihelion_precession_separates_linear_from_nonlinear_gr() -> None:
    # GR (gamma=1, beta=1) -> factor 1, Mercury ~ 42.98 arcsec/century.
    assert math.isclose(ppn_perihelion_factor(1.0, 1.0), 1.0, rel_tol=1e-12)
    assert math.isclose(mercury_perihelion_precession_arcsec_per_century(1.0, 1.0), 42.98, abs_tol=0.05)

    # Abelian linearized Fierz-Pauli (gamma=1, beta=0) -> factor 4/3 (~57.3 arcsec/century).
    assert math.isclose(ppn_perihelion_factor(1.0, 0.0), 4.0 / 3.0, rel_tol=1e-12)
    assert math.isclose(mercury_perihelion_precession_arcsec_per_century(1.0, 0.0), 57.31, abs_tol=0.08)

    # Static acoustic (gamma=0, beta=0) -> factor 2/3.
    assert math.isclose(ppn_perihelion_factor(0.0, 0.0), 2.0 / 3.0, rel_tol=1e-12)

    # Conformal Nordstrom scalar (gamma=-1, beta=1/2) -> factor -1/6 (retrograde!).
    assert math.isclose(ppn_perihelion_factor(-1.0, 0.5), -1.0 / 6.0, rel_tol=1e-12)


def test_deser_closure_shows_abelian_failure_and_nonabelian_diffeo_cancellation() -> None:
    res = evaluate_deser_closure(kappa_values=(1e-3, 3e-3, 1e-2, 3e-2))

    # Linearized Bianchi identity d^mu G^(1)_{mu nu}[h] = 0 holds to O(k_exp^2) truncation error (~1.7e-11).
    assert res.linearized_bianchi_residual < 1e-9

    # Off-shell self-stress d^mu G^(2)_{mu nu}[h] != 0, whereas on-shell colliding TT waves (G^(1) = 0)
    # satisfy d^mu G^(2) = 0 up to truncation/float floor — mirroring Maxwell d_mu T^{mu nu} = -F^{nu rho} J_rho.
    assert res.self_stress_divergence > 1e-2
    assert res.on_shell_tt_g1_residual < 1e-10
    assert res.on_shell_tt_self_stress_divergence < 1e-5

    # Full nonlinear Einstein tensor satisfies exact contracted Bianchi identity nabla^mu G_{mu nu} = 0.
    assert res.full_covariant_bianchi_residual < 1e-15

    # Under finite kappa, the variation of G_{mu nu}[eta + kappa h] minus kappa L_xi G_{mu nu}:
    # - Abelian delta_0 h fails as O(kappa) (log-log slope ~ +1).
    # - Non-abelian delta_kappa h = delta_0 h + kappa L_xi h cancels the O(kappa) violation!
    assert 0.85 < res.abelian_violation_slope < 1.15
    assert res.nonabelian_residuals[-1] < 1e-4 * res.abelian_residuals[-1]
