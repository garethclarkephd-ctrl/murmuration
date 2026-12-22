"""Unit tests for Chadha-Nielsen two-species RG speed-split running."""

import math
import numpy as np
import pytest

from workbench.bounds import ALPHA_EM, CRAB_CHERENKOV_1P4PEV, E_PL_GEV, evaluate_upper_bound
from workbench.rg_flow import (
    GAMMA_QED,
    evolve_speed_split,
    required_anomalous_dimension,
)


def test_weak_qed_flow_fails_crab_bound() -> None:
    delta_uv = 0.1
    delta_ir = evolve_speed_split(delta_uv, mu_ir=1.4e6, lambda_uv=E_PL_GEV, gamma=GAMMA_QED)
    reduction_fraction = 1.0 - (delta_ir / delta_uv)
    assert 0.0 < reduction_fraction < 0.25
    verdict = evaluate_upper_bound("H02-qed", CRAB_CHERENKOV_1P4PEV, delta_ir)
    assert verdict.status == "fail"


def test_gamma_qed_matches_spin2_operator_mixing() -> None:
    # A speed mismatch is a traceless spin-2 operator, so its running follows from the second moments of the
    # one-loop QED splitting functions. In units of alpha / (2 pi) per ln(mu^2): P_ee = -4/3 and 2 P_e<-gamma = 2/3.
    x = (np.arange(200_000) + 0.5) / 200_000
    p_ee = np.mean((x - 1.0) * (1.0 + x**2) / (1.0 - x))
    p_pair = 2.0 * np.mean(x * (x**2 + (1.0 - x) ** 2))
    assert math.isclose(GAMMA_QED, (p_pair - p_ee) * ALPHA_EM / math.pi, rel_tol=1e-6)


def test_gamma_qed_matches_anber_donoghue_beta_functions() -> None:
    # Anber & Donoghue (2011), Eq. 33, linearised numerically about equal speeds (c = 1).
    e2 = 4.0 * math.pi * ALPHA_EM
    pref = e2 / (3.0 * (4.0 * math.pi) ** 2)
    split = 1e-6
    cf, cg = 1.0 + split, 1.0
    beta_g = 4.0 * pref * (cg**2 - cf**2) / (cf * cg)
    beta_f = 8.0 * pref * (cf - cg) * (4.0 * cf**2 + 3.0 * cf * cg + cg**2) / (cg * (cf + cg) ** 2)
    assert math.isclose(GAMMA_QED, (beta_f - beta_g) / split, rel_tol=1e-5)


def test_required_anomalous_dimension_exact() -> None:
    gamma_req = required_anomalous_dimension(
        delta_uv=0.1,
        target_bound=CRAB_CHERENKOV_1P4PEV.limit_value,
        mu_ir=1.4e6,
        lambda_uv=E_PL_GEV,
    )
    assert math.isclose(gamma_req, 1.4046, rel_tol=1e-3)
    delta_ir = evolve_speed_split(0.1, mu_ir=1.4e6, lambda_uv=E_PL_GEV, gamma=gamma_req)
    assert math.isclose(delta_ir, CRAB_CHERENKOV_1P4PEV.limit_value, rel_tol=1e-10)


def test_log_space_stability_and_validation() -> None:
    tiny = evolve_speed_split(1e-2, mu_ir=1.0, lambda_uv=1e19, gamma=2.0)
    assert math.isclose(tiny, 1e-40, rel_tol=1e-12)
    with pytest.raises(ValueError):
        evolve_speed_split(0.1, mu_ir=-1.0)
    with pytest.raises(ValueError):
        evolve_speed_split(0.1, mu_ir=1.0, lambda_uv=0.0)
    with pytest.raises(ValueError):
        required_anomalous_dimension(0.1, target_bound=0.0, mu_ir=1.0)
