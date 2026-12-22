"""Unit tests for Chadha-Nielsen two-species RG speed-split running."""

import math
import pytest

from workbench.bounds import CRAB_CHERENKOV_1P4PEV, E_PL_GEV, evaluate_upper_bound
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
