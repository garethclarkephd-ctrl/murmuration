"""Chadha-Nielsen infrared renormalisation-group velocity unification model."""

import math

from workbench.bounds import ALPHA_EM, E_PL_GEV

# One-loop running of delta = (c_e - c_gamma) / c in QED with one charged Dirac fermion.
# Linearising Anber & Donoghue (2011), Eq. 33, about equal speeds gives
#   mu d(c_e)/d(mu) = (4 alpha / 3 pi) delta   and   mu d(c_gamma)/d(mu) = -(2 alpha / 3 pi) delta,
# so gamma = 4 alpha / 3 pi + 2 alpha / 3 pi = 2 alpha / pi.
GAMMA_QED: float = 2.0 * ALPHA_EM / math.pi


def evolve_speed_split(
    delta_uv: float,
    mu_ir: float,
    lambda_uv: float = E_PL_GEV,
    gamma: float = GAMMA_QED,
) -> float:
    """Evolve fractional speed mismatch delta(mu) = delta(Lambda) * (mu / Lambda)^gamma in log-space."""
    if mu_ir <= 0.0 or lambda_uv <= 0.0:
        raise ValueError("mu_ir and lambda_uv must be strictly positive")
    if delta_uv == 0.0:
        return 0.0
    sign = 1.0 if delta_uv > 0.0 else -1.0
    log_mag = math.log(abs(delta_uv)) + gamma * math.log(mu_ir / lambda_uv)
    return sign * math.exp(log_mag)


def required_anomalous_dimension(
    delta_uv: float,
    target_bound: float,
    mu_ir: float,
    lambda_uv: float = E_PL_GEV,
) -> float:
    """Solve analytically for the minimum gamma suppressing |delta_uv| to target_bound at mu_ir."""
    if mu_ir <= 0.0 or lambda_uv <= 0.0:
        raise ValueError("mu_ir and lambda_uv must be strictly positive")
    if target_bound <= 0.0 or abs(delta_uv) <= 0.0:
        raise ValueError("delta_uv and target_bound must be non-zero and positive respectively")
    if mu_ir >= lambda_uv:
        raise ValueError("mu_ir must be strictly below lambda_uv for IR running")
    if abs(delta_uv) <= target_bound:
        return 0.0
    return math.log(target_bound / abs(delta_uv)) / math.log(mu_ir / lambda_uv)
