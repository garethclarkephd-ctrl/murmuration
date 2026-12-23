"""H09: Matter coupling, static rest-mass potentials, GW170817 speed, and MICROSCOPE WEP."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Literal

import numpy as np

from workbench.bounds import (
    ALPHA_EM,
    CASSINI_PPN_GAMMA,
    E_PL_GEV,
    GW170817_SPEED,
    M_E_GEV,
    WEP_MICROSCOPE_ETA,
)
from workbench.rg_flow import evolve_speed_split

CouplingModel = Literal["M1", "M2", "GR"]

# Simple-cubic periodic lattice Madelung constant c_SC = 2.837297479 / (4*pi).
_MADELUNG_SC_OVER_4PI: float = 2.837297479 / (4.0 * math.pi)

# Pure Ti (Z=22, A=47.867) vs pure Pt (Z=78, A=195.084) neutron-fraction difference approximation
# to MICROSCOPE's Ti-6Al-4V and Pt-Rh10 test masses: |N_Pt/A_Pt - N_Ti/A_Ti| = 0.5 * Delta((N-Z)/A).
TI_NEUTRON_FRACTION: float = (47.867 - 22.0) / 47.867
PT_NEUTRON_FRACTION: float = (195.084 - 78.0) / 195.084
TI_PT_NEUTRON_FRACTION_DIFF: float = abs(PT_NEUTRON_FRACTION - TI_NEUTRON_FRACTION)

# Photon self-energy anomalous dimension for c_gamma relative to an uncharged graviton (Anber & Donoghue 2011,
# Eq. 33 photon piece: mu d(c_gamma)/d(mu) = -(2 alpha / 3 pi) delta), frozen at electron mass m_e where
# electrons decouple from the one-loop vacuum polarization.
GAMMA_PHOTON_QED: float = (2.0 * ALPHA_EM) / (3.0 * math.pi)


@dataclass(frozen=True)
class StaticPotentialResult:
    """Static rest-mass interaction potential computed on a periodic 3D cubic lattice."""

    model: CouplingModel
    lattice_size: int
    r_values: np.ndarray
    potential_values: np.ndarray
    analytic_values: np.ndarray
    exponent_p: float | None
    continuum_coefficient: float | None
    max_fractional_residual: float | None
    rest_mass_coupling_nonzero: bool


@dataclass(frozen=True)
class H09MatterCouplingResult:
    """Complete H09 gate evaluation for matter coupling, speed universality, and WEP."""

    model: CouplingModel
    lattice_size: int
    potential: StaticPotentialResult
    speed_split_ir: float
    eotvos_eta: float
    gamma_ppn_deviation: float | None
    gate_mg1_potential: bool
    gate_mg2_speed: bool
    gate_mg3_wep: bool
    gate_mg4_cassini: bool | None


def compute_lattice_static_potential(model: CouplingModel, lattice_size: int = 32) -> StaticPotentialResult:
    """Compute static interaction potential between two rest masses on an L^3 periodic cubic lattice."""
    if model not in ("M1", "M2", "GR"):
        raise ValueError(f"model must be 'M1', 'M2', or 'GR', got {model!r}")
    if lattice_size < 16 or lattice_size % 2 != 0:
        raise ValueError(f"lattice_size must be an even integer >= 16, got {lattice_size}")

    r_idx = np.arange(2, lattice_size // 4 + 1, dtype=int)
    r_vals = r_idx.astype(float)

    if model == "M2":
        # Vector-charge Gauss law d_i E_ij = rho_j = T_0j has zero monopole coupling to static rest mass T_00.
        zeros = np.zeros_like(r_vals)
        return StaticPotentialResult(
            model=model,
            lattice_size=lattice_size,
            r_values=r_vals,
            potential_values=zeros,
            analytic_values=zeros,
            exponent_p=None,
            continuum_coefficient=0.0,
            max_fractional_residual=None,
            rest_mass_coupling_nonzero=False,
        )

    k1d = 2.0 * math.pi * np.arange(lattice_size, dtype=float) / float(lattice_size)
    s2 = 4.0 * (np.sin(0.5 * k1d) ** 2)
    k2 = s2[:, None, None] + s2[None, :, None] + s2[None, None, :]
    mask = k2 > 0.0

    if model == "GR":
        g_k = np.zeros_like(k2)
        g_k[mask] = 1.0 / k2[mask]
        v_lat = np.fft.ifftn(g_k).real
        # Add exact simple-cubic Madelung background offset c_SC / (4*pi*L) to recover 1/(4*pi*r).
        pot = v_lat[r_idx, 0, 0] + _MADELUNG_SC_OVER_4PI / float(lattice_size)
        analytic = 1.0 / (4.0 * math.pi * r_vals)
        exponent_p = float(np.polyfit(np.log(r_vals), np.log(np.maximum(pot, 1e-15)), 1)[0])
        coeff = float(np.mean(pot * 4.0 * math.pi * r_vals))
        max_res = float(np.max(np.abs(pot / analytic - 1.0)))
        return StaticPotentialResult(
            model=model,
            lattice_size=lattice_size,
            r_values=r_vals,
            potential_values=pot,
            analytic_values=analytic,
            exponent_p=exponent_p,
            continuum_coefficient=coeff,
            max_fractional_residual=max_res,
            rest_mass_coupling_nonzero=True,
        )

    # M1 scalar-charge: d_i d_j E_ij = rho = T_00 -> V(k) ~ 1 / |k_tilde|^4 -> V(0) - V(r) ~ +r / (8*pi).
    g_k = np.zeros_like(k2)
    g_k[mask] = 1.0 / (k2[mask] ** 2)
    v_lat = np.fft.ifftn(g_k).real
    pot = v_lat[0, 0, 0] - v_lat[r_idx, 0, 0]
    analytic = r_vals / (8.0 * math.pi)

    # Raw periodic-box log-log exponent (already clearly positive / confining, > 0.75 for L >= 16).
    exponent_p = float(np.polyfit(np.log(r_vals), np.log(np.maximum(pot, 1e-15)), 1)[0])
    # Extract continuum linear coefficient A from y(r) = A*r + B*r^2 + C (separating r^2/L image term).
    design = np.column_stack([r_vals, r_vals**2, np.ones_like(r_vals)])
    slope_a, _, _ = np.linalg.lstsq(design, pot, rcond=None)[0]
    max_res = float(np.max(np.abs(pot / analytic - 1.0)))
    return StaticPotentialResult(
        model=model,
        lattice_size=lattice_size,
        r_values=r_vals,
        potential_values=pot,
        analytic_values=analytic,
        exponent_p=exponent_p,
        continuum_coefficient=float(slope_a),
        max_fractional_residual=max_res,
        rest_mass_coupling_nonzero=True,
    )


def microscope_eotvos_eta(neutron_coupling_split: float) -> float:
    """Return |eta(Ti, Pt)| when neutrons couple with g_n = g_p * (1 + delta_g)."""
    if neutron_coupling_split < 0.0:
        raise ValueError(f"neutron_coupling_split must be nonnegative, got {neutron_coupling_split}")
    return neutron_coupling_split * TI_PT_NEUTRON_FRACTION_DIFF


def required_coupling_universality(max_eta: float = WEP_MICROSCOPE_ETA.limit_value) -> float:
    """Return maximum allowed |delta_g| between neutron and proton/electron couplings for |eta| <= max_eta."""
    if max_eta < 0.0:
        raise ValueError(f"max_eta must be nonnegative, got {max_eta}")
    return max_eta / TI_PT_NEUTRON_FRACTION_DIFF


def evaluate_h09_matter_coupling(
    model: CouplingModel,
    lattice_size: int = 32,
    bare_speed_split: float = 0.1,
    bare_coupling_split: float = 0.1,
) -> H09MatterCouplingResult:
    """Evaluate H09 gates M-G1 through M-G4 for one matter-coupling model."""
    pot = compute_lattice_static_potential(model, lattice_size=lattice_size)

    if model == "GR":
        speed_ir = (
            0.0
            if bare_speed_split == 0.0
            else evolve_speed_split(bare_speed_split, mu_ir=M_E_GEV, lambda_uv=E_PL_GEV, gamma=GAMMA_PHOTON_QED)
        )
        eta = microscope_eotvos_eta(abs(bare_coupling_split))
        gamma_dev: float | None = 0.0
    else:
        # Uncharged graviton: only the photon self-energy runs (2 alpha / 3 pi), frozen at m_e.
        speed_ir = (
            0.0
            if bare_speed_split == 0.0
            else evolve_speed_split(bare_speed_split, mu_ir=M_E_GEV, lambda_uv=E_PL_GEV, gamma=GAMMA_PHOTON_QED)
        )
        eta = microscope_eotvos_eta(abs(bare_coupling_split))
        gamma_dev = None

    gate_mg1 = pot.rest_mass_coupling_nonzero and pot.exponent_p is not None and abs(pot.exponent_p + 1.0) <= 0.05
    gate_mg2 = speed_ir <= GW170817_SPEED.limit_value
    gate_mg3 = eta <= WEP_MICROSCOPE_ETA.limit_value
    gate_mg4 = None if gamma_dev is None else (gamma_dev <= CASSINI_PPN_GAMMA.limit_value)

    return H09MatterCouplingResult(
        model=model,
        lattice_size=lattice_size,
        potential=pot,
        speed_split_ir=speed_ir,
        eotvos_eta=eta,
        gamma_ppn_deviation=gamma_dev,
        gate_mg1_potential=gate_mg1,
        gate_mg2_speed=gate_mg2,
        gate_mg3_wep=gate_mg3,
        gate_mg4_cassini=gate_mg4,
    )
