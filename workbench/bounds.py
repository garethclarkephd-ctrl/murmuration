"""Astrophysical and collider Lorentz-invariance violation bounds."""

from dataclasses import dataclass
from typing import Literal

Status = Literal["pass", "fail", "open"]

# Where a scored value comes from:
#   derived   - follows from the model's stated equations and inputs, by code or a textbook analytic result
#   assumed   - set by hand, or fixed by an input chosen rather than calculated
#   reference - benchmark theory (general relativity) included as a control
Basis = Literal["derived", "assumed", "reference"]

# CODATA / PDG / IAU physical constants in GeV, SI metres, and dimensionless units.
M_E_GEV: float = 0.51099895e-3
E_PL_GEV: float = 1.22089e19
ALPHA_EM: float = 1.0 / 137.035999084
GM_SUN_OVER_C2_M: float = 1476.625038
R_SUN_M: float = 6.957e8


@dataclass(frozen=True)
class EmpiricalBound:
    """Published lower or upper experimental bound on a Lorentz-violation observable."""

    id: str
    observable: str
    limit_value: float
    unit: str
    source: str
    notes: str


@dataclass(frozen=True)
class CheckResult:
    """Outcome of testing one parameterized model against one empirical bound."""

    model_id: str
    bound_id: str
    predicted: float | None
    limit: float
    ratio: float | None
    status: Status
    summary: str
    basis: Basis | None = None
    basis_note: str = ""


def vacuum_cherenkov_bound(electron_energy_gev: float) -> float:
    """Return the upper bound on (c_e - c_gamma)/c from survival of an electron at energy E."""
    if electron_energy_gev <= 0.0:
        raise ValueError(f"electron_energy_gev must be positive, got {electron_energy_gev}")
    return (M_E_GEV**2) / (2.0 * electron_energy_gev**2)


GRB_LIV_N1 = EmpiricalBound(
    id="GRB_LIV_N1",
    observable="E_QG,1 (linear photon dispersion scale)",
    limit_value=10.0 * E_PL_GEV,
    unit="GeV",
    source="LHAASO GRB 221009A (Cao et al. 2024, arXiv:2402.06009)",
    notes="95% CL lower limit, E_QG,1 > 10 E_Pl, for linear (n=1) photon time-of-flight dispersion.",
)

GRB_LIV_N1_CONSERVATIVE = EmpiricalBound(
    id="GRB_LIV_N1_CONSERVATIVE",
    observable="E_QG,1 (model-independent multi-GRB floor)",
    limit_value=1.5e15,
    unit="GeV",
    source="Multi-GRB cosmology-independent analyses (2024-2025)",
    notes="Conservative lower limit on linear (n=1) dispersion across multi-redshift bursts.",
)

GRB_LIV_N2 = EmpiricalBound(
    id="GRB_LIV_N2",
    observable="E_QG,2 (quadratic photon dispersion scale)",
    limit_value=6.0e-8 * E_PL_GEV,
    unit="GeV",
    source="LHAASO GRB 221009A (Cao et al. 2024, arXiv:2402.06009)",
    notes="95% CL lower limit, E_QG,2 > 6e-8 E_Pl, for E^2 = p^2 c^2 [1 - (E / E_QG,2)^2].",
)

LEP_SYNCHROTRON = EmpiricalBound(
    id="LEP_SYNCHROTRON",
    observable="|c_e - c_gamma| / c",
    limit_value=5.0e-15,
    unit="dimensionless",
    source="LEP synchrotron radiation (Altschul 2009, arXiv:0905.4346)",
    notes="Upper limit on |kappa_tr - (4/3) c_00|, the isotropic electron-photon limiting-speed split.",
)

CRAB_CHERENKOV_1P4PEV = EmpiricalBound(
    id="CRAB_CHERENKOV_1P4PEV",
    observable="(c_e - c_gamma) / c",
    limit_value=vacuum_cherenkov_bound(1.4e6),
    unit="dimensionless",
    source="LHAASO Crab Nebula 1.4 PeV gamma rays (2021; Li & Ma 2022)",
    notes="Upper limit from absence of catastrophic vacuum Cherenkov loss for >= 1.4 PeV electrons.",
)

CASSINI_PPN_GAMMA = EmpiricalBound(
    id="CASSINI_PPN_GAMMA",
    observable="|gamma_PPN - 1|",
    limit_value=2.3e-5,
    unit="dimensionless",
    source="Cassini Shapiro time delay (Bertotti, Iess & Tortora 2003)",
    notes="Upper limit on deviation of PPN spatial-curvature parameter gamma from general relativity (gamma = 1).",
)

VLBI_SOLAR_DEFLECTION = EmpiricalBound(
    id="VLBI_SOLAR_DEFLECTION",
    observable="|gamma_PPN - 1|",
    limit_value=1.2e-4,
    unit="dimensionless",
    source="VLBI solar light deflection (Lambert & Le Poncin-Lafitte 2011)",
    notes="Direct astrometric light-bending constraint on PPN gamma.",
)

GW170817_SPEED = EmpiricalBound(
    id="GW170817_SPEED",
    observable="|c_GW - c_gamma| / c",
    limit_value=3.0e-15,
    unit="dimensionless",
    source="GW170817 / GRB 170817A (Abbott et al. 2017)",
    notes="Upper limit on fractional speed difference between tensor gravitational waves and photons.",
)

GW_TENSOR_POLARIZATIONS = EmpiricalBound(
    id="GW_TENSOR_POLARIZATIONS",
    observable="spin-2 transverse-traceless polarization modes",
    limit_value=2.0,
    unit="modes",
    source="LIGO / Virgo multi-detector polarization tests (GW170814, GW170817, GWTC-3)",
    notes="Minimum tensor polarization degrees of freedom (h_+ and h_x); scalar phonons provide 0.",
)

Z_POLE_N_NU = EmpiricalBound(
    id="Z_POLE_N_NU",
    observable="|Delta N_nu| (extra light active/mirror neutrino species at Z pole)",
    limit_value=0.0324,
    unit="species",
    source="ALEPH, DELPHI, L3, OPAL, SLD Collaborations (2006), Phys. Rep. 427, 257",
    notes="Largest |N_nu - 3| within 2 sigma of N_nu = 2.9840 +/- 0.0082; looser than the one-sided limit on extra species.",
)

EW_OBLIQUE_S = EmpiricalBound(
    id="EW_OBLIQUE_S",
    observable="Delta S (Peskin-Takeuchi electroweak oblique parameter)",
    limit_value=0.18,
    unit="dimensionless",
    source="Particle Data Group (2024), Electroweak Model and Constraints on New Physics",
    notes="2-sigma upper bound from S = -0.02 +/- 0.10; each chiral Yukawa mirror doublet adds ~1/(6*pi).",
)

CHIRAL_GAUGE_ANOMALY_U1Y3 = EmpiricalBound(
    id="CHIRAL_GAUGE_ANOMALY_U1Y3",
    observable="|Tr[Y^3]| (cubic hypercharge gauge anomaly per generation)",
    limit_value=1.0e-12,
    unit="dimensionless",
    source="Standard Model chiral anomaly cancellation (Bouchiat, Iliopoulos & Meyer 1972)",
    notes="Exact anomaly cancellation requires Tr[Y^3] = 0 across left-handed Weyl multiplets.",
)

NET_CHIRAL_INDEX = EmpiricalBound(
    id="NET_CHIRAL_INDEX",
    observable="|n_L - n_R| (net chiral zero-mode index per species)",
    limit_value=1.0,
    unit="modes",
    source="Nielsen & Ninomiya (1981), Nucl. Phys. B 185, 20",
    notes="Minimum net chiral zero modes required for an isolated Weyl fermion without doublers.",
)


def evaluate_upper_bound(
    model_id: str,
    bound: EmpiricalBound,
    predicted: float | None,
    basis: Basis | None = None,
    basis_note: str = "",
) -> CheckResult:
    """Score a prediction against an upper experimental bound (predicted <= limit passes)."""
    if predicted is None:
        return CheckResult(
            model_id=model_id,
            bound_id=bound.id,
            predicted=None,
            limit=bound.limit_value,
            ratio=None,
            status="open",
            summary=f"{model_id} makes no quantitative prediction for {bound.id}.",
        )
    ratio = predicted / bound.limit_value
    passed = predicted <= bound.limit_value
    status: Status = "pass" if passed else "fail"
    summary = (
        f"{predicted:.3e} <= {bound.limit_value:.3e} ({ratio:.2e}x limit)"
        if passed
        else f"{predicted:.3e} > {bound.limit_value:.3e} ({ratio:.2e}x limit)"
    )
    return CheckResult(
        model_id=model_id,
        bound_id=bound.id,
        predicted=predicted,
        limit=bound.limit_value,
        ratio=ratio,
        status=status,
        summary=summary,
        basis=basis,
        basis_note=basis_note,
    )


def evaluate_lower_bound(
    model_id: str,
    bound: EmpiricalBound,
    predicted: float | None,
    basis: Basis | None = None,
    basis_note: str = "",
) -> CheckResult:
    """Score a prediction against a lower experimental bound (predicted >= limit passes)."""
    if predicted is None:
        return CheckResult(
            model_id=model_id,
            bound_id=bound.id,
            predicted=None,
            limit=bound.limit_value,
            ratio=None,
            status="open",
            summary=f"{model_id} makes no quantitative prediction for {bound.id}.",
        )
    ratio = predicted / bound.limit_value
    passed = predicted >= bound.limit_value
    status: Status = "pass" if passed else "fail"
    summary = (
        f"{predicted:.3e} >= {bound.limit_value:.3e} ({ratio:.2e}x limit)"
        if passed
        else f"{predicted:.3e} < {bound.limit_value:.3e} ({ratio:.2e}x limit)"
    )
    return CheckResult(
        model_id=model_id,
        bound_id=bound.id,
        predicted=predicted,
        limit=bound.limit_value,
        ratio=ratio,
        status=status,
        summary=summary,
        basis=basis,
        basis_note=basis_note,
    )
