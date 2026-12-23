"""Astrophysical and collider Lorentz-invariance violation bounds."""

from dataclasses import dataclass
import math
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
# Planck 2018 VI (H_0 = 67.36 km/s/Mpc, Omega_Lambda = 0.6847): rho_Lambda = (2.239 meV)^4.
RHO_VAC_OBS_GEV4: float = 2.5152e-47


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
    observable="E_QG,1 (Fermi GRB 090510 linear photon dispersion scale)",
    limit_value=1.2 * E_PL_GEV,
    unit="GeV",
    source="Fermi LAT/GBM GRB 090510 (Abdo et al. 2009, Nature 462, 331)",
    notes="Conservative lower limit E_QG,1 > 1.2 E_Pl from short burst GRB 090510 (31 GeV photon).",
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
    source="LHAASO 1.4 PeV Galactic PeVatrons (Cao et al. 2021, Nature 594, 33); cf. Crab 1.1 PeV (Li & Ma 2022, arXiv:2204.02956)",
    notes=(
        "Upper limit from absence of vacuum Cherenkov loss for >= 1.4 PeV electrons (Cygnus/Galactic PeVatron scale). "
        "Note: Li & Ma (2022) analyse 1.1 PeV Crab Nebula photons, giving 1.08e-19."
    ),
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

MESSENGER_PPN_BETA = EmpiricalBound(
    id="MESSENGER_PPN_BETA",
    observable="|beta_PPN - 1|",
    limit_value=1.05e-4,
    unit="dimensionless",
    source="MESSENGER Mercury ranging (Park et al. 2017, Astron. J. 153, 121)",
    notes="From (beta - 1) = (-2.7 +/- 3.9)e-5 (combined with Cassini gamma); conservative 2-sigma bound 1.05e-4.",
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

GW_EXTRA_POLARIZATIONS = EmpiricalBound(
    id="GW_EXTRA_POLARIZATIONS",
    observable="extra massless non-tensor (helicity 0 or +-1) collective modes",
    limit_value=0.0,
    unit="modes",
    source="Idealised pure-tensor GR gate (LIGO / Virgo GWTC-3 disfavours pure scalar/vector signals)",
    notes="Idealised theoretical upper bound of 0 extra gapless scalar/vector modes; observational tests do not exclude every small mixture.",
)

GW_LINEAR_BIREFRINGENCE = EmpiricalBound(
    id="GW_LINEAR_BIREFRINGENCE",
    observable="|c_+ - c_x| / c (fractional linear tensor velocity/phase birefringence)",
    limit_value=1.0e-15,
    unit="dimensionless",
    source="Benchmark vs GW170817_SPEED; cf. Haegel et al. (2023), Phys. Rev. D 107, 064031 (arXiv:2210.04481)",
    notes=(
        "Order-unity benchmark scale matching GW170817_SPEED; Haegel et al. (2023) bounds dimension-5 CPT-odd "
        "circular L/R operators k^(5)_(V) (~1e-15 m isotropic, ~1e-13 m anisotropic), not a dimension-4 linear "
        "h_+/h_x speed split."
    ),
)

GW_DISPERSION_INDEX = EmpiricalBound(
    id="GW_DISPERSION_INDEX",
    observable="|n - 1| (deviation from linear GW dispersion omega ~ |q|^n)",
    limit_value=0.02,
    unit="dimensionless",
    source="LIGO / Virgo / KAGRA GWTC-3 Tests of GR (2021), arXiv:2112.06861",
    notes=(
        "LVK GWTC-3 constrains small perturbations E^2 = p^2 c^2 + A_alpha p^alpha c^alpha for alpha in [0, 4] "
        "(alpha != 2, e.g. m_g <= 1.27e-23 eV/c^2 at 90% CL for alpha = 0); n = 2 and n = 3 replace the leading "
        "linear term entirely and are excluded at order unity."
    ),
)

WEP_MICROSCOPE_ETA = EmpiricalBound(
    id="WEP_MICROSCOPE_ETA",
    observable="|eta(Ti, Pt)| (Weak Equivalence Principle Eotvos parameter)",
    limit_value=7.0e-15,
    unit="dimensionless",
    source="MICROSCOPE Collaboration (Touboul et al. 2022), Phys. Rev. Lett. 129, 121102",
    notes=(
        "Final result eta(Ti, Pt) = [-1.5 +/- 2.3 (stat) +/- 1.5 (syst)]e-15; conservative 2-sigma upper limit "
        "|-1.5e-15| + 2 * sqrt(2.3^2 + 1.5^2)e-15 = 7.0e-15."
    ),
)

NEWTONIAN_POTENTIAL_INDEX = EmpiricalBound(
    id="NEWTONIAN_POTENTIAL_INDEX",
    observable="|p + 1| (deviation from Newtonian V(r) ~ r^p with p = -1)",
    limit_value=0.05,
    unit="dimensionless",
    source="Inverse-square Newtonian limit (pre-registered H09 M-G1 criterion)",
    notes="Scores whether static rest-mass exchange matches 1/r (p = -1) rather than confining (+1) or zero coupling.",
)

Z_POLE_N_NU = EmpiricalBound(
    id="Z_POLE_N_NU",
    observable="Delta N_nu (extra light active/mirror neutrino species at Z pole)",
    limit_value=0.0111,
    unit="species",
    source="PDG (2024); Janot & Jadach (2020), Phys. Lett. B 803, 135319 (arXiv:1912.02067)",
    notes="One-sided 2-sigma upper limit on extra species: (2.9963 + 2 * 0.0074) - 3 = +0.0111.",
)

EW_OBLIQUE_S = EmpiricalBound(
    id="EW_OBLIQUE_S",
    observable="Delta S (Peskin-Takeuchi electroweak oblique parameter)",
    limit_value=0.23,
    unit="dimensionless",
    source="Particle Data Group (2024), Electroweak Model and Constraints on New Physics (free U)",
    notes="2-sigma upper bound from free-U fit S = 0.03 +/- 0.10; each chiral Yukawa mirror doublet adds ~1/(6*pi).",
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

INDUCED_G_SIGN = EmpiricalBound(
    id="INDUCED_G_SIGN",
    observable="sgn(1/G_ind) (attractive Newton constant sign across tested matter contents)",
    limit_value=1.0,
    unit="dimensionless",
    source="Sakharov (1967); Visser (2002), Mod. Phys. Lett. A 17, 977",
    notes="Attractive induced Einstein gravity requires 1/G_ind > 0 (effective heat-kernel curvature weight N > 0).",
)

ABELIAN_SELF_COUPLING_CLOSURE = EmpiricalBound(
    id="ABELIAN_SELF_COUPLING_CLOSURE",
    observable="max |d^mu G^(2)_{mu nu}[h]| (off-shell abelian self-stress divergence)",
    limit_value=1.0e-12,
    unit="dimensionless",
    source="Deser (1970), Gen. Rel. Grav. 1, 9 (pre-registered H11 N-G2 consistency criterion)",
    notes=(
        "Consistent abelian self-coupling of a massless spin-2 field requires conserved self-stress off shell; "
        "non-zero divergence forces deformation to non-abelian diffeomorphisms."
    ),
)

STRONG_FIELD_MERGER = EmpiricalBound(
    id="STRONG_FIELD_MERGER",
    observable="quantitative strong-field inspiral/ringdown or horizon prediction",
    limit_value=0.0,
    unit="dimensionless",
    source="LIGO / Virgo / KAGRA BBH mergers (GWTC-3); Will (2014), Living Rev. Relativ. 17, 4",
    notes="Honest open placeholder for flat-lattice emergent models lacking a non-abelian strong-field action.",
)

VACUUM_ENERGY = EmpiricalBound(
    id="VACUUM_ENERGY",
    observable="|rho_vac| (one-loop induced vacuum energy density without counterterm)",
    limit_value=RHO_VAC_OBS_GEV4,
    unit="GeV^4",
    source="Planck Collaboration (Aghanim et al. 2020), A&A 641, A6",
    notes="Observed dark-energy density from Planck 2018 (H_0 = 67.36 km/s/Mpc, Omega_Lambda = 0.6847): (2.239 meV)^4 = 2.5152e-47 GeV^4.",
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
    if bound.limit_value == 0.0:
        passed = predicted <= 0.0
        ratio = 0.0 if passed else math.inf
        summary = (
            f"{predicted:.3e} <= {bound.limit_value:.3e} (0.00e+00x limit)"
            if passed
            else f"{predicted:.3e} > {bound.limit_value:.3e} (infx limit)"
        )
    else:
        ratio = predicted / bound.limit_value
        passed = predicted <= bound.limit_value
        summary = (
            f"{predicted:.3e} <= {bound.limit_value:.3e} ({ratio:.2e}x limit)"
            if passed
            else f"{predicted:.3e} > {bound.limit_value:.3e} ({ratio:.2e}x limit)"
        )
    status: Status = "pass" if passed else "fail"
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
