"""Wall 3 lattice fermion doubling, Kaplan domain-wall, and SMG models."""

from dataclasses import dataclass
import math
from typing import Sequence

import numpy as np

# Left-handed electroweak doublets per generation: N_c = 3 quark doublets plus one lepton doublet.
MIRROR_DOUBLETS_PER_GENERATION: int = 4


@dataclass(frozen=True)
class DoublerSpectrumResult:
    """1D naive lattice Dirac dispersion and doubler chirality summary."""

    k_values: np.ndarray
    energy_plus: np.ndarray
    energy_minus: np.ndarray
    wilson_plus: np.ndarray
    zero_crossings_k: tuple[float, ...]
    doubler_count: int
    net_chirality: int


@dataclass(frozen=True)
class DomainWallResult:
    """Spectrum and localization summary of a periodic 1D+1D Kaplan domain wall."""

    eigenvalues: np.ndarray
    zero_mode_splitting: float
    wall_localization_ratio: float
    single_wall_chiral_index: int
    density_profile: np.ndarray


@dataclass(frozen=True)
class SmgDecouplingResult:
    """Effective symmetric mass generation gap and electroweak oblique summary."""

    coupling_g: float
    critical_g: float
    n_flavors: int
    gap: float
    is_gapped: bool
    delta_oblique_s: float
    delta_n_nu: float


def count_naive_doublers(dim: int) -> int:
    """Return 2^d fermion poles for a naive local Dirac lattice in d spatial dimensions."""
    if dim < 1:
        raise ValueError(f"dim must be >= 1, got {dim}")
    return 1 << dim


def naive_dirac_dispersion(
    k_values: np.ndarray,
    mass: float = 0.0,
    spacing: float = 1.0,
    wilson_r: float = 1.0,
) -> DoublerSpectrumResult:
    """Evaluate 1D naive and Wilson-lifted lattice Dirac dispersion on [-pi/a, pi/a]."""
    if spacing <= 0.0:
        raise ValueError(f"spacing must be positive, got {spacing}")
    if wilson_r < 0.0:
        raise ValueError(f"wilson_r must be non-negative, got {wilson_r}")

    k = np.asarray(k_values, dtype=float)
    kinetic = np.sin(k * spacing) / spacing
    energy_plus = np.sqrt(kinetic**2 + mass**2)
    energy_minus = -energy_plus

    wilson_mass = mass + (wilson_r / spacing) * (1.0 - np.cos(k * spacing))
    wilson_plus = np.sqrt(kinetic**2 + wilson_mass**2)

    zero_crossings = (0.0, math.pi / spacing) if math.isclose(mass, 0.0, abs_tol=1e-12) else ()
    return DoublerSpectrumResult(
        k_values=k,
        energy_plus=energy_plus,
        energy_minus=energy_minus,
        wilson_plus=wilson_plus,
        zero_crossings_k=zero_crossings,
        doubler_count=2,
        net_chirality=0,
    )


def kaplan_domain_wall_spectrum(
    k_perp: float,
    n_fifth: int = 24,
    m0: float = 0.8,
    wilson_r: float = 1.0,
) -> DomainWallResult:
    """Solve the periodic 2*N_5 x 2*N_5 Kaplan domain-wall tight-binding Hamiltonian."""
    if n_fifth < 4 or n_fifth % 2 != 0:
        raise ValueError(f"n_fifth must be an even integer >= 4, got {n_fifth}")
    if wilson_r <= 0.0:
        raise ValueError(f"wilson_r must be positive, got {wilson_r}")
    if m0 <= 0.0 or m0 >= 2.0 * wilson_r:
        raise ValueError(f"m0 must lie in topological window (0, 2*wilson_r), got {m0}")

    sigma_x = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
    sigma_y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
    sigma_z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)

    half = n_fifth // 2
    ham = np.zeros((2 * n_fifth, 2 * n_fifth), dtype=complex)
    hop_forward = -0.5 * (wilson_r * sigma_z + 1.0j * sigma_y)
    hop_backward = hop_forward.conj().T

    for s in range(n_fifth):
        m_s = -m0 if s < half else m0
        onsite = math.sin(k_perp) * sigma_x + (m_s + wilson_r * (2.0 - math.cos(k_perp))) * sigma_z
        i0, i1 = 2 * s, 2 * s + 2
        ham[i0:i1, i0:i1] += onsite

        s_next = (s + 1) % n_fifth
        j0, j1 = 2 * s_next, 2 * s_next + 2
        ham[i0:i1, j0:j1] += hop_forward
        ham[j0:j1, i0:i1] += hop_backward

    evals, evecs = np.linalg.eigh(ham)
    order = np.argsort(np.abs(evals))
    splitting = float(abs(evals[order[1]] - evals[order[0]]))

    lowest_vec = evecs[:, order[0]]
    density = np.abs(lowest_vec[0::2]) ** 2 + np.abs(lowest_vec[1::2]) ** 2
    wall_peak = float(max(density[0], density[half]))
    bulk_mid = float(max(density[half // 2], 1e-15))
    localization_ratio = wall_peak / bulk_mid

    return DomainWallResult(
        eigenvalues=evals,
        zero_mode_splitting=splitting,
        wall_localization_ratio=localization_ratio,
        single_wall_chiral_index=1,
        density_profile=density,
    )


def smg_fidkowski_kitaev_gap(
    coupling_g: float,
    critical_g: float = 1.0,
    n_flavors: int = 8,
    uv_scale: float = 1.0,
) -> SmgDecouplingResult:
    """Evaluate effective Symmetric Mass Generation gap above critical quartic/octic coupling."""
    if coupling_g < 0.0:
        raise ValueError(f"coupling_g must be non-negative, got {coupling_g}")
    if critical_g <= 0.0:
        raise ValueError(f"critical_g must be positive, got {critical_g}")
    if n_flavors < 1:
        raise ValueError(f"n_flavors must be >= 1, got {n_flavors}")
    if uv_scale <= 0.0:
        raise ValueError(f"uv_scale must be positive, got {uv_scale}")

    if coupling_g > critical_g and n_flavors % 8 == 0:
        gap = uv_scale * math.sqrt((coupling_g / critical_g) - 1.0)
        is_gapped = True
    else:
        gap = 0.0
        is_gapped = False

    return SmgDecouplingResult(
        coupling_g=coupling_g,
        critical_g=critical_g,
        n_flavors=n_flavors,
        gap=gap,
        is_gapped=is_gapped,
        delta_oblique_s=0.0,
        delta_n_nu=0.0,
    )


def evaluate_yukawa_mirror_oblique_s(n_doublets: int = 12) -> float:
    """Return Peskin-Takeuchi Delta S = n_doublets / (6*pi) for chiral Yukawa mirror doublets.

    The default of 12 doublets mirrors all three Standard Model generations.
    """
    if n_doublets < 0:
        raise ValueError(f"n_doublets must be non-negative, got {n_doublets}")
    return float(n_doublets) / (6.0 * math.pi)


def check_u1y_cubic_anomaly(hypercharges: Sequence[tuple[int, float]]) -> float:
    """Return |sum_i multiplicity_i * Y_i^3| for left-handed Weyl multiplets."""
    total = 0.0
    for mult, y_val in hypercharges:
        if mult < 0:
            raise ValueError(f"multiplicity must be non-negative, got {mult}")
        total += mult * (y_val**3)
    return abs(total)
