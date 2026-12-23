"""4+1D Kaplan domain-wall Wilson-Dirac fermions and 3+1D Weyl boundary chiral index."""

from __future__ import annotations

from dataclasses import dataclass
import itertools
import math
from typing import Sequence

import numpy as np

_IDENTITY_2 = np.eye(2, dtype=complex)
_IDENTITY_4 = np.eye(4, dtype=complex)
_SIGMA_X = np.array([[0.0, 1.0], [1.0, 0.0]], dtype=complex)
_SIGMA_Y = np.array([[0.0, -1.0j], [1.0j, 0.0]], dtype=complex)
_SIGMA_Z = np.array([[1.0, 0.0], [0.0, -1.0]], dtype=complex)

# 4D Euclidean Hermitian Clifford generators: {GAMMA_mu, GAMMA_nu} = 2 * delta_{mu,nu} * I_4.
GAMMA_0: np.ndarray = np.kron(_SIGMA_X, _IDENTITY_2)
GAMMA_1: np.ndarray = np.kron(_SIGMA_Y, _SIGMA_X)
GAMMA_2: np.ndarray = np.kron(_SIGMA_Y, _SIGMA_Y)
GAMMA_3: np.ndarray = np.kron(_SIGMA_Y, _SIGMA_Z)
GAMMA_5: np.ndarray = -(GAMMA_0 @ GAMMA_1 @ GAMMA_2 @ GAMMA_3)  # diag(+I_2, -I_2) = sigma_z (x) I_2

# Wick-rotated 4+1D real-time Dirac Hamiltonian matrices:
# H(k_perp, k_s) = sum_{j=x,y,z} sin(k_j) ALPHA_j + sin(k_s) ALPHA_5 + M(k_perp, k_s) BETA.
# Note GAMMA_0 @ GAMMA_A is anti-Hermitian for Hermitian anticommuting GAMMA_0, GAMMA_A;
# multiplying by -i yields Hermitian unitary ALPHA_A satisfying {ALPHA_A, ALPHA_B} = 2 delta_{AB} I_4
# and i * BETA @ ALPHA_5 = +GAMMA_5.
BETA: np.ndarray = GAMMA_0
ALPHA_X: np.ndarray = -1.0j * (GAMMA_0 @ GAMMA_1)  # sigma_z (x) sigma_x
ALPHA_Y: np.ndarray = -1.0j * (GAMMA_0 @ GAMMA_2)  # sigma_z (x) sigma_y
ALPHA_Z: np.ndarray = -1.0j * (GAMMA_0 @ GAMMA_3)  # sigma_z (x) sigma_z
ALPHA_5: np.ndarray = -1.0j * (GAMMA_0 @ GAMMA_5)  # -sigma_y (x) I_2

# 3+1D spin matrices I_2 (x) sigma_j commuting with GAMMA_5 (helicity operator on each Weyl sector).
SPIN_X_4D: np.ndarray = np.kron(_IDENTITY_2, _SIGMA_X)
SPIN_Y_4D: np.ndarray = np.kron(_IDENTITY_2, _SIGMA_Y)
SPIN_Z_4D: np.ndarray = np.kron(_IDENTITY_2, _SIGMA_Z)

# Time-reversal invariant momenta (TRIM) on the 3D wall Brillouin zone and 4D bulk Brillouin zone.
TRIM_3D: tuple[tuple[float, float, float], ...] = tuple(
    itertools.product((0.0, math.pi), repeat=3)  # type: ignore[arg-type]
)
TRIM_4D: tuple[tuple[float, float, float, float], ...] = tuple(
    itertools.product((0.0, math.pi), repeat=4)  # type: ignore[arg-type]
)

# A single 3+1D Weyl fermion is a 2-component spinor (two degenerate spin states at each 3D TRIM).
WEYL_SPINOR_COMPONENTS_3P1D: int = 2


@dataclass(frozen=True)
class DiracAlgebra4dCheck:
    """Residual summary for the 4D Euclidean Clifford algebra and 4+1D Dirac Hamiltonian generators."""

    euclidean_clifford_max_residual: float
    hamiltonian_clifford_max_residual: float
    hermiticity_max_residual: float
    unitarity_squares_max_residual: float
    gamma5_commutes_with_h3d_residual: float
    gamma5_anticommutes_with_s_chain_residual: float
    chiral_projector_identity_residual: float
    is_valid: bool


@dataclass(frozen=True)
class DomainWall4dSpectrumResult:
    """Spectrum and spatial localization summary of the periodic 4+1D Kaplan domain-wall Hamiltonian."""

    k_perp: tuple[float, float, float]
    n_fifth: int
    eigenvalues: np.ndarray
    low_energy_quartet: tuple[float, float, float, float]
    zero_mode_splitting: float
    bulk_gap: float
    wall_localization_ratio: float
    density_profile: np.ndarray


@dataclass(frozen=True)
class TrimContribution4d:
    """Zero-mode and signed 3+1D Weyl chirality summary at one 3D time-reversal invariant momentum."""

    k_perp: tuple[float, float, float]
    n_pi: int
    jacobian_sign: int
    zero_mode_count: int
    wall_gamma5_expectation: float
    wall_chiral_contribution: float
    antiwall_chiral_contribution: float


@dataclass(frozen=True)
class ChiralIndex4dResult:
    """Signed 3+1D Weyl chiral index on the s = 0 domain wall versus independent 4+1D bulk topology."""

    boundary_index: int
    boundary_index_raw: float
    antiwall_index: int
    antiwall_index_raw: float
    bulk_index: int
    bulk_winding_difference: float
    trim_contributions: tuple[TrimContribution4d, ...]
    active_trim: tuple[tuple[float, float, float], ...]


@dataclass(frozen=True)
class WeylDirectionDispersion:
    """3+1D Weyl cone dispersion E(|k_perp|) along one crystallographic direction near k_perp = (0, 0, 0)."""

    direction_label: str
    unit_vector: tuple[float, float, float]
    k_magnitudes: np.ndarray
    wall_energy_plus: np.ndarray
    wall_energy_minus: np.ndarray
    full_energy_plus: np.ndarray
    phase_velocity_small_k: float
    group_velocity_fit: float
    wall_gamma5_mean: float
    positive_branch_helicity: float


@dataclass(frozen=True)
class WeylConeDispersionResult:
    """Isotropy, chirality, and dispersion summary of the s = 0 wall 3+1D Weyl cone across [100], [110], [111]."""

    n_fifth: int
    m0: float
    wilson_r: float
    zero_mode_splitting: float
    bulk_gap: float
    directions: dict[str, WeylDirectionDispersion]
    mean_velocity: float
    max_velocity_anisotropy: float


@dataclass(frozen=True)
class WeylSplittingScalingResult:
    """Exponential decay of the wall/anti-wall overlap splitting Delta_0(N_5) versus fifth-dimension size N_5."""

    n_fifth_values: tuple[int, ...]
    splittings: tuple[float, ...]
    fitted_decay_rate_per_site: float
    analytic_decay_rate_per_site: float


def verify_dirac_algebra_4d(tol: float = 1e-12) -> DiracAlgebra4dCheck:
    """Verify Clifford anticommutators, Hermiticity, and 3+1D Weyl chirality identities of the 4x4 matrices."""
    if tol <= 0.0:
        raise ValueError(f"tol must be positive, got {tol}")

    euclidean = (GAMMA_0, GAMMA_1, GAMMA_2, GAMMA_3, GAMMA_5)
    hamiltonian = (BETA, ALPHA_X, ALPHA_Y, ALPHA_Z, ALPHA_5)

    euc_res = 0.0
    for i, ga in enumerate(euclidean):
        for j, gb in enumerate(euclidean):
            target = 2.0 * _IDENTITY_4 if i == j else np.zeros((4, 4), dtype=complex)
            euc_res = max(euc_res, float(np.linalg.norm(ga @ gb + gb @ ga - target)))

    ham_res = 0.0
    for i, ha in enumerate(hamiltonian):
        for j, hb in enumerate(hamiltonian):
            target = 2.0 * _IDENTITY_4 if i == j else np.zeros((4, 4), dtype=complex)
            ham_res = max(ham_res, float(np.linalg.norm(ha @ hb + hb @ ha - target)))

    herm_res = max(float(np.linalg.norm(mat - mat.conj().T)) for mat in (*euclidean, *hamiltonian))
    sq_res = max(float(np.linalg.norm(mat @ mat - _IDENTITY_4)) for mat in (*euclidean, *hamiltonian))

    comm_h3d_res = max(
        float(np.linalg.norm(GAMMA_5 @ alpha - alpha @ GAMMA_5)) for alpha in (ALPHA_X, ALPHA_Y, ALPHA_Z)
    )
    anticomm_s_res = max(
        float(np.linalg.norm(GAMMA_5 @ BETA + BETA @ GAMMA_5)),
        float(np.linalg.norm(GAMMA_5 @ ALPHA_5 + ALPHA_5 @ GAMMA_5)),
    )
    # Verify i * BETA @ ALPHA_5 == +GAMMA_5, linking 5th-dimension hopping directly to GAMMA_5 chirality.
    proj_res = float(np.linalg.norm(1.0j * (BETA @ ALPHA_5) - GAMMA_5))

    max_all = max(euc_res, ham_res, herm_res, sq_res, comm_h3d_res, anticomm_s_res, proj_res)
    return DiracAlgebra4dCheck(
        euclidean_clifford_max_residual=euc_res,
        hamiltonian_clifford_max_residual=ham_res,
        hermiticity_max_residual=herm_res,
        unitarity_squares_max_residual=sq_res,
        gamma5_commutes_with_h3d_residual=comm_h3d_res,
        gamma5_anticommutes_with_s_chain_residual=anticomm_s_res,
        chiral_projector_identity_residual=proj_res,
        is_valid=max_all <= tol,
    )


def domain_wall_4d_hamiltonian(
    k_perp: Sequence[float],
    n_fifth: int,
    m_first: float,
    m_second: float,
    wilson_r: float = 1.0,
) -> np.ndarray:
    """Build the periodic 4*N_5 x 4*N_5 Wilson-Dirac Hamiltonian parameterized by k_perp = (k_x, k_y, k_z).

    The mass profile is m(s) = m_first on 0 <= s < N_5 // 2 and m(s) = m_second on N_5 // 2 <= s < N_5,
    creating a domain wall across (N_5 - 1, 0) and an anti-wall across (N_5 // 2 - 1, N_5 // 2).
    """
    if len(k_perp) != 3:
        raise ValueError(f"k_perp must have 3 components (k_x, k_y, k_z), got length {len(k_perp)}")
    if n_fifth < 4 or n_fifth % 2 != 0:
        raise ValueError(f"n_fifth must be an even integer >= 4, got {n_fifth}")
    if wilson_r <= 0.0:
        raise ValueError(f"wilson_r must be positive, got {wilson_r}")

    kx, ky, kz = float(k_perp[0]), float(k_perp[1]), float(k_perp[2])
    h_3d = math.sin(kx) * ALPHA_X + math.sin(ky) * ALPHA_Y + math.sin(kz) * ALPHA_Z
    wilson_perp = wilson_r * (4.0 - math.cos(kx) - math.cos(ky) - math.cos(kz))

    hop_forward = -0.5 * (wilson_r * BETA + 1.0j * ALPHA_5)
    hop_backward = hop_forward.conj().T

    ham = np.zeros((4 * n_fifth, 4 * n_fifth), dtype=complex)
    half = n_fifth // 2
    for s in range(n_fifth):
        m_s = m_first if s < half else m_second
        i0, i1 = 4 * s, 4 * s + 4
        ham[i0:i1, i0:i1] += h_3d + (m_s + wilson_perp) * BETA
        s_next = (s + 1) % n_fifth
        j0, j1 = 4 * s_next, 4 * s_next + 4
        ham[i0:i1, j0:j1] += hop_forward
        ham[j0:j1, i0:i1] += hop_backward
    return ham


def wilson_dirac_4d_second_chern_number(mass: float, wilson_r: float = 1.0) -> int:
    """Return the exact 4D Wilson-Dirac bulk second Chern number C_2(m, r) via the 16-TRIM parity sum.

    By the Golterman-Jansen-Kaplan (1993) / Qi-Hughes-Zhang (2008) index formula, the mapping degree of
    d_hat: T^4 -> S^4 for H(k) = sum_{a=1}^4 sin(k_a) Gamma_a + M(k) Gamma_0 equals
        C_2(m, r) = -(1 / 2) * sum_{K in {0, pi}^4} (-1)^{n_pi(K)} sign(M(K)),
    yielding (0, +1, -3, +3, -1, 0) across the mass windows separated by m/r in {0, -2, -4, -6, -8}.
    """
    if wilson_r <= 0.0:
        raise ValueError(f"wilson_r must be positive, got {wilson_r}")

    delta_mu = min(abs(mass / wilson_r + shift) for shift in (0.0, 2.0, 4.0, 6.0, 8.0))
    if delta_mu < 1e-9:
        raise ValueError(
            f"mass {mass} (m/r = {mass / wilson_r:.6g}) sits on a gapless 4D topological transition"
        )

    total = 0.0
    for k4 in TRIM_4D:
        n_pi = sum(1 for comp in k4 if comp > 1.0)
        m_k = mass + wilson_r * (4.0 - sum(math.cos(comp) for comp in k4))
        sign_m = 1.0 if m_k > 0.0 else -1.0
        total += -0.5 * ((-1) ** n_pi) * sign_m
    return int(round(total))


def wilson_dirac_4d_winding_integral(mass: float, wilson_r: float = 1.0, n_grid: int = 20) -> float:
    """Numerically integrate the 4-torus S^4 winding degree of the uniform 4D Wilson-Dirac bulk.

    Evaluates -(3 / (8 * pi^2)) * int_{[-pi, pi)^4} d^4k det([d, d_k1 d, d_k2 d, d_k3 d, d_k4 d]) / |d|^5
    by reducing the even integrand to [0, pi]^4 with a smooth periodic coordinate clustering near 0 and pi.
    """
    if wilson_r <= 0.0:
        raise ValueError(f"wilson_r must be positive, got {wilson_r}")
    if n_grid < 6:
        raise ValueError(f"n_grid must be >= 6, got {n_grid}")

    delta_mu = min(abs(mass / wilson_r + shift) for shift in (0.0, 2.0, 4.0, 6.0, 8.0))
    if delta_mu < 1e-3:
        raise ValueError(
            f"mass {mass} (m/r = {mass / wilson_r:.4g}) is too close to a 4D topological transition to resolve"
        )

    scale = min(1.0, wilson_r * delta_mu, math.sqrt(delta_mu))
    alpha = max(0.0, 1.0 - scale)

    u = np.pi * (np.arange(n_grid) + 0.5) / n_grid
    k = u - 0.5 * alpha * np.sin(2.0 * u)
    dk_du = 1.0 - alpha * np.cos(2.0 * u)

    c = np.cos(k)
    s2 = np.sin(k) ** 2

    c1, c2, c3, c4 = np.meshgrid(c, c, c, c, indexing="ij")
    s1, s2, s3, s4 = np.meshgrid(s2, s2, s2, s2, indexing="ij")
    j1, j2, j3, j4 = np.meshgrid(dk_du, dk_du, dk_du, dk_du, indexing="ij")
    jacobian = j1 * j2 * j3 * j4

    mass_term = mass + wilson_r * (4.0 - c1 - c2 - c3 - c4)
    numerator = mass_term * c1 * c2 * c3 * c4 - wilson_r * (
        s1 * c2 * c3 * c4 + c1 * s2 * c3 * c4 + c1 * c2 * s3 * c4 + c1 * c2 * c3 * s4
    )
    denominator = (mass_term**2 + s1 + s2 + s3 + s4) ** 2.5
    du4 = (math.pi / n_grid) ** 4
    # Evenness in each k_mu gives int_{[-pi, pi)^4} = 16 * int_{[0, pi]^4}.
    return float(-3.0 / (8.0 * math.pi**2) * 16.0 * np.sum((numerator / denominator) * jacobian) * du4)


def domain_wall_4d_chiral_index(
    m_first: float,
    m_second: float,
    n_fifth: int = 24,
    wilson_r: float = 1.0,
    zero_tol: float = 0.05,
    winding_grid: int = 16,
) -> ChiralIndex4dResult:
    """Calculate the signed 3+1D Weyl chiral index on the s = 0 wall and verify against 4+1D bulk topology.

    At each of the eight 3D TRIM K in {0, pi}^3, H_3D(K + q) = sum_j cos(K_j) q_j ALPHA_j + O(q^2), so a
    2-component wall zero-mode doublet carries 3+1D Weyl chirality (-1)^{n_pi(K)} * Tr_wall(GAMMA_5) / 2.
    """
    if n_fifth < 12 or n_fifth % 4 != 0:
        raise ValueError(f"n_fifth must be a multiple of 4 and >= 12, got {n_fifth}")
    if wilson_r <= 0.0:
        raise ValueError(f"wilson_r must be positive, got {wilson_r}")
    if zero_tol <= 0.0:
        raise ValueError(f"zero_tol must be positive, got {zero_tol}")

    sites = np.arange(n_fifth) + 0.5
    near_wall = np.repeat(np.minimum(sites, n_fifth - sites) < n_fifth / 4, 4)
    chirality = np.kron(np.eye(n_fifth), GAMMA_5)

    wall_total = 0.0
    antiwall_total = 0.0
    trim_records: list[TrimContribution4d] = []
    active_trim: list[tuple[float, float, float]] = []

    for k_trim in TRIM_3D:
        n_pi = sum(1 for comp in k_trim if comp > 1.0)
        jac_sign = -1 if (n_pi % 2 == 1) else 1
        evals, evecs = np.linalg.eigh(domain_wall_4d_hamiltonian(k_trim, n_fifth, m_first, m_second, wilson_r))
        modes = evecs[:, np.abs(evals) < zero_tol]
        n_zero = int(modes.shape[1])

        if n_zero > 0:
            density = np.sum(modes.conj() * (chirality @ modes), axis=1).real
            wall_g5 = float(density[near_wall].sum()) / float(WEYL_SPINOR_COMPONENTS_3P1D)
            antiwall_g5 = float(density[~near_wall].sum()) / float(WEYL_SPINOR_COMPONENTS_3P1D)
        else:
            wall_g5 = 0.0
            antiwall_g5 = 0.0

        wall_contrib = float(jac_sign) * wall_g5
        antiwall_contrib = float(jac_sign) * antiwall_g5
        wall_total += wall_contrib
        antiwall_total += antiwall_contrib

        trim_records.append(
            TrimContribution4d(
                k_perp=k_trim,
                n_pi=n_pi,
                jacobian_sign=jac_sign,
                zero_mode_count=n_zero,
                wall_gamma5_expectation=wall_g5,
                wall_chiral_contribution=wall_contrib,
                antiwall_chiral_contribution=antiwall_contrib,
            )
        )
        if abs(wall_contrib) > 0.25:
            active_trim.append(k_trim)

    c2_first = wilson_dirac_4d_second_chern_number(m_first, wilson_r)
    c2_second = wilson_dirac_4d_second_chern_number(m_second, wilson_r)
    bulk_index = c2_first - c2_second

    w_first = wilson_dirac_4d_winding_integral(m_first, wilson_r, n_grid=winding_grid)
    w_second = wilson_dirac_4d_winding_integral(m_second, wilson_r, n_grid=winding_grid)
    bulk_winding_diff = w_first - w_second

    if abs(wall_total - bulk_index) > 0.25:
        raise ValueError(
            f"index not resolved (wall {wall_total:.3f}, bulk {bulk_index}); increase n_fifth or the bulk gap"
        )

    return ChiralIndex4dResult(
        boundary_index=int(round(wall_total)),
        boundary_index_raw=wall_total,
        antiwall_index=int(round(antiwall_total)),
        antiwall_index_raw=antiwall_total,
        bulk_index=bulk_index,
        bulk_winding_difference=bulk_winding_diff,
        trim_contributions=tuple(trim_records),
        active_trim=tuple(active_trim),
    )


def kaplan_domain_wall_4d_spectrum(
    k_perp: Sequence[float] = (0.0, 0.0, 0.0),
    n_fifth: int = 24,
    m0: float = 0.8,
    wilson_r: float = 1.0,
) -> DomainWall4dSpectrumResult:
    """Solve the periodic 4*N_5 x 4*N_5 Kaplan domain-wall spectrum in the single-Weyl window (0, 2*r)."""
    if len(k_perp) != 3:
        raise ValueError(f"k_perp must have 3 components (k_x, k_y, k_z), got length {len(k_perp)}")
    if n_fifth < 4 or n_fifth % 2 != 0:
        raise ValueError(f"n_fifth must be an even integer >= 4, got {n_fifth}")
    if wilson_r <= 0.0:
        raise ValueError(f"wilson_r must be positive, got {wilson_r}")
    if m0 <= 0.0 or m0 >= 2.0 * wilson_r:
        raise ValueError(f"m0 must lie in topological window (0, 2*wilson_r), got {m0}")

    half = n_fifth // 2
    ham = domain_wall_4d_hamiltonian(k_perp, n_fifth, -m0, m0, wilson_r)
    evals, evecs = np.linalg.eigh(ham)

    order = np.argsort(np.abs(evals))
    quartet_vals = np.sort(evals[order[:4]])
    splitting = float(quartet_vals[2] - quartet_vals[1])
    bulk_gap = float(abs(evals[order[4]]))

    # Average spatial probability density across the SU(2)-degenerate low-energy quartet so the profile
    # is invariant under unitary rotations inside each degenerate spin doublet.
    quartet_vecs = evecs[:, order[:4]]
    site_density = np.sum(np.abs(quartet_vecs) ** 2, axis=1).reshape(n_fifth, 4).sum(axis=1) / 4.0

    wall_peak = float(max(site_density[-1], site_density[0], site_density[half - 1], site_density[half]))
    bulk_mid = float(max(site_density[half // 2], site_density[half + half // 2], 1e-15))
    localization_ratio = wall_peak / bulk_mid

    return DomainWall4dSpectrumResult(
        k_perp=(float(k_perp[0]), float(k_perp[1]), float(k_perp[2])),
        n_fifth=n_fifth,
        eigenvalues=evals,
        low_energy_quartet=(
            float(quartet_vals[0]),
            float(quartet_vals[1]),
            float(quartet_vals[2]),
            float(quartet_vals[3]),
        ),
        zero_mode_splitting=splitting,
        bulk_gap=bulk_gap,
        wall_localization_ratio=localization_ratio,
        density_profile=site_density,
    )


def analytic_wall_decay_rate(m0: float, wilson_r: float = 1.0) -> float:
    """Return the exact spatial exponential decay rate kappa per 5th-dimension site in (0, 2*wilson_r)."""
    if wilson_r <= 0.0:
        raise ValueError(f"wilson_r must be positive, got {wilson_r}")
    if m0 <= 0.0 or m0 >= 2.0 * wilson_r:
        raise ValueError(f"m0 must lie in topological window (0, 2*wilson_r), got {m0}")

    a_coef = 0.5 * (wilson_r + 1.0)
    c_coef = 0.5 * (wilson_r - 1.0)

    # Domain s >= 0 (mass -m0): normalizable solutions have |z| < 1.
    b_neg = -(-m0 + wilson_r)
    disc_neg = b_neg**2 - 4.0 * a_coef * c_coef
    if disc_neg >= 0.0:
        root_1 = (-b_neg + math.sqrt(disc_neg)) / (2.0 * a_coef)
        root_2 = (-b_neg - math.sqrt(disc_neg)) / (2.0 * a_coef)
        z_neg = max(abs(root_1), abs(root_2))
    else:
        z_neg = math.sqrt(abs(c_coef / a_coef))

    # Domain s < 0 (mass +m0): decaying backward into s -> -infinity uses root with |z| > 1 (rate 1/|z|).
    b_pos = -(m0 + wilson_r)
    disc_pos = b_pos**2 - 4.0 * a_coef * c_coef
    root_p1 = (-b_pos + math.sqrt(disc_pos)) / (2.0 * a_coef)
    root_p2 = (-b_pos - math.sqrt(disc_pos)) / (2.0 * a_coef)
    z_pos_inv = min(1.0 / abs(z) for z in (root_p1, root_p2) if abs(z) > 1.0)

    z_slowest = max(z_neg, z_pos_inv)
    return -math.log(z_slowest)


def evaluate_weyl_cone_dispersion_4d(
    n_fifth: int = 32,
    m0: float = 0.8,
    wilson_r: float = 1.0,
    k_magnitudes: Sequence[float] = (0.002, 0.005, 0.01, 0.015, 0.02, 0.03, 0.04),
) -> WeylConeDispersionResult:
    """Evaluate the 3+1D Weyl cone dispersion E(|k_perp|) on the s = 0 wall along [100], [110], and [111]."""
    if n_fifth < 8 or n_fifth % 4 != 0:
        raise ValueError(f"n_fifth must be a multiple of 4 and >= 8, got {n_fifth}")
    if wilson_r <= 0.0:
        raise ValueError(f"wilson_r must be positive, got {wilson_r}")
    if m0 <= 0.0 or m0 >= 2.0 * wilson_r:
        raise ValueError(f"m0 must lie in topological window (0, 2*wilson_r), got {m0}")

    q_arr = np.asarray(k_magnitudes, dtype=float)
    if q_arr.ndim != 1 or q_arr.size < 2 or np.any(q_arr <= 0.0):
        raise ValueError("k_magnitudes must be a 1D sequence of at least 2 positive momenta")
    if not np.all(np.diff(q_arr) > 0.0):
        raise ValueError("k_magnitudes must be strictly increasing")

    origin_spec = kaplan_domain_wall_4d_spectrum((0.0, 0.0, 0.0), n_fifth=n_fifth, m0=m0, wilson_r=wilson_r)
    if float(q_arr[-1]) >= 0.5 * origin_spec.bulk_gap:
        raise ValueError(
            f"max k_magnitude {q_arr[-1]:.4f} must stay well below half the bulk gap ({0.5 * origin_spec.bulk_gap:.4f})"
        )

    sites = np.arange(n_fifth) + 0.5
    near_wall = np.repeat(np.minimum(sites, n_fifth - sites) < n_fifth / 4, 4)
    gamma5_full = np.kron(np.eye(n_fifth), GAMMA_5)
    eye_n5 = np.eye(n_fifth)

    raw_dirs: dict[str, tuple[float, float, float]] = {
        "100": (1.0, 0.0, 0.0),
        "110": (1.0 / math.sqrt(2.0), 1.0 / math.sqrt(2.0), 0.0),
        "111": (1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0), 1.0 / math.sqrt(3.0)),
    }

    dir_results: dict[str, WeylDirectionDispersion] = {}
    small_k_velocities: list[float] = []

    for label, u_vec in raw_dirs.items():
        helicity_4d = u_vec[0] * SPIN_X_4D + u_vec[1] * SPIN_Y_4D + u_vec[2] * SPIN_Z_4D
        helicity_full = np.kron(eye_n5, helicity_4d)

        wall_plus = np.zeros_like(q_arr)
        wall_minus = np.zeros_like(q_arr)
        full_plus = np.zeros_like(q_arr)
        gamma5_vals = np.zeros_like(q_arr)
        helicity_vals = np.zeros_like(q_arr)

        for idx, q_val in enumerate(q_arr):
            k_vec = (q_val * u_vec[0], q_val * u_vec[1], q_val * u_vec[2])
            evals, evecs = np.linalg.eigh(domain_wall_4d_hamiltonian(k_vec, n_fifth, -m0, m0, wilson_r))

            low_order = np.argsort(np.abs(evals))[:4]
            low_evals = evals[low_order]
            low_vecs = evecs[:, low_order]
            full_plus[idx] = float(np.min(low_evals[low_evals > 0.0]))

            # Isolate the 2-component s = 0 wall subspace from the 4D wall+antiwall low-energy quartet.
            p_wall_sub = low_vecs[near_wall, :].conj().T @ low_vecs[near_wall, :]
            _, p_vecs = np.linalg.eigh(p_wall_sub)
            w_sub = p_vecs[:, -2:]
            wall_basis = low_vecs @ w_sub

            h_wall_2x2 = w_sub.conj().T @ np.diag(low_evals) @ w_sub
            ew, uw = np.linalg.eigh(h_wall_2x2)
            wall_minus[idx] = float(ew[0])
            wall_plus[idx] = float(ew[1])

            gamma5_vals[idx] = float(np.trace(wall_basis.conj().T @ (gamma5_full @ wall_basis)).real / 2.0)
            psi_plus = wall_basis @ uw[:, 1]
            helicity_vals[idx] = float(np.vdot(psi_plus, helicity_full @ psi_plus).real)

        slope, _ = np.polyfit(q_arr, wall_plus, 1)
        c_small = float(wall_plus[0] / q_arr[0])
        small_k_velocities.append(c_small)

        dir_results[label] = WeylDirectionDispersion(
            direction_label=label,
            unit_vector=u_vec,
            k_magnitudes=q_arr.copy(),
            wall_energy_plus=wall_plus,
            wall_energy_minus=wall_minus,
            full_energy_plus=full_plus,
            phase_velocity_small_k=c_small,
            group_velocity_fit=float(slope),
            wall_gamma5_mean=float(np.mean(gamma5_vals)),
            positive_branch_helicity=float(np.mean(helicity_vals)),
        )

    mean_c = float(np.mean(small_k_velocities))
    aniso = float((max(small_k_velocities) - min(small_k_velocities)) / mean_c)
    return WeylConeDispersionResult(
        n_fifth=n_fifth,
        m0=m0,
        wilson_r=wilson_r,
        zero_mode_splitting=origin_spec.zero_mode_splitting,
        bulk_gap=origin_spec.bulk_gap,
        directions=dir_results,
        mean_velocity=mean_c,
        max_velocity_anisotropy=aniso,
    )


def evaluate_weyl_splitting_scaling_4d(
    n_fifth_values: Sequence[int] = (8, 12, 16, 20, 24, 32, 40),
    m0: float = 0.8,
    wilson_r: float = 1.0,
) -> WeylSplittingScalingResult:
    """Measure exponential decay of the k_perp = 0 wall/anti-wall overlap splitting versus N_5."""
    if len(n_fifth_values) < 2:
        raise ValueError("n_fifth_values must contain at least 2 sizes")

    n_tuple = tuple(int(n) for n in n_fifth_values)
    splittings: list[float] = []
    for n_val in n_tuple:
        spec = kaplan_domain_wall_4d_spectrum((0.0, 0.0, 0.0), n_fifth=n_val, m0=m0, wilson_r=wilson_r)
        splittings.append(spec.zero_mode_splitting)

    # Splitting tunnels across half the periodic ring (distance N_5 / 2), so Delta_0(N_5) ~ C * exp(-kappa * N_5 / 2).
    half_widths = 0.5 * np.asarray(n_tuple, dtype=float)
    log_splits = np.log(np.maximum(np.asarray(splittings, dtype=float), 1e-300))
    slope, _ = np.polyfit(half_widths, log_splits, 1)

    return WeylSplittingScalingResult(
        n_fifth_values=n_tuple,
        splittings=tuple(splittings),
        fitted_decay_rate_per_site=float(-slope),
        analytic_decay_rate_per_site=analytic_wall_decay_rate(m0=m0, wilson_r=wilson_r),
    )
