"""H07 Part B: Large-N_f spin-2 collective-mode RPA solver on a 3D cubic scalar lattice."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math
from typing import Literal, Sequence

import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.optimize import brentq

DerivativeStencil = Literal["central", "forward"]
CouplingMode = Literal["shared", "tuned"]

_SPIN2_BASIS = np.array(
    [
        np.diag([1.0, -1.0, 0.0]) / math.sqrt(2.0),
        np.diag([1.0, 1.0, -2.0]) / math.sqrt(6.0),
        np.array([[0.0, 1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]]) / math.sqrt(2.0),
        np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]) / math.sqrt(2.0),
        np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.0], [0.0, 1.0, 0.0]]) / math.sqrt(2.0),
    ],
    dtype=float,
)


@dataclass(frozen=True)
class CollectiveMode:
    """One bound collective pole omega(q) < omega_cont(q) and its helicity weights along q."""

    omega: float
    static_eigenvalue: float
    helicity_0_weight: float
    helicity_1_weight: float
    helicity_2_weight: float
    dominant_helicity: int


@dataclass(frozen=True)
class DirectionDispersion:
    """Small-momentum collective-mode dispersion summary along one crystal direction."""

    direction: str
    q_step1: float
    q_step2: float
    modes_step1: tuple[CollectiveMode, ...]
    modes_step2: tuple[CollectiveMode, ...]
    exponents: tuple[float, ...]
    all_linear_within_tol: bool


@dataclass(frozen=True)
class LatticeSpin2RunResult:
    """Complete H07 Part B gate evaluation for one (L, ma, coupling_mode, stencil) configuration."""

    lattice_size: int
    mass: float
    stencil: DerivativeStencil
    coupling_mode: CouplingMode
    g_e_critical: float
    g_t_critical: float
    g_e: float
    g_t: float
    q0_gaps: tuple[float, ...]
    detuned_minus_1pct_min_gap: float
    detuned_plus_1pct_min_static_eig: float
    tensor_mode_count_100: int
    extra_mode_count_100: int
    tensor_speeds_100: tuple[float, ...]
    dispersions: dict[str, DirectionDispersion]
    min_static_eigenvalue: float
    worst_momentum_index: tuple[int, int, int]
    gate_b1_existence: bool
    gate_b2_protection: bool
    gate_b3_polarizations: bool
    gate_b4_dispersion: bool
    gate_b5_stability: bool
    emergent_candidate: bool


def spin2_frobenius_basis() -> np.ndarray:
    """Return the five 3x3 Frobenius-orthonormal symmetric traceless basis matrices (2 E_g + 3 T_{2g})."""
    return _SPIN2_BASIS.copy()


def _validate_lattice_params(lattice_size: int, mass: float, stencil: DerivativeStencil) -> None:
    if lattice_size < 4 or lattice_size % 2 != 0:
        raise ValueError(f"lattice_size must be an even integer >= 4, got {lattice_size}")
    if mass <= 0.0:
        raise ValueError(f"mass must be strictly positive, got {mass}")
    if stencil not in ("central", "forward"):
        raise ValueError(f"stencil must be 'central' or 'forward', got {stencil!r}")


@lru_cache(maxsize=16)
def _lattice_kinematics(lattice_size: int, mass: float, stencil: DerivativeStencil) -> tuple[np.ndarray, np.ndarray]:
    """Return cached free frequencies omega_k and Fourier derivative factors d_i(k) on the L^3 BZ."""
    q1d = 2.0 * math.pi * np.arange(lattice_size, dtype=float) / float(lattice_size)
    kx, ky, kz = np.meshgrid(q1d, q1d, q1d, indexing="ij")
    omega_k = np.sqrt(
        mass**2 + 4.0 * (np.sin(0.5 * kx) ** 2 + np.sin(0.5 * ky) ** 2 + np.sin(0.5 * kz) ** 2)
    )
    k_vec = np.stack([kx, ky, kz], axis=0)
    if stencil == "central":
        deriv_k = 1.0j * np.sin(k_vec)
    else:
        deriv_k = np.exp(1.0j * k_vec) - 1.0
    return omega_k, deriv_k


def _precompute_bubble_factors(
    lattice_size: int,
    mass: float,
    momentum_index: tuple[int, int, int],
    stencil: DerivativeStencil,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float]:
    """Precompute omega-independent vertex factors V_{a,n}, positive weights pref_n, and poles S_n = (w_k + w_{q-k})^2."""
    omega_k, deriv_k = _lattice_kinematics(lattice_size, mass, stencil)
    idx = np.arange(lattice_size)
    ix = (momentum_index[0] - idx)[:, None, None] % lattice_size
    iy = (momentum_index[1] - idx)[None, :, None] % lattice_size
    iz = (momentum_index[2] - idx)[None, None, :] % lattice_size

    omega_qmk = omega_k[ix, iy, iz]
    deriv_qmk = deriv_k[:, ix, iy, iz]
    vertices = np.einsum("aij,ixyz,jxyz->axyz", _SPIN2_BASIS, deriv_k, deriv_qmk).reshape(5, -1)

    omega_sum = (omega_k + omega_qmk).reshape(-1)
    pref = omega_sum / ((omega_k * omega_qmk).reshape(-1) * float(lattice_size**3))
    s_poles = omega_sum**2
    w_cont = float(np.min(omega_sum))
    return vertices, pref, s_poles, w_cont


def free_response_matrix(
    lattice_size: int,
    mass: float,
    momentum_index: tuple[int, int, int],
    omega: float = 0.0,
    stencil: DerivativeStencil = "central",
) -> tuple[np.ndarray, float]:
    """Return exact 5x5 one-loop spin-2 response matrix Pi(omega, q) below the two-particle continuum."""
    _validate_lattice_params(lattice_size, mass, stencil)
    vertices, pref, s_poles, w_cont = _precompute_bubble_factors(lattice_size, mass, momentum_index, stencil)
    if abs(omega) >= w_cont:
        raise ValueError(f"|omega| = {abs(omega):.6f} must lie strictly below continuum {w_cont:.6f}")
    kernel = pref / (s_poles - omega**2)
    pi_mat = (vertices * kernel[None, :]) @ vertices.conj().T
    return 0.5 * (pi_mat + pi_mat.conj().T), w_cont


def _signed_momentum_vector(lattice_size: int, momentum_index: tuple[int, int, int]) -> np.ndarray:
    half = lattice_size // 2
    wrapped = [((idx + half) % lattice_size) - half for idx in momentum_index]
    return (2.0 * math.pi / float(lattice_size)) * np.array(wrapped, dtype=float)


def _helicity_weights(operator_vec5: np.ndarray, q_vec: np.ndarray) -> tuple[float, float, float]:
    """Decompose a 5-component traceless symmetric tensor into helicity (0, +-1, +-2) weights along q_vec."""
    q_norm = float(np.linalg.norm(q_vec))
    n_hat = np.array([1.0, 0.0, 0.0]) if q_norm < 1e-14 else (q_vec / q_norm)
    ref = np.array([0.0, 1.0, 0.0]) if abs(n_hat[0]) > 0.9 else np.array([1.0, 0.0, 0.0])
    u1 = np.cross(n_hat, ref)
    u1 /= float(np.linalg.norm(u1))
    u2 = np.cross(n_hat, u1)

    tensor = np.tensordot(operator_vec5, _SPIN2_BASIS, axes=([0], [0]))
    t_norm = float(np.linalg.norm(tensor))
    if t_norm > 0.0:
        tensor = tensor / t_norm

    e0 = math.sqrt(1.5) * (np.outer(n_hat, n_hat) - np.eye(3) / 3.0)
    e1a = (np.outer(u1, n_hat) + np.outer(n_hat, u1)) / math.sqrt(2.0)
    e1b = (np.outer(u2, n_hat) + np.outer(n_hat, u2)) / math.sqrt(2.0)
    e2a = (np.outer(u1, u1) - np.outer(u2, u2)) / math.sqrt(2.0)
    e2b = (np.outer(u1, u2) + np.outer(u2, u1)) / math.sqrt(2.0)

    w0 = float(abs(np.sum(tensor * e0)) ** 2)
    w1 = float(abs(np.sum(tensor * e1a)) ** 2 + abs(np.sum(tensor * e1b)) ** 2)
    w2 = float(abs(np.sum(tensor * e2a)) ** 2 + abs(np.sum(tensor * e2b)) ** 2)
    return w0, w1, w2


def solve_collective_modes(
    lattice_size: int,
    mass: float,
    g_e: float,
    g_t: float,
    momentum_index: tuple[int, int, int],
    stencil: DerivativeStencil = "central",
) -> tuple[tuple[CollectiveMode, ...], np.ndarray, float]:
    """Find all bound poles 0 <= omega < omega_cont solving det[I - g Pi(omega, q)] = 0 at momentum_index."""
    _validate_lattice_params(lattice_size, mass, stencil)
    if g_e < 0.0 or g_t < 0.0:
        raise ValueError("Couplings g_e and g_t must be non-negative")

    vertices, pref, s_poles, w_cont = _precompute_bubble_factors(lattice_size, mass, momentum_index, stencil)
    if g_e == 0.0 and g_t == 0.0:
        return (), np.ones(5, dtype=float), w_cont

    g_vec = np.array([g_e, g_e, g_t, g_t, g_t], dtype=float)
    sg = np.sqrt(g_vec)
    q_vec = _signed_momentum_vector(lattice_size, momentum_index)

    def secular_matrix(om: float) -> np.ndarray:
        kernel = pref / (s_poles - om**2)
        pi_om = (vertices * kernel[None, :]) @ vertices.conj().T
        pi_om = 0.5 * (pi_om + pi_om.conj().T)
        return np.eye(5, dtype=complex) - sg[:, None] * pi_om * sg[None, :]

    m0 = secular_matrix(0.0)
    ev0, vec0 = np.linalg.eigh(m0)

    om_hi = w_cont * (1.0 - 1e-9)
    ev_hi = np.linalg.eigvalsh(secular_matrix(om_hi))

    modes: list[CollectiveMode] = []
    for idx in range(5):
        if abs(ev0[idx]) < 1e-11:
            root = 0.0
            eigvec = vec0[:, idx]
        elif ev0[idx] > 0.0 and ev_hi[idx] < 0.0:
            root = float(
                brentq(
                    lambda om, ch=idx: float(np.linalg.eigvalsh(secular_matrix(om))[ch]),
                    0.0,
                    om_hi,
                    xtol=1e-11,
                    rtol=1e-11,
                )
            )
            _, vr = np.linalg.eigh(secular_matrix(root))
            eigvec = vr[:, idx]
        else:
            continue

        op_vec = np.where(sg > 0.0, eigvec / np.maximum(sg, 1e-30), 0.0)
        w0, w1, w2 = _helicity_weights(op_vec, q_vec)
        dom = int(np.argmax([w0, w1, w2]))
        modes.append(
            CollectiveMode(
                omega=root,
                static_eigenvalue=float(ev0[idx]),
                helicity_0_weight=w0,
                helicity_1_weight=w1,
                helicity_2_weight=w2,
                dominant_helicity=dom,
            )
        )

    modes.sort(key=lambda m: m.omega)
    return tuple(modes), ev0.astype(float), w_cont


def minimum_static_stability_eigenvalue(
    lattice_size: int,
    mass: float,
    g_e: float,
    g_t: float,
    stencil: DerivativeStencil = "central",
    n_quad: int = 24,
) -> tuple[float, tuple[int, int, int]]:
    """Scan all L^3 lattice momenta via 3D FFT and refine the minimum eigenvalue of I - g Pi(0, q) exactly."""
    _validate_lattice_params(lattice_size, mass, stencil)
    if g_e < 0.0 or g_t < 0.0:
        raise ValueError("Couplings g_e and g_t must be non-negative")
    if g_e == 0.0 and g_t == 0.0:
        return 1.0, (0, 0, 0)

    omega_k, deriv_k = _lattice_kinematics(lattice_size, mass, stencil)
    nodes, qweights = leggauss(n_quad)
    dd_over_2w = np.einsum("ixyz,kxyz,xyz->ikxyz", deriv_k, deriv_k.conj(), 0.5 / omega_k)
    accum_x = np.zeros((5, 5, lattice_size, lattice_size, lattice_size), dtype=float)

    for t_node, wt in zip(nodes, qweights):
        tau = (1.0 + float(t_node)) / (2.0 * mass * (1.0 - float(t_node)))
        dtau = 1.0 / (mass * (1.0 - float(t_node)) ** 2)
        exp_wt = np.exp(-omega_k * tau)
        corr_x = np.fft.ifftn(dd_over_2w * exp_wt[None, None, ...], axes=(2, 3, 4)).real
        proj = np.einsum("ikxyz,aij->akjxyz", corr_x, _SPIN2_BASIS)
        bubble_x = np.einsum("akjxyz,jlxyz,bkl->abxyz", proj, corr_x, _SPIN2_BASIS)
        accum_x += (4.0 * float(wt) * dtau) * bubble_x

    pi_all_q = np.fft.fftn(accum_x, axes=(2, 3, 4))
    pi_grid = np.moveaxis(pi_all_q, (0, 1), (-2, -1))
    pi_grid = 0.5 * (pi_grid + np.swapaxes(pi_grid.conj(), -1, -2))

    sg = np.sqrt(np.array([g_e, g_e, g_t, g_t, g_t], dtype=float))
    sec_grid = np.eye(5, dtype=complex)[None, None, None, :, :] - (
        sg[None, None, None, :, None] * pi_grid * sg[None, None, None, None, :]
    )
    min_grid = np.linalg.eigvalsh(sec_grid)[..., 0]

    flat_order = np.argsort(min_grid.reshape(-1))[:12]
    half = lattice_size // 2
    candidates: set[tuple[int, int, int]] = {
        (0, 0, 0),
        (0, 0, half),
        (0, half, half),
        (half, half, half),
    }
    for flat_idx in flat_order:
        ix, iy, iz = np.unravel_index(int(flat_idx), (lattice_size, lattice_size, lattice_size))
        candidates.add((int(ix), int(iy), int(iz)))

    best_eig = math.inf
    best_idx = (0, 0, 0)
    for shift in sorted(candidates):
        pi_exact, _ = free_response_matrix(lattice_size, mass, shift, omega=0.0, stencil=stencil)
        m_exact = np.eye(5, dtype=complex) - sg[:, None] * pi_exact * sg[None, :]
        eig = float(np.linalg.eigvalsh(m_exact)[0])
        if eig < best_eig - 1e-13:
            best_eig = eig
            best_idx = shift
    return best_eig, best_idx


def _filter_acoustic_modes(modes: Sequence[CollectiveMode], static_gap_cutoff: float) -> tuple[CollectiveMode, ...]:
    return tuple(m for m in modes if m.static_eigenvalue < static_gap_cutoff)


def evaluate_lattice_spin2_run(
    lattice_size: int = 32,
    mass: float = 0.5,
    coupling_mode: CouplingMode = "shared",
    stencil: DerivativeStencil = "central",
) -> LatticeSpin2RunResult:
    """Evaluate all pre-registered H07 Part B gates (B1-B5) for one lattice configuration."""
    _validate_lattice_params(lattice_size, mass, stencil)
    if coupling_mode not in ("shared", "tuned"):
        raise ValueError(f"coupling_mode must be 'shared' or 'tuned', got {coupling_mode!r}")

    pi0, _ = free_response_matrix(lattice_size, mass, (0, 0, 0), omega=0.0, stencil=stencil)
    g_e_c = 1.0 / float(pi0[0, 0].real)
    g_t_c = 1.0 / float(pi0[2, 2].real)

    if coupling_mode == "shared":
        g_shared = min(g_e_c, g_t_c)
        g_e, g_t = g_shared, g_shared
        untuned_gap = 1.0 - min(g_e / g_e_c, g_t / g_t_c)
        acoustic_static_cutoff = 0.5 * untuned_gap
        detune_trials = [(0.99 * g_shared, 0.99 * g_shared), (1.01 * g_shared, 1.01 * g_shared)]
    else:
        g_e, g_t = g_e_c, g_t_c
        acoustic_static_cutoff = 0.5
        detune_trials = [
            (0.99 * g_e_c, g_t_c),
            (1.01 * g_e_c, g_t_c),
            (g_e_c, 0.99 * g_t_c),
            (g_e_c, 1.01 * g_t_c),
        ]

    # Gate B1: existence of gapless mode(s) at q = 0 within 1e-3 * m.
    q0_modes, _, _ = solve_collective_modes(lattice_size, mass, g_e, g_t, (0, 0, 0), stencil=stencil)
    q0_gaps = tuple(m.omega for m in q0_modes)
    gap_tol = 1e-3 * mass
    gate_b1 = len(q0_gaps) > 0 and min(q0_gaps) < gap_tol

    # Gate B2: +-1% coupling protection (and single-parameter naturalness).
    minus_gaps: list[float] = []
    plus_min_eigs: list[float] = []
    detuned_ok = coupling_mode == "shared"
    for ge_try, gt_try in detune_trials:
        m_try, ev_try, _ = solve_collective_modes(lattice_size, mass, ge_try, gt_try, (0, 0, 0), stencil=stencil)
        min_ev = float(np.min(ev_try))
        if ge_try < g_e or gt_try < g_t:
            # Measure the detuned sector's gap (modes that remained at 0 only because the other sector wasn't moved
            # do not protect the moved sector).
            moved_gaps = [m.omega for m in m_try if m.omega > 1e-9]
            sector_gap = min(moved_gaps) if moved_gaps else math.inf
            minus_gaps.append(sector_gap)
            if sector_gap >= gap_tol:
                detuned_ok = False
        else:
            plus_min_eigs.append(min_ev)
            if min_ev < -1e-6 or not any(m.omega < gap_tol for m in m_try):
                detuned_ok = False

    # Directions [100], [110], [111] for Gates B3 and B4.
    directions = {
        "[100]": (1, 0, 0),
        "[110]": (1, 1, 0),
        "[111]": (1, 1, 1),
    }
    dispersions: dict[str, DirectionDispersion] = {}
    for label, u_vec in directions.items():
        u2_vec = (2 * u_vec[0], 2 * u_vec[1], 2 * u_vec[2])
        q1 = float(np.linalg.norm(_signed_momentum_vector(lattice_size, u_vec)))
        q2 = float(np.linalg.norm(_signed_momentum_vector(lattice_size, u2_vec)))
        raw1, _, _ = solve_collective_modes(lattice_size, mass, g_e, g_t, u_vec, stencil=stencil)
        raw2, _, _ = solve_collective_modes(lattice_size, mass, g_e, g_t, u2_vec, stencil=stencil)
        m1 = _filter_acoustic_modes(raw1, acoustic_static_cutoff)
        m2 = _filter_acoustic_modes(raw2, acoustic_static_cutoff)

        exponents: list[float] = []
        if len(m1) == len(m2):
            exponents = [math.log(b.omega / a.omega) / math.log(q2 / q1) for a, b in zip(m1, m2) if a.omega > 0.0]
        else:
            # Pair surviving branches within each dominant-helicity subspace in frequency order.
            for hel in (0, 1, 2):
                h1 = [m for m in m1 if m.dominant_helicity == hel and m.omega > 0.0]
                h2 = [m for m in m2 if m.dominant_helicity == hel and m.omega > 0.0]
                if len(h1) == len(h2):
                    exponents.extend(math.log(b.omega / a.omega) / math.log(q2 / q1) for a, b in zip(h1, h2))

        linear_ok = (
            len(m1) > 0
            and len(m1) == len(m2)
            and len(exponents) == len(m1)
            and all(abs(e - 1.0) <= 0.02 for e in exponents)
        )
        dispersions[label] = DirectionDispersion(
            direction=label,
            q_step1=q1,
            q_step2=q2,
            modes_step1=m1,
            modes_step2=m2,
            exponents=tuple(exponents),
            all_linear_within_tol=linear_ok,
        )

    d100 = dispersions["[100]"]
    tensor_modes_100 = [m for m in d100.modes_step1 if m.helicity_2_weight > 0.5]
    extra_modes_100 = [m for m in d100.modes_step1 if m.helicity_2_weight <= 0.5]
    tensor_count = len(tensor_modes_100)
    extra_count = len(extra_modes_100)
    tensor_speeds = tuple(m.omega / d100.q_step1 for m in tensor_modes_100)

    gate_b3 = tensor_count == 2 and extra_count == 0
    gate_b4 = all(d.all_linear_within_tol for d in dispersions.values())

    # Gate B5: static stability across the full Brillouin zone.
    min_eig, worst_q = minimum_static_stability_eigenvalue(
        lattice_size, mass, g_e=g_e, g_t=g_t, stencil=stencil
    )
    gate_b5 = min_eig >= -1e-6
    emergent = gate_b1 and detuned_ok and gate_b3 and gate_b4 and gate_b5

    return LatticeSpin2RunResult(
        lattice_size=lattice_size,
        mass=mass,
        stencil=stencil,
        coupling_mode=coupling_mode,
        g_e_critical=g_e_c,
        g_t_critical=g_t_c,
        g_e=g_e,
        g_t=g_t,
        q0_gaps=q0_gaps,
        detuned_minus_1pct_min_gap=min(minus_gaps) if minus_gaps else math.inf,
        detuned_plus_1pct_min_static_eig=min(plus_min_eigs) if plus_min_eigs else 1.0,
        tensor_mode_count_100=tensor_count,
        extra_mode_count_100=extra_count,
        tensor_speeds_100=tensor_speeds,
        dispersions=dispersions,
        min_static_eigenvalue=min_eig,
        worst_momentum_index=worst_q,
        gate_b1_existence=gate_b1,
        gate_b2_protection=detuned_ok,
        gate_b3_polarizations=gate_b3,
        gate_b4_dispersion=gate_b4,
        gate_b5_stability=gate_b5,
        emergent_candidate=emergent,
    )


def run_h07_part_b_convergence(
    lattice_sizes: Sequence[int] = (16, 24, 32, 48),
    mass: float = 0.5,
) -> dict[CouplingMode, list[LatticeSpin2RunResult]]:
    """Run the pre-registered finite-size convergence sweep across L = 16, 24, 32, 48 for Runs 1 and 2."""
    return {
        "shared": [evaluate_lattice_spin2_run(L, mass=mass, coupling_mode="shared") for L in lattice_sizes],
        "tuned": [evaluate_lattice_spin2_run(L, mass=mass, coupling_mode="tuned") for L in lattice_sizes],
    }
