"""Exact diagonalisation of the 1+1D Fidkowski-Kitaev 8-Majorana symmetric mass generation model.

Source: L. Fidkowski and A. Kitaev, Phys. Rev. B 81, 134509 (2010), arXiv:0904.2197. The quartic
term ``W`` below is transcribed term by term from the arXiv source (the equation labelled ``W``);
it is invariant under the ``so(7)`` that fixes ``|psi> = (|0> - a1+ a2+ a3+ a4+ |0>) / sqrt(2)``,
under which the eight Majoranas transform as the 8-dimensional spinor.

``W`` has spectrum ``-14`` (the singlet ``psi``), ``0`` (8 odd-parity states) and ``+2`` (7 states), so
only a POSITIVE coupling gives a unique ground state (gap ``14 w``); ``w < 0`` leaves it 7-fold.

Time reversal is antiunitary with ``T^2 = +1``. It acts with one sign on all eight Majoranas of a site,
which forbids every on-site bilinear ``i c_a c_b``, and with alternating signs ``(-1)^j`` along the
chain, which allows the hopping ``i c_j c_{j+1}``. (The arXiv text prints a uniform ``-c_j``, which
taken literally would also forbid its own hopping term.)

What this computes, and what it does not:

* It shows, in **1+1D**, that a quartic interaction gaps eight Majorana zero modes with a unique,
  symmetric ground state and no bilinear condensate, and that the two free dimerised phases connect
  through the interacting point without the gap closing.
* It finds no critical coupling ``W_c``: in these small clusters the free dimer evolves smoothly into
  the interaction-gapped state, and each edge is gapped by any ``w > 0``. It says nothing about the
  thermodynamic-limit flow of the critical (uniform-hopping) chain.
* It does **not** calculate anything in 3+1D: not ``EW_OBLIQUE_S``, not ``Z_POLE_N_NU``, and not
  gauged chiral Standard Model symmetric mass generation.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from itertools import combinations
from typing import Sequence

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import LinearOperator, eigsh

N_FLAVORS: int = 8

# (sign, 1-based Majorana indices) of the 14 quartic terms of Fidkowski & Kitaev's W.
FK_W_TERMS: tuple[tuple[int, tuple[int, int, int, int]], ...] = (
    (1, (1, 2, 3, 4)),
    (1, (5, 6, 7, 8)),
    (1, (1, 2, 5, 6)),
    (1, (3, 4, 7, 8)),
    (-1, (2, 3, 6, 7)),
    (-1, (1, 4, 5, 8)),
    (1, (1, 3, 5, 7)),
    (1, (3, 4, 5, 6)),
    (1, (1, 2, 7, 8)),
    (-1, (2, 3, 5, 8)),
    (-1, (1, 4, 6, 7)),
    (1, (2, 4, 6, 8)),
    (-1, (1, 3, 6, 8)),
    (-1, (2, 4, 5, 7)),
)

_DEGENERACY_TOL: float = 1e-8
_DENSE_MAX_DIM: int = 256


@dataclass(frozen=True)
class _Monomial:
    """A product of Majoranas as a signed permutation: |s> -> phase[s] |s ^ mask>."""

    mask: int
    phase: np.ndarray

    def matrix(self) -> sparse.csr_matrix:
        states = np.arange(self.phase.size)
        return sparse.csr_matrix((self.phase, (states ^ self.mask, states)), shape=(states.size, states.size))

    def apply(self, vectors: np.ndarray) -> np.ndarray:
        source = np.arange(self.phase.size) ^ self.mask
        return self.phase[source][:, None] * vectors[source]


@dataclass(frozen=True)
class FkZeroDimResult:
    """Exact 16-state spectrum and symmetry checks of one 8-Majorana cluster at coupling w."""

    w: float
    energies: tuple[float, ...]
    ground_energy: float
    degeneracy: int
    gap: float
    max_bilinear: float  # largest |<i c_a c_b>| over the 28 pairs and over all states of the ground space
    hermiticity_residual: float
    parity_commutator: float
    time_reversal_residual: float  # ||T H T^-1 - H||
    time_reversal_square: int
    so7_dimension: int
    so7_commutator: float
    fk_singlet_overlap: float  # |<psi|ground space>|^2


@dataclass(frozen=True)
class MajoranaClusterSymmetry:
    """What time reversal allows for a cluster of n Majoranas that all share one T sign."""

    n_majoranas: int
    time_reversal_square: int
    time_reversal_parity_sign: int  # +1 if T commutes with fermion parity, -1 if it anticommutes
    bilinear_time_reversal_sign: int  # -1: every i c_a c_b is T-odd, so it is forbidden
    min_ground_degeneracy: int  # smallest found over the sampled T-invariant, bilinear-free Hamiltonians


@dataclass(frozen=True)
class FkChainSweepPoint:
    """Exact ground-state data of the 8-flavour chain at one set of couplings."""

    n_sites: int  # 8-Majorana sites; n_sites = 2 is 16 Majoranas, dim 256
    boundary: str
    t_intra: float
    t_inter: float
    w: float
    ground_energy: float
    degeneracy: int
    gap: float
    max_onsite_bilinear: float  # |<i c_a c_b>| on one site (T-odd)
    max_forbidden_bilinear: float  # every pair except the same-flavour, opposite-sublattice hopping ones
    max_hopping_bilinear: float  # same-flavour bond energies; T-even, sourced by t, not a condensate
    hermiticity_residual: float
    parity_commutator: float
    time_reversal_residual: float


@dataclass(frozen=True)
class FreeChainResult:
    """Single-particle (w = 0) solution of the chain, valid at any length."""

    ground_energy: float
    zero_modes_per_flavor: int
    degeneracy: int
    gap: float


@dataclass(frozen=True)
class FkSmgSummary:
    """The 1+1D result in one object, with its scope stated."""

    free_cluster: FkZeroDimResult
    interacting_cluster: FkZeroDimResult
    cluster_symmetries: tuple[MajoranaClusterSymmetry, ...]
    bulk_sweep: tuple[FkChainSweepPoint, ...]
    edge_sweep: tuple[FkChainSweepPoint, ...]
    coupled_open_free: FreeChainResult
    coupled_periodic_free: FreeChainResult
    coupled_open: FkChainSweepPoint
    coupled_periodic: FkChainSweepPoint
    min_bulk_gap_over_t: float
    spacetime_dimension: str = "1+1D"
    computes_ew_oblique_s: bool = False
    computes_z_pole_n_nu: bool = False


def _majorana(mode: int, y_type: bool, n_modes: int) -> _Monomial:
    """Jordan-Wigner Majorana: X (real) or Y (imaginary) on one mode, with a Z string below it."""
    states = np.arange(1 << n_modes)
    string = np.ones(states.size)
    for lower in range(mode):
        string *= 1 - 2 * ((states >> lower) & 1)
    phase = string.astype(complex)
    if y_type:
        phase *= 1j * (1 - 2 * ((states >> mode) & 1))
    return _Monomial(1 << mode, phase)


def _product(*factors: _Monomial) -> _Monomial:
    """Operator product factors[0] @ factors[1] @ ..."""
    result = factors[0]
    for right in factors[1:]:
        states = np.arange(right.phase.size)
        result = _Monomial(result.mask ^ right.mask, right.phase * result.phase[states ^ right.mask])
    return result


def _cluster_majoranas(n_majoranas: int) -> list[_Monomial]:
    """One cluster in the paper's convention: c_{2j-1} = a_j + a_j+, c_{2j} = -i (a_j - a_j+)."""
    if n_majoranas < 2 or n_majoranas % 2:
        raise ValueError(f"n_majoranas must be a positive even integer, got {n_majoranas}")
    return [_majorana(k // 2, bool(k % 2), n_majoranas // 2) for k in range(n_majoranas)]


def _w_terms(majoranas: Sequence[_Monomial], w: float) -> list[tuple[complex, _Monomial]]:
    return [(w * sign, _product(*(majoranas[i - 1] for i in indices))) for sign, indices in FK_W_TERMS]


def _sum_terms(terms: Sequence[tuple[complex, _Monomial]]) -> sparse.csr_matrix:
    """Assemble sum coeff * monomial, adding terms that share a flip mask before building the matrix."""
    by_mask: dict[int, np.ndarray] = {}
    for coeff, term in terms:
        by_mask[term.mask] = by_mask.get(term.mask, 0) + coeff * term.phase
    dim = terms[0][1].phase.size
    states = np.arange(dim)
    data = np.concatenate(list(by_mask.values()))
    rows = np.concatenate([states ^ mask for mask in by_mask])
    ham = sparse.csr_matrix((data, (rows, np.tile(states, len(by_mask)))), shape=(dim, dim))
    ham.eliminate_zeros()
    return ham


def _max_abs(matrix: np.ndarray) -> float:
    return float(np.max(np.abs(matrix))) if matrix.size else 0.0


def _ground_space(evals: np.ndarray, evecs: np.ndarray) -> tuple[np.ndarray, float]:
    """Return the ground-space basis and the gap above it (0 if no level lies above)."""
    degeneracy = int(np.sum(evals - evals[0] < _DEGENERACY_TOL))
    gap = float(evals[degeneracy] - evals[0]) if degeneracy < evals.size else 0.0
    return evecs[:, :degeneracy], gap


def _bilinear_norm(first: _Monomial, second: _Monomial, ground: np.ndarray) -> float:
    """Largest |<g| i c c' |g>| over normalised |g> in the ground space (basis independent)."""
    pair = _product(first, second)
    projected = 1j * (ground.conj().T @ pair.apply(ground))
    if projected.shape == (1, 1):
        return float(abs(projected[0, 0]))
    return float(np.max(np.abs(np.linalg.eigvalsh(projected))))


def fk_time_reversal_unitary(n_majoranas: int = N_FLAVORS) -> np.ndarray:
    """Return U in T = U K such that T c_a T^-1 = +c_a for every Majorana of one cluster.

    K fixes the odd-numbered c_a and flips the even-numbered ones; U undoes that flip.
    """
    majoranas = _cluster_majoranas(n_majoranas)
    # A product of m Majoranas flips its members if m is even and everything else if m is odd.
    chosen = majoranas[1::2] if (n_majoranas // 2) % 2 == 0 else majoranas[0::2]
    return _product(*chosen).matrix().toarray()


def build_fk_0d_hamiltonian(w: float = 1.0) -> np.ndarray:
    """Return the 16x16 Hamiltonian w * W of one 8-Majorana cluster."""
    return _sum_terms(_w_terms(_cluster_majoranas(N_FLAVORS), w)).toarray()


def _so7_generators() -> list[np.ndarray]:
    """The bilinears of Fidkowski & Kitaev that annihilate psi; they span so(7)."""
    mats = [c.matrix().toarray() for c in _cluster_majoranas(N_FLAVORS)]
    generators = []
    for sign, (i, j, k, l) in FK_W_TERMS:
        if sign < 0:
            i, j = j, i
        ci, cj, ck, cl = (mats[x - 1] for x in (i, j, k, l))
        generators += [
            0.5j * (ci @ cj - ck @ cl),
            0.5j * (ci @ cl - cj @ ck),
            0.5j * (ci @ ck + cj @ cl),
        ]
    return generators


def evaluate_fk_0d(w: float = 1.0) -> FkZeroDimResult:
    """Diagonalise one cluster exactly and check parity, time reversal, so(7) and every bilinear."""
    majoranas = _cluster_majoranas(N_FLAVORS)
    ham = build_fk_0d_hamiltonian(w)
    evals, evecs = np.linalg.eigh(ham)
    ground, gap = _ground_space(evals, evecs)

    parity = _product(*majoranas).matrix().toarray()  # c1...c8 = (-1)^F
    unitary = fk_time_reversal_unitary(N_FLAVORS)
    square = unitary @ unitary.conj()
    generators = _so7_generators()

    psi = np.zeros(16, dtype=complex)
    psi[0], psi[15] = 1.0 / math.sqrt(2.0), -1.0 / math.sqrt(2.0)

    return FkZeroDimResult(
        w=w,
        energies=tuple(float(e) for e in evals),
        ground_energy=float(evals[0]),
        degeneracy=ground.shape[1],
        gap=gap,
        max_bilinear=max(_bilinear_norm(a, b, ground) for a, b in combinations(majoranas, 2)),
        hermiticity_residual=_max_abs(ham - ham.conj().T),
        parity_commutator=_max_abs(ham @ parity - parity @ ham),
        time_reversal_residual=_max_abs(unitary @ ham.conj() @ unitary.conj().T - ham),
        time_reversal_square=int(round(square[0, 0].real)),
        so7_dimension=int(np.linalg.matrix_rank(np.array([g.ravel() for g in generators]))),
        so7_commutator=max(_max_abs(g @ ham - ham @ g) for g in generators),
        fk_singlet_overlap=float(np.sum(np.abs(ground.conj().T @ psi) ** 2)),
    )


def evaluate_cluster_symmetry(n_majoranas: int, n_samples: int = 8, seed: int = 0) -> MajoranaClusterSymmetry:
    """Test whether any T-invariant, bilinear-free Hamiltonian can give n Majoranas a unique ground state.

    n = 2, 4, 6: T^2 = -1 or {T, parity} = 0 forces at least a doublet; random quartic couplings
    (all real coefficients are T-even) confirm it. n = 8: the FK W gives a singlet.
    """
    if n_majoranas not in (2, 4, 6, 8):
        raise ValueError(f"n_majoranas must be one of 2, 4, 6, 8, got {n_majoranas}")
    majoranas = _cluster_majoranas(n_majoranas)
    dim = 1 << (n_majoranas // 2)
    mats = [c.matrix().toarray() for c in majoranas]
    unitary = fk_time_reversal_unitary(n_majoranas)
    inverse = unitary.conj().T

    def reversed_op(op: np.ndarray) -> np.ndarray:
        return unitary @ op.conj() @ inverse

    if any(_max_abs(reversed_op(c) - c) > 1e-12 for c in mats):
        raise RuntimeError("time-reversal unitary does not fix every Majorana")
    parity = np.diag([(-1.0) ** bin(s).count("1") for s in range(dim)]).astype(complex)
    parity_sign = 1 if _max_abs(reversed_op(parity) - parity) < 1e-12 else -1
    bilinear_signs = {
        -1 if _max_abs(reversed_op(1j * a @ b) + 1j * a @ b) < 1e-12 else 1 for a, b in combinations(mats, 2)
    }

    quartics = [_product(*group).matrix().toarray() for group in combinations(majoranas, 4)]
    rng = np.random.default_rng(seed)
    candidates = [np.zeros((dim, dim), dtype=complex)]
    candidates += [sum(rng.normal() * q for q in quartics) for _ in range(n_samples) if quartics]
    if n_majoranas == N_FLAVORS:
        candidates.append(build_fk_0d_hamiltonian(1.0))
    degeneracies = [_ground_space(*np.linalg.eigh(h))[0].shape[1] for h in candidates]

    return MajoranaClusterSymmetry(
        n_majoranas=n_majoranas,
        time_reversal_square=int(round((unitary @ unitary.conj())[0, 0].real)),
        time_reversal_parity_sign=parity_sign,
        bilinear_time_reversal_sign=max(bilinear_signs),
        min_ground_degeneracy=min(degeneracies),
    )


def _chain_bonds(n_sites: int, t_intra: float, t_inter: float, boundary: str) -> list[tuple[int, int, float]]:
    if n_sites < 2 or n_sites % 2:
        raise ValueError(f"n_sites must be a positive even integer, got {n_sites}")
    if boundary not in ("open", "periodic"):
        raise ValueError(f"boundary must be 'open' or 'periodic', got {boundary!r}")
    bonds = [(j, j + 1, t_inter if j % 2 else t_intra) for j in range(n_sites - 1)]
    if boundary == "periodic":
        bonds.append((n_sites - 1, 0, t_inter))
    return bonds


def _chain_majoranas(n_sites: int) -> list[list[_Monomial]]:
    """Majoranas [site][flavour]; sites 2m, 2m+1 are the X and Y parts of the same 8 modes.

    Every term of the Hamiltonian is then a real matrix, and T = K acts as c_j -> (-1)^j c_j.
    """
    n_modes = n_sites // 2 * N_FLAVORS
    return [
        [_majorana(site // 2 * N_FLAVORS + a, bool(site % 2), n_modes) for a in range(N_FLAVORS)]
        for site in range(n_sites)
    ]


def build_fk_chain_hamiltonian(
    n_sites: int = 2,
    t_intra: float = 1.0,
    t_inter: float = 0.0,
    w: float = 1.0,
    boundary: str = "open",
) -> sparse.csr_matrix:
    """Return H = sum_bonds t_bond sum_a i c^a_j c^a_{j+1} + w sum_j W_j (dim 2^(4 n_sites)).

    Bonds alternate t_intra, t_inter from site 0. A periodic chain adds i t_inter c_last c_first.
    On an open chain t_intra = 0 leaves an unpaired 8-Majorana zero-mode cluster at each end.
    """
    bonds = _chain_bonds(n_sites, t_intra, t_inter, boundary)
    if n_sites > 4:
        raise ValueError(f"exact diagonalisation is limited to n_sites <= 4, got {n_sites}")
    sites = _chain_majoranas(n_sites)
    terms = [
        (1j * amplitude, _product(sites[left][a], sites[right][a]))
        for left, right, amplitude in bonds
        for a in range(N_FLAVORS)
    ]
    for site in sites:
        terms += _w_terms(site, w)
    return _sum_terms(terms)


def solve_free_chain(n_sites: int, t_intra: float, t_inter: float, boundary: str = "open") -> FreeChainResult:
    """Solve the w = 0 chain from its single-particle matrix i K, with H = (i/2) sum_a c^a K c^a."""
    kernel = np.zeros((n_sites, n_sites))
    for left, right, amplitude in _chain_bonds(n_sites, t_intra, t_inter, boundary):
        kernel[left, right] += amplitude
        kernel[right, left] -= amplitude
    levels = np.linalg.eigvalsh(1j * kernel)
    nonzero = np.abs(levels)[np.abs(levels) >= _DEGENERACY_TOL]
    zero_modes = n_sites - nonzero.size
    return FreeChainResult(
        ground_energy=float(-0.5 * N_FLAVORS * nonzero.sum()),
        zero_modes_per_flavor=zero_modes,
        degeneracy=1 << (N_FLAVORS * zero_modes // 2),
        gap=float(2.0 * nonzero.min()) if nonzero.size else 0.0,
    )


def _lowest_two_sparse(ham: sparse.csr_matrix) -> tuple[np.ndarray, np.ndarray]:
    """Ground state and first excited energy of a large real H.

    The second solve pushes the ground vector up, so a second ground state cannot be missed.
    """
    dim = ham.shape[0]
    start = np.random.default_rng(0).normal(size=dim)
    e0, v0 = eigsh(ham, k=1, which="SA", v0=start, tol=1e-10)
    ground = v0[:, 0]
    # H is traceless, so E1 <= |E0|: moving the ground state to |E0| always clears the first excited level.
    shift = 2.0 * abs(float(e0[0]))
    deflated = LinearOperator(
        ham.shape, matvec=lambda x: ham @ x + shift * ground * (ground @ x.ravel()), dtype=float
    )
    e1 = eigsh(deflated, k=1, which="SA", v0=start, tol=1e-8, return_eigenvectors=False)
    return np.array([e0[0], e1[0]]), v0


def evaluate_fk_chain_point(
    n_sites: int = 2,
    t_intra: float = 1.0,
    t_inter: float = 0.0,
    w: float = 1.0,
    boundary: str = "open",
) -> FkChainSweepPoint:
    """Exact gap, degeneracy, symmetry residuals and bilinears of the chain at one point.

    n_sites = 2 is diagonalised densely at any coupling. n_sites = 4 (dim 65536) uses Lanczos and
    needs a unique ground state; use solve_free_chain for its degenerate w = 0 limit.
    """
    ham = build_fk_chain_hamiltonian(n_sites, t_intra, t_inter, w, boundary)
    dim = ham.shape[0]
    states = np.arange(dim)
    parity = np.ones(dim, dtype=int)
    for mode in range(n_sites // 2 * N_FLAVORS):
        parity *= 1 - 2 * ((states >> mode) & 1)

    coo = ham.tocoo()
    hermiticity = _max_abs((ham - ham.conj().T).data)
    parity_commutator = _max_abs(coo.data * (parity[coo.row] - parity[coo.col]))
    time_reversal = 2.0 * _max_abs(coo.data.imag)

    if dim <= _DENSE_MAX_DIM:
        evals, evecs = np.linalg.eigh(ham.toarray())
        ground, gap = _ground_space(evals, evecs)
    else:
        if time_reversal != 0.0 or w <= 0.0:
            raise ValueError("the sparse solver needs a real Hamiltonian with w > 0")
        evals, ground = _lowest_two_sparse(ham.real)
        gap = float(evals[1] - evals[0])
        if gap < _DEGENERACY_TOL:
            raise ValueError(f"ground state not resolved as unique (gap {gap:.2e})")

    majoranas = [(site, a, c) for site, row in enumerate(_chain_majoranas(n_sites)) for a, c in enumerate(row)]
    onsite = forbidden = hopping = 0.0
    for (site_x, a, x), (site_y, b, y) in combinations(majoranas, 2):
        value = _bilinear_norm(x, y, ground)
        if a == b and (site_x - site_y) % 2:
            hopping = max(hopping, value)
        else:
            forbidden = max(forbidden, value)
            if site_x == site_y:
                onsite = max(onsite, value)

    return FkChainSweepPoint(
        n_sites=n_sites,
        boundary=boundary,
        t_intra=t_intra,
        t_inter=t_inter,
        w=w,
        ground_energy=float(evals[0]),
        degeneracy=ground.shape[1],
        gap=gap,
        max_onsite_bilinear=onsite,
        max_forbidden_bilinear=forbidden,
        max_hopping_bilinear=hopping,
        hermiticity_residual=hermiticity,
        parity_commutator=parity_commutator,
        time_reversal_residual=time_reversal,
    )


def evaluate_fk_chain_sweep(
    w_over_t: Sequence[float] = (0.0, 0.05, 0.1, 0.25, 0.5, 1.0, 2.0, 5.0),
    t_intra: float = 1.0,
    t_inter: float = 0.0,
) -> tuple[FkChainSweepPoint, ...]:
    """Sweep w / t on the open two-site (dim 256) chain.

    t_intra = 1 is one bond of the gapped free phase (Fidkowski & Kitaev's H = t T + w (W + W')),
    which is the whole bulk in the fully dimerised limit. t_intra = 0 leaves the two sites as the
    zero-mode edges of the other phase.
    """
    if any(ratio < 0.0 for ratio in w_over_t):
        raise ValueError(f"w_over_t values must be non-negative, got {tuple(w_over_t)}")
    return tuple(evaluate_fk_chain_point(2, t_intra, t_inter, float(ratio), "open") for ratio in w_over_t)


def evaluate_smg_ed_summary(coupled_w: float = 0.5, coupled_dimerization: float = 0.25) -> FkSmgSummary:
    """Collect the 1+1D evidence, including a four-site chain where edges and bulk are coupled.

    coupled_dimerization is t_intra / t_inter; below 1 the free open chain is in the edge-mode phase.
    """
    bulk = evaluate_fk_chain_sweep(t_intra=1.0)
    return FkSmgSummary(
        free_cluster=evaluate_fk_0d(0.0),
        interacting_cluster=evaluate_fk_0d(1.0),
        cluster_symmetries=tuple(evaluate_cluster_symmetry(n) for n in (2, 4, 6, 8)),
        bulk_sweep=bulk,
        edge_sweep=evaluate_fk_chain_sweep(t_intra=0.0),
        coupled_open_free=solve_free_chain(4, 0.0, 1.0, "open"),
        coupled_periodic_free=solve_free_chain(4, 0.0, 1.0, "periodic"),
        coupled_open=evaluate_fk_chain_point(4, coupled_dimerization, 1.0, coupled_w, "open"),
        coupled_periodic=evaluate_fk_chain_point(4, coupled_dimerization, 1.0, coupled_w, "periodic"),
        min_bulk_gap_over_t=min(point.gap for point in bulk),
    )
