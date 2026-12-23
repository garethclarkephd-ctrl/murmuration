"""Gu & Wen (2012, arXiv:0907.1203) strongly-interacting N-type lattice model (Protocol H12).

Implements the Stage 1 source-equation audit directly from ``lqgrv.tex`` (lines 1633-1739,
2281-2555):
- Exact momentum-space constraint and dynamical operators ``Q``, ``eta``, ``rho``, ``V_g``, ``A_J``
  in the basis ``(xx, yy, zz, xy, yz, zx)``.
- Exact quadratic spin-wave spectrum near ``k = (pi, pi, pi)`` and across the full Brillouin zone,
  separating genuine physical-subspace eigenvalues from numerical Jordan-block rounding of the
  four-fold zero eigenvalue.
- Exact ``O_h`` anisotropic check (``j_T = j_ratio * j_E``), which reproduces the ``H08`` cubic
  ``E_g (+) T_2g`` birefringence along ``[100]`` and exposes a genuine cubic-breaking tachyonic
  mode along ``[111]`` (``eta^T A_J eta = 16 (j_ratio - 1) (c_xy^2 + c_yz^2 + c_zx^2)``).
- Exact Hilbert-space memory scaling ``n_G^(6 L^3)`` and compactified ``L = 1`` exact
  diagonalisation for ``n_G = 2`` (dim 64) and ``n_G = 3`` (dim 729).

Published typos documented from ``arXiv:0907.1203`` (``lqgrv.tex``):
1. Line 2345 (``H_J'``): writes ``-1/2 sum_a (L^{aa})^2`` instead of ``-1/2 (sum_a L^{aa})^2``.
2. Line 2504 (quadratic ``L``): writes ``+ theta^T {g~ M_g + 8 U~_1 M_{U1}} theta`` instead of ``-``.
3. Lines 2475 vs 2530 (``M_{U1}`` vs ``M_{U2}``): swaps ``U_1`` and ``U_2`` relative to Eq. ``HUC``
   (line 1732), where ``U_1`` penalises ``Q(L)`` and ``U_2`` penalises ``eta(theta)``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np


@dataclass(frozen=True)
class NTypeOperators:
    """Momentum-space N-type operators in the basis (xx, yy, zz, xy, yz, zx)."""

    k: tuple[float, float, float]
    q_mat: np.ndarray  # (3, 6) vector-charge Gauss constraint Q(k)
    eta_vec: np.ndarray  # (6,) scalar constraint eta(k)
    v_g: np.ndarray  # (6, 6) magnetic/curvature matrix (matches M_g in lqgrv.tex)
    a_j: np.ndarray  # (6, 6) electric/kinetic matrix (matches A_J in lqgrv.tex)
    a_full: np.ndarray  # j * a_j + 0.5 * u1 * Q^T Q
    v_full: np.ndarray  # g * v_g + 0.5 * u2 * eta eta^T
    q_eta_commutator: float  # ||Q @ eta||_2
    q_rho_commutator: float  # max_{a,b} ||Q @ rho^a_b||_2 (nonzero => [H_U, H_g] != 0)
    eta_aj_commutator: float  # ||eta @ a_j||_2 (nonzero => [H_U, H_J] != 0)
    vg_qt_residual: float  # ||V_g @ Q^T||_F (identically 0)


@dataclass(frozen=True)
class NearPiResult:
    """Quadratic N-type dispersion and birefringence near k = (pi, pi, pi)."""

    q: float
    j_ratio: float
    speeds_by_dir: dict[str, tuple[float, float]]
    birefringence_100: float
    dispersion_exponents: dict[str, float]
    tachyonic_w2_over_qcomp2_111: float
    eta_aj_eta_111: float
    n_zero_modes_100: int


@dataclass(frozen=True)
class BZStabilityScan:
    """Full Brillouin-zone check of the quadratic N-type model."""

    n_grid: int
    j_ratio: float
    u1: float
    u2: float
    min_a_full_eig: float
    min_v_full_eig: float
    min_vg_eig: float
    min_aj_eig: float
    min_physical_w2: float
    max_physical_w2: float
    max_charpoly_zero_tail: float
    n_negative_physical: int
    n_negative_a_full: int
    n_negative_v_full: int
    n_naive_jordan_negative: int
    n_naive_jordan_complex: int
    total_points: int


@dataclass(frozen=True)
class HilbertSpaceReport:
    """Exact Hilbert-space dimension and complex float64 state-vector memory."""

    n_g: int
    lattice_size: int
    n_qudits: int
    log10_dim: float
    dim_exact: int
    bytes_complex128: int
    petabytes_complex128: float


@dataclass(frozen=True)
class L1ExactDiagResult:
    """Compactified periodic L = 1 exact diagonalisation benchmark."""

    n_g: int
    dim: int
    hermitian_err: float
    q_eta_commutator: float
    hu_hj_commutator: float
    hu_hg_commutator: float
    e0: float
    e1: float
    gap: float
    e_max: float
    low_eigenvalues: tuple[float, ...]


def build_n_type_operators(
    kx: float,
    ky: float,
    kz: float,
    *,
    j_ratio: float = 1.0,
    u1: float = 1.0,
    u2: float = 1.0,
    g_coupling: float = 1.0,
    j_coupling: float = 1.0,
) -> NTypeOperators:
    """Build exact momentum-space N-type operators from ``lqgrv.tex`` real-space definitions.

    ``j_ratio`` scales the ``T_2g`` off-diagonal electric stiffnesses ``(xy, yz, zx)`` relative
    to the ``E_g`` block ``(xx, yy, zz)`` to probe generic cubic ``O_h`` symmetry breaking.
    """
    cx = math.cos(0.5 * kx)
    cy = math.cos(0.5 * ky)
    cz = math.cos(0.5 * kz)
    cxy = cx * cy
    cyz = cy * cz
    czx = cz * cx

    q_mat = 2.0 * np.array(
        [
            [cx, 0.0, 0.0, cy, 0.0, cz],
            [0.0, cy, 0.0, cx, cz, 0.0],
            [0.0, 0.0, cz, 0.0, cy, cx],
        ],
        dtype=float,
    )
    eta_vec = 4.0 * np.array(
        [cy * cy + cz * cz, cz * cz + cx * cx, cx * cx + cy * cy, -cxy, -cyz, -czx],
        dtype=float,
    )

    # Real-space rho^a_b(i) components Fourier-transformed about their respective cell centres.
    r_xx = np.array([0.0, 0.0, 0.0, -2.0 * cz, 0.0, 2.0 * cy], dtype=float)
    r_yy = np.array([0.0, 0.0, 0.0, 2.0 * cz, -2.0 * cx, 0.0], dtype=float)
    r_zz = np.array([0.0, 0.0, 0.0, 0.0, 2.0 * cx, -2.0 * cy], dtype=float)
    r_xy = np.array([0.0, 4.0 * cz, 0.0, 0.0, -2.0 * cy, 0.0], dtype=float)
    r_yx = np.array([-4.0 * cz, 0.0, 0.0, 0.0, 0.0, 2.0 * cx], dtype=float)
    r_yz = np.array([0.0, 0.0, 4.0 * cx, 0.0, 0.0, -2.0 * cz], dtype=float)
    r_zy = np.array([0.0, -4.0 * cx, 0.0, 2.0 * cy, 0.0, 0.0], dtype=float)
    r_zx = np.array([4.0 * cy, 0.0, 0.0, -2.0 * cx, 0.0, 0.0], dtype=float)
    r_xz = np.array([0.0, 0.0, -4.0 * cy, 0.0, 2.0 * cz, 0.0], dtype=float)
    rho_all = (r_xx, r_yy, r_zz, r_xy, r_yx, r_yz, r_zy, r_zx, r_xz)

    v_g = 0.125 * (np.outer(r_xx, r_xx) + np.outer(r_yy, r_yy) + np.outer(r_zz, r_zz))
    for a, b in ((r_xy, r_yx), (r_yz, r_zy), (r_zx, r_xz)):
        v_g += 0.125 * (np.outer(a, b) + np.outer(b, a))

    a_j = np.array(
        [
            [0.25, -0.25, -0.25, 0.0, 0.0, 0.0],
            [-0.25, 0.25, -0.25, 0.0, 0.0, 0.0],
            [-0.25, -0.25, 0.25, 0.0, 0.0, 0.0],
            [0.0, 0.0, 0.0, j_ratio, 0.0, 0.0],
            [0.0, 0.0, 0.0, 0.0, j_ratio, 0.0],
            [0.0, 0.0, 0.0, 0.0, 0.0, j_ratio],
        ],
        dtype=float,
    )

    a_full = j_coupling * a_j + 0.5 * u1 * (q_mat.T @ q_mat)
    v_full = g_coupling * v_g + 0.5 * u2 * np.outer(eta_vec, eta_vec)

    return NTypeOperators(
        k=(kx, ky, kz),
        q_mat=q_mat,
        eta_vec=eta_vec,
        v_g=v_g,
        a_j=a_j,
        a_full=a_full,
        v_full=v_full,
        q_eta_commutator=float(np.linalg.norm(q_mat @ eta_vec)),
        q_rho_commutator=float(max(np.linalg.norm(q_mat @ r) for r in rho_all)),
        eta_aj_commutator=float(np.linalg.norm(eta_vec @ a_j)),
        vg_qt_residual=float(np.linalg.norm(v_g @ q_mat.T)),
    )


def quadratic_n_type_w2(
    kx: float,
    ky: float,
    kz: float,
    *,
    j_ratio: float = 1.0,
    u1: float = 1.0,
    u2: float = 1.0,
    g_coupling: float = 1.0,
    j_coupling: float = 1.0,
) -> np.ndarray:
    """Return complex squared frequencies omega^2 of the quadratic matrix ``4 A V``."""
    ops = build_n_type_operators(
        kx, ky, kz, j_ratio=j_ratio, u1=u1, u2=u2, g_coupling=g_coupling, j_coupling=j_coupling
    )
    return np.linalg.eigvals(4.0 * ops.a_full @ ops.v_full)


def _exact_rank2_roots(mat: np.ndarray) -> tuple[float, float, float]:
    """Extract the two nonzero roots of a rank-2 matrix via trace invariants (no Jordan noise)."""
    t1 = float(np.trace(mat))
    t2 = 0.5 * (t1 * t1 - float(np.trace(mat @ mat)))
    disc = t1 * t1 - 4.0 * t2
    root = math.sqrt(max(0.0, disc))
    coeffs = np.poly(mat)
    tail = float(np.max(np.abs(coeffs[3:])))
    return 0.5 * (t1 - root), 0.5 * (t1 + root), tail


def evaluate_n_type_near_pi(
    q: float = 0.01,
    *,
    j_ratio: float = 1.0,
    u1: float = 1.0,
    u2: float = 1.0,
) -> NearPiResult:
    """Evaluate quadratic dispersion exponents, tensor speeds, and [111] tachyon near (pi, pi, pi)."""
    if q <= 0.0:
        raise ValueError(f"q must be positive, got {q}")
    dirs = {
        "[100]": np.array([1.0, 0.0, 0.0], dtype=float),
        "[110]": np.array([1.0, 1.0, 0.0], dtype=float) / math.sqrt(2.0),
        "[111]": np.array([1.0, 1.0, 1.0], dtype=float) / math.sqrt(3.0),
        "[123]": np.array([1.0, 2.0, 3.0], dtype=float) / math.sqrt(14.0),
    }
    speeds: dict[str, tuple[float, float]] = {}
    exponents: dict[str, float] = {}
    n_zero_100 = 0
    for label, d in dirs.items():
        k1 = np.pi + q * d
        k2 = np.pi + 2.0 * q * d
        w2_1 = np.sort(quadratic_n_type_w2(*k1, j_ratio=j_ratio, u1=u1, u2=u2).real)
        w2_2 = np.sort(quadratic_n_type_w2(*k2, j_ratio=j_ratio, u1=u1, u2=u2).real)
        w1 = np.sqrt(np.maximum(0.0, w2_1[-2:]))
        w2 = np.sqrt(np.maximum(0.0, w2_2[-2:]))
        speeds[label] = (float(w1[0] / q), float(w1[1] / q))
        exponents[label] = float(math.log(w2[1] / w1[1]) / math.log(2.0))
        if label == "[100]":
            n_zero_100 = int(np.sum(np.abs(w2_1) < 1e-10 * max(1.0, float(np.max(np.abs(w2_1))))))

    c_lo, c_hi = speeds["[100]"]
    biref = abs(c_hi - c_lo) / (0.5 * (c_hi + c_lo))

    q_comp = 0.02
    ops_111 = build_n_type_operators(
        math.pi + q_comp, math.pi + q_comp, math.pi + q_comp, j_ratio=j_ratio, u1=u1, u2=u2
    )
    w2_111 = np.sort(np.linalg.eigvals(4.0 * ops_111.a_full @ ops_111.v_full).real)
    eta_aj_eta = float(ops_111.eta_vec @ ops_111.a_j @ ops_111.eta_vec)

    return NearPiResult(
        q=q,
        j_ratio=j_ratio,
        speeds_by_dir=speeds,
        birefringence_100=float(biref),
        dispersion_exponents=exponents,
        tachyonic_w2_over_qcomp2_111=float(w2_111[0] / (q_comp * q_comp)),
        eta_aj_eta_111=eta_aj_eta,
        n_zero_modes_100=n_zero_100,
    )


def scan_n_type_bz(
    n_grid: int = 12,
    *,
    j_ratio: float = 1.0,
    u1: float = 1.0,
    u2: float = 1.0,
) -> BZStabilityScan:
    """Scan the Brillouin zone separating physical omega^2 from A/V indefiniteness and Jordan noise."""
    grid = np.linspace(0.0, 2.0 * math.pi, n_grid, endpoint=False)
    min_a = math.inf
    min_v = math.inf
    min_vg = math.inf
    min_aj = math.inf
    min_phys_w2 = math.inf
    max_phys_w2 = -math.inf
    max_tail = 0.0
    n_neg_phys = 0
    n_neg_a = 0
    n_neg_v = 0
    n_jordan_neg = 0
    n_jordan_cplx = 0

    for kx in grid:
        for ky in grid:
            for kz in grid:
                ops = build_n_type_operators(
                    float(kx), float(ky), float(kz), j_ratio=j_ratio, u1=u1, u2=u2
                )
                ea = float(np.min(np.linalg.eigvalsh(ops.a_full)))
                ev = float(np.min(np.linalg.eigvalsh(ops.v_full)))
                evg = float(np.min(np.linalg.eigvalsh(ops.v_g)))
                eaj = float(np.min(np.linalg.eigvalsh(ops.a_j)))
                min_a = min(min_a, ea)
                min_v = min(min_v, ev)
                min_vg = min(min_vg, evg)
                min_aj = min(min_aj, eaj)
                if ea < -1e-6:
                    n_neg_a += 1
                if ev < -1e-6:
                    n_neg_v += 1

                dyn = 4.0 * ops.a_full @ ops.v_full
                if math.isclose(j_ratio, 1.0, abs_tol=1e-12):
                    w_lo, w_hi, tail = _exact_rank2_roots(dyn)
                    max_tail = max(max_tail, tail)
                else:
                    w_all = np.sort(np.linalg.eigvals(dyn).real)
                    w_lo = float(w_all[0])
                    w_hi = float(w_all[-1])
                min_phys_w2 = min(min_phys_w2, w_lo)
                max_phys_w2 = max(max_phys_w2, w_hi)
                if w_lo < -1e-6:
                    n_neg_phys += 1

                w_naive = np.linalg.eigvals(dyn)
                if float(np.min(w_naive.real)) < -1e-6:
                    n_jordan_neg += 1
                if float(np.max(np.abs(w_naive.imag))) > 1e-6:
                    n_jordan_cplx += 1

    return BZStabilityScan(
        n_grid=n_grid,
        j_ratio=j_ratio,
        u1=u1,
        u2=u2,
        min_a_full_eig=min_a,
        min_v_full_eig=min_v,
        min_vg_eig=min_vg,
        min_aj_eig=min_aj,
        min_physical_w2=min_phys_w2,
        max_physical_w2=max_phys_w2,
        max_charpoly_zero_tail=max_tail,
        n_negative_physical=n_neg_phys,
        n_negative_a_full=n_neg_a,
        n_negative_v_full=n_neg_v,
        n_naive_jordan_negative=n_jordan_neg,
        n_naive_jordan_complex=n_jordan_cplx,
        total_points=n_grid**3,
    )


def hilbert_space_report(n_g: int, lattice_size: int) -> HilbertSpaceReport:
    """Compute exact Hilbert-space dimension n_G^(6 L^3) and complex128 state-vector memory."""
    if n_g < 2 or lattice_size < 1:
        raise ValueError("n_g must be >= 2 and lattice_size must be >= 1")
    n_qudits = 6 * (lattice_size**3)
    dim_exact = int(n_g**n_qudits)
    log10_dim = n_qudits * math.log10(n_g)
    bytes_c128 = dim_exact * 16
    return HilbertSpaceReport(
        n_g=n_g,
        lattice_size=lattice_size,
        n_qudits=n_qudits,
        log10_dim=log10_dim,
        dim_exact=dim_exact,
        bytes_complex128=bytes_c128,
        petabytes_complex128=bytes_c128 / 1e15,
    )


def _kron_list(mats: list[np.ndarray]) -> np.ndarray:
    out = mats[0]
    for mat in mats[1:]:
        out = np.kron(out, mat)
    return out


def _single_site_op(op: np.ndarray, idx: int, n_g: int, n_sites: int = 6) -> np.ndarray:
    eye = np.eye(n_g, dtype=np.complex128)
    mats = [eye] * n_sites
    mats[idx] = op
    return _kron_list(mats)


def _cos_from_unitary(u: np.ndarray) -> np.ndarray:
    return 0.5 * (u + u.conj().T)


def _sin_from_unitary(u: np.ndarray) -> np.ndarray:
    return (u - u.conj().T) / 2.0j


def exact_diag_l1_n_type(
    n_g: int,
    *,
    u1: float = 1.0,
    u2: float = 1.0,
    g_coupling: float = 1.0,
    j_coupling: float = 1.0,
) -> L1ExactDiagResult:
    """Build and diagonalise the compactified periodic L = 1 N-type Hamiltonian.

    Basis ordering of the 6 qudits: ``(xx, yy, zz, xy, yz, zx)``.
    NOTE: ``L = 1`` tests the non-commuting compactified Weyl clock/shift algebra and finite gap
    at ``n_G = 3`` (plus accidental triviality at ``n_G = 2``), NOT finite-momentum dispersion.
    """
    if n_g not in (2, 3):
        raise ValueError(f"Exact L=1 dense ED supports n_g in (2, 3), got {n_g}")

    omega = np.exp(2.0j * math.pi / n_g)
    w_l_loc = np.diag([omega**m for m in range(n_g)]).astype(np.complex128)
    w_th_loc = np.zeros((n_g, n_g), dtype=np.complex128)
    for m in range(n_g):
        w_th_loc[(m + 1) % n_g, m] = 1.0

    # Verify Weyl clock/shift relation W_L W_th = exp(2 pi i / n_g) W_th W_L.
    wl_ops = [_single_site_op(w_l_loc, i, n_g) for i in range(6)]
    wth_ops = [_single_site_op(w_th_loc, i, n_g) for i in range(6)]
    eye = np.eye(n_g**6, dtype=np.complex128)

    # Indices: 0=xx, 1=yy, 2=zz, 3=xy, 4=yz, 5=zx.
    def pow_u(op: np.ndarray, p: int) -> np.ndarray:
        if p == 0:
            return eye
        if p > 0:
            return np.linalg.matrix_power(op, p)
        return np.linalg.matrix_power(op.conj().T, -p)

    # Constraint operators on periodic L = 1.
    u_qx = pow_u(wl_ops[0], 2) @ pow_u(wl_ops[3], 2) @ pow_u(wl_ops[5], 2)
    u_qy = pow_u(wl_ops[1], 2) @ pow_u(wl_ops[3], 2) @ pow_u(wl_ops[4], 2)
    u_qz = pow_u(wl_ops[2], 2) @ pow_u(wl_ops[4], 2) @ pow_u(wl_ops[5], 2)
    u_eta = (
        pow_u(wth_ops[0], 8)
        @ pow_u(wth_ops[1], 8)
        @ pow_u(wth_ops[2], 8)
        @ pow_u(wth_ops[3], -4)
        @ pow_u(wth_ops[4], -4)
        @ pow_u(wth_ops[5], -4)
    )

    h_u = n_g * u2 * (eye - _cos_from_unitary(u_eta))
    for uq in (u_qx, u_qy, u_qz):
        h_u = h_u + n_g * u1 * (eye - _cos_from_unitary(uq))

    # Electric/kinetic term H_J (Eq. after H_J' in lqgrv.tex lines 2354-2357).
    h_j = n_g * j_coupling * (
        (eye - _cos_from_unitary(wl_ops[0]))
        + (eye - _cos_from_unitary(wl_ops[1]))
        + (eye - _cos_from_unitary(wl_ops[2]))
        + 2.0 * (eye - _cos_from_unitary(wl_ops[3]))
        + 2.0 * (eye - _cos_from_unitary(wl_ops[4]))
        + 2.0 * (eye - _cos_from_unitary(wl_ops[5]))
        - 0.5 * (eye - _cos_from_unitary(wl_ops[0] @ wl_ops[1] @ wl_ops[2]))
    )

    # Magnetic/curvature term H_g (lqgrv.tex lines 2324-2327).
    u_rxx = pow_u(wth_ops[5], 2) @ pow_u(wth_ops[3], -2)
    u_ryy = pow_u(wth_ops[3], 2) @ pow_u(wth_ops[4], -2)
    u_rzz = pow_u(wth_ops[4], 2) @ pow_u(wth_ops[5], -2)

    u_rxy = pow_u(wth_ops[1], 4) @ pow_u(wth_ops[4], -2)
    u_ryx = pow_u(wth_ops[0], -4) @ pow_u(wth_ops[5], 2)
    u_ryz = pow_u(wth_ops[2], 4) @ pow_u(wth_ops[5], -2)
    u_rzy = pow_u(wth_ops[1], -4) @ pow_u(wth_ops[3], 2)
    u_rzx = pow_u(wth_ops[0], 4) @ pow_u(wth_ops[3], -2)
    u_rxz = pow_u(wth_ops[2], -4) @ pow_u(wth_ops[4], 2)

    h_g = (0.25 * n_g * g_coupling) * (
        (eye - _cos_from_unitary(u_rxx))
        + (eye - _cos_from_unitary(u_ryy))
        + (eye - _cos_from_unitary(u_rzz))
        + _sin_from_unitary(u_rxy) @ _sin_from_unitary(u_ryx)
        + _sin_from_unitary(u_ryz) @ _sin_from_unitary(u_rzy)
        + _sin_from_unitary(u_rzx) @ _sin_from_unitary(u_rxz)
    )

    h_tot = h_u + h_j + h_g
    herm_err = float(np.linalg.norm(h_tot - h_tot.conj().T))
    q_eta_comm = float(np.linalg.norm(u_qx @ u_eta - u_eta @ u_qx))
    hu_hj_comm = float(np.linalg.norm(h_u @ h_j - h_j @ h_u))
    hu_hg_comm = float(np.linalg.norm(h_u @ h_g - h_g @ h_u))

    evals = np.linalg.eigvalsh(0.5 * (h_tot + h_tot.conj().T))
    # Distinct energy gap above the ground state (respecting any exact degeneracy).
    e0 = float(evals[0])
    above = evals[evals > e0 + 1e-8]
    e1 = float(above[0]) if len(above) else e0

    return L1ExactDiagResult(
        n_g=n_g,
        dim=n_g**6,
        hermitian_err=herm_err,
        q_eta_commutator=q_eta_comm,
        hu_hj_commutator=hu_hj_comm,
        hu_hg_commutator=hu_hg_comm,
        e0=e0,
        e1=e1,
        gap=e1 - e0,
        e_max=float(evals[-1]),
        low_eigenvalues=tuple(float(x) for x in evals[:12]),
    )
