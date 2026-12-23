"""H10: Non-cubic, icosahedral, and disordered rank-2 gauge bond-tensor anisotropy."""

from __future__ import annotations

from dataclasses import dataclass
from functools import lru_cache
import math
from typing import Literal, Sequence

import numpy as np

from workbench.bounds import GW_LINEAR_BIREFRINGENCE
from workbench.lattice_spin2 import spin2_frobenius_basis

PointGroup = Literal["O", "T", "D6", "I"]
GeometryName = Literal["SC", "FCC", "BCC", "tetrahedral", "hexagonal", "icosahedral"]

_BASIS = spin2_frobenius_basis()
_PHI = (1.0 + math.sqrt(5.0)) / 2.0


@dataclass(frozen=True)
class GeometryBirefringenceResult:
    """Rank-4 (l=4) and rank-6 (l=6) tensor birefringence across a Fibonacci grid on S^2."""

    geometry: GeometryName
    directions: np.ndarray
    biref_rank4_map: np.ndarray
    biref_rank6_map: np.ndarray
    max_biref_rank4: float
    max_biref_rank6: float
    rank4_iso_residual: float
    rank6_iso_residual: float
    gate_g10_2_rank4_isotropic: bool
    gate_g10_3_rank6_isotropic: bool


@dataclass(frozen=True)
class RandomBondScalingResult:
    """Disordered bond-shell ensemble birefringence decay versus bond count N_bonds."""

    bond_counts: tuple[int, ...]
    mean_max_biref: tuple[float, ...]
    std_max_biref: tuple[float, ...]
    log_log_slope: float


def _rot_axis(axis: Sequence[float], angle: float) -> np.ndarray:
    a = np.asarray(axis, dtype=float)
    a /= np.linalg.norm(a)
    k_mat = np.array([[0.0, -a[2], a[1]], [a[2], 0.0, -a[0]], [-a[1], a[0], 0.0]])
    return np.eye(3) + math.sin(angle) * k_mat + (1.0 - math.cos(angle)) * (k_mat @ k_mat)


def _generate_group(gens: Sequence[np.ndarray], max_size: int = 120) -> list[np.ndarray]:
    grp = [np.eye(3)]

    def _present(mat: np.ndarray) -> bool:
        return any(np.allclose(mat, g, atol=1e-6) for g in grp)

    idx = 0
    while idx < len(grp) and len(grp) <= max_size:
        g = grp[idx]
        for gen in gens:
            prod = g @ gen
            if not _present(prod):
                grp.append(prod)
        idx += 1
    return grp


@lru_cache(maxsize=8)
def count_spin2_quadratic_invariants(group: PointGroup) -> int:
    """Count independent O-symmetric 5x5 quadratic stiffnesses on spin-2 (1 = forced isotropic)."""
    if group == "O":
        gens = [_rot_axis([0, 0, 1], math.pi / 2), _rot_axis([1, 1, 1], 2 * math.pi / 3)]
    elif group == "T":
        gens = [_rot_axis([1, 1, 1], 2 * math.pi / 3), _rot_axis([0, 0, 1], math.pi)]
    elif group == "D6":
        gens = [_rot_axis([0, 0, 1], math.pi / 3), _rot_axis([1, 0, 0], math.pi)]
    elif group == "I":
        gens = [_rot_axis([0, 1, _PHI], 2 * math.pi / 5), _rot_axis([1, 1, 1], 2 * math.pi / 3)]
    else:
        raise ValueError(f"Unsupported point group: {group!r}")

    grp = _generate_group(gens)
    sym_basis: list[np.ndarray] = []
    for i in range(5):
        for j in range(i, 5):
            m = np.zeros((5, 5), dtype=float)
            m[i, j] = m[j, i] = 1.0 if i == j else (1.0 / math.sqrt(2.0))
            sym_basis.append(m)

    proj = np.zeros((15, 15), dtype=float)
    for rot in grp:
        d2 = np.einsum("aij,ik,bkl,jl->ab", _BASIS, rot, _BASIS, rot)
        rep = np.zeros((15, 15), dtype=float)
        for a, ba in enumerate(sym_basis):
            transformed = d2 @ ba @ d2.T
            for b, bb in enumerate(sym_basis):
                rep[b, a] = float(np.sum(bb * transformed))
        proj += rep
    proj /= float(len(grp))
    return int(np.sum(np.linalg.eigvalsh(proj) > 0.5))


def character_multiplicity_so3(group: Literal["O", "I"], ell: int) -> int:
    """Return exact multiplicity of the trivial irrep in SO(3) spin-ell restricted to O or I."""
    if ell < 0:
        raise ValueError(f"ell must be non-negative, got {ell}")

    def chi(angle: float) -> float:
        if abs(angle) < 1e-12:
            return float(2 * ell + 1)
        return math.sin((ell + 0.5) * angle) / math.sin(0.5 * angle)

    if group == "O":
        classes = [(1, 0.0), (3, math.pi), (6, math.pi / 2), (6, math.pi), (8, 2 * math.pi / 3)]
        order = 24
    elif group == "I":
        classes = [(1, 0.0), (15, math.pi), (20, 2 * math.pi / 3), (12, 2 * math.pi / 5), (12, 4 * math.pi / 5)]
        order = 60
    else:
        raise ValueError(f"Unsupported group: {group!r}")

    mult = sum(count * chi(theta) for count, theta in classes) / float(order)
    return int(round(mult))


def fibonacci_sphere(n_dirs: int = 256) -> np.ndarray:
    """Return nearly uniform unit wavevector directions on S^2."""
    idx = np.arange(n_dirs, dtype=float)
    z = 1.0 - 2.0 * (idx + 0.5) / float(n_dirs)
    r = np.sqrt(np.maximum(0.0, 1.0 - z * z))
    angle = idx * (2.0 * math.pi / (_PHI * _PHI))
    return np.column_stack([r * np.cos(angle), r * np.sin(angle), z])


def bond_shell_directions(geometry: GeometryName) -> np.ndarray:
    """Return unit bond vectors for a crystalline or icosahedral bond shell."""
    if geometry == "SC":
        raw = [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0], [0, 0, 1], [0, 0, -1]]
    elif geometry == "FCC":
        raw = (
            [[s1, s2, 0] for s1 in (-1, 1) for s2 in (-1, 1)]
            + [[s1, 0, s2] for s1 in (-1, 1) for s2 in (-1, 1)]
            + [[0, s1, s2] for s1 in (-1, 1) for s2 in (-1, 1)]
        )
    elif geometry == "BCC":
        raw = [[s1, s2, s3] for s1 in (-1, 1) for s2 in (-1, 1) for s3 in (-1, 1)]
    elif geometry == "tetrahedral":
        raw = [[1, 1, 1], [1, -1, -1], [-1, 1, -1], [-1, -1, 1]]
    elif geometry == "hexagonal":
        raw = [[math.cos(a * math.pi / 3.0), math.sin(a * math.pi / 3.0), 0.0] for a in range(6)] + [
            [0.0, 0.0, 1.0],
            [0.0, 0.0, -1.0],
        ]
    elif geometry == "icosahedral":
        raw = (
            [[0.0, s1, s2 * _PHI] for s1 in (-1.0, 1.0) for s2 in (-1.0, 1.0)]
            + [[s1, s2 * _PHI, 0.0] for s1 in (-1.0, 1.0) for s2 in (-1.0, 1.0)]
            + [[s1 * _PHI, 0.0, s2] for s1 in (-1.0, 1.0) for s2 in (-1.0, 1.0)]
        )
    else:
        raise ValueError(f"Unsupported geometry: {geometry!r}")
    arr = np.asarray(raw, dtype=float)
    return arr / np.linalg.norm(arr, axis=1, keepdims=True)


def _tt_polarization_frames(dirs: np.ndarray) -> np.ndarray:
    """Return shape (N, 2, 3, 3) orthonormal transverse-traceless basis (e_+, e_x) for each k_hat."""
    n = len(dirs)
    frames = np.zeros((n, 2, 3, 3), dtype=float)
    for i, kh in enumerate(dirs):
        trial = np.array([1.0, 0.0, 0.0]) if abs(kh[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
        e1 = np.cross(kh, trial)
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(kh, e1)
        frames[i, 0] = (np.outer(e1, e1) - np.outer(e2, e2)) / math.sqrt(2.0)
        frames[i, 1] = (np.outer(e1, e2) + np.outer(e2, e1)) / math.sqrt(2.0)
    return frames


def _isotropic_rank4_tensor() -> np.ndarray:
    eye = np.eye(3, dtype=float)
    return (
        np.einsum("ij,kl->ijkl", eye, eye)
        + np.einsum("ik,jl->ijkl", eye, eye)
        + np.einsum("il,jk->ijkl", eye, eye)
    ) / 15.0


def _biref_map_from_t4(t4: np.ndarray, frames: np.ndarray) -> np.ndarray:
    m_mat = np.einsum("naij,ijkl,nbkl->nab", frames, t4, frames)
    ev = np.linalg.eigvalsh(m_mat)
    c1 = np.sqrt(np.maximum(ev[:, 0], 0.0))
    c2 = np.sqrt(np.maximum(ev[:, 1], 0.0))
    denom = 0.5 * (c1 + c2)
    return np.where(denom > 1e-12, np.abs(c2 - c1) / denom, 0.0)


def _biref_map_from_t6(t6: np.ndarray, dirs: np.ndarray, frames: np.ndarray) -> np.ndarray:
    m_mat = np.einsum("naij,ijklmp,nm,np,nbkl->nab", frames, t6, dirs, dirs, frames)
    ev = np.linalg.eigvalsh(m_mat)
    c1 = np.sqrt(np.maximum(ev[:, 0], 0.0))
    c2 = np.sqrt(np.maximum(ev[:, 1], 0.0))
    denom = 0.5 * (c1 + c2)
    return np.where(denom > 1e-12, np.abs(c2 - c1) / denom, 0.0)


def evaluate_geometry_birefringence(geometry: GeometryName, n_dirs: int = 256) -> GeometryBirefringenceResult:
    """Evaluate rank-4 and rank-6 tensor birefringence and isotropic residuals over S^2."""
    bonds = bond_shell_directions(geometry)
    dirs = fibonacci_sphere(n_dirs)
    frames = _tt_polarization_frames(dirs)

    t4 = np.einsum("ni,nj,nk,nl->ijkl", bonds, bonds, bonds, bonds) / float(len(bonds))
    t6 = np.einsum("ni,nj,nk,nl,nm,np->ijklmp", bonds, bonds, bonds, bonds, bonds, bonds) / float(len(bonds))

    b4_map = _biref_map_from_t4(t4, frames)
    b6_map = _biref_map_from_t6(t6, dirs, frames)

    # Exact isotropic rank-4 residual; for rank-6 compare against exact continuum spherical average (1/105 * 15 pairings).
    t4_iso = _isotropic_rank4_tensor()
    r4_res = float(np.linalg.norm(t4 - t4_iso))

    # Build exact isotropic rank-6 residual via angular variance of M^(6) vs its spherical mean.
    # For isotropic T6, M^(6)_{ab}(k_hat) = (2/105) delta_{ab} identically on S^2.
    m6_all = np.einsum("naij,ijklmp,nm,np,nbkl->nab", frames, t6, dirs, dirs, frames)
    m6_iso = (2.0 / 105.0) * np.eye(2, dtype=float)[None, :, :]
    r6_res = float(np.sqrt(np.mean(np.sum((m6_all - m6_iso) ** 2, axis=(1, 2)))))

    max_b4 = float(np.max(b4_map))
    max_b6 = float(np.max(b6_map))
    return GeometryBirefringenceResult(
        geometry=geometry,
        directions=dirs,
        biref_rank4_map=b4_map,
        biref_rank6_map=b6_map,
        max_biref_rank4=max_b4,
        max_biref_rank6=max_b6,
        rank4_iso_residual=r4_res,
        rank6_iso_residual=r6_res,
        gate_g10_2_rank4_isotropic=(max_b4 <= GW_LINEAR_BIREFRINGENCE.limit_value),
        gate_g10_3_rank6_isotropic=(max_b6 <= GW_LINEAR_BIREFRINGENCE.limit_value),
    )


def evaluate_random_bond_scaling(
    bond_counts: Sequence[int] = (12, 32, 128, 512, 2048),
    n_trials: int = 32,
    n_dirs: int = 128,
    seed: int = 42,
) -> RandomBondScalingResult:
    """Measure ensemble mean/std of max rank-4 birefringence over S^2 for isotropic random bond shells."""
    rng = np.random.default_rng(seed)
    dirs = fibonacci_sphere(n_dirs)
    frames = _tt_polarization_frames(dirs)

    means: list[float] = []
    stds: list[float] = []
    counts = tuple(int(c) for c in bond_counts)

    for n_bonds in counts:
        trial_maxes: list[float] = []
        for _ in range(n_trials):
            vecs = rng.normal(size=(n_bonds, 3))
            vecs /= np.linalg.norm(vecs, axis=1, keepdims=True)
            t4 = np.einsum("ni,nj,nk,nl->ijkl", vecs, vecs, vecs, vecs) / float(n_bonds)
            trial_maxes.append(float(np.max(_biref_map_from_t4(t4, frames))))
        arr = np.asarray(trial_maxes, dtype=float)
        means.append(float(np.mean(arr)))
        stds.append(float(np.std(arr)))

    slope = float(np.polyfit(np.log(np.asarray(counts, dtype=float)), np.log(np.asarray(means, dtype=float)), 1)[0])
    return RandomBondScalingResult(
        bond_counts=counts,
        mean_max_biref=tuple(means),
        std_max_biref=tuple(stds),
        log_log_slope=slope,
    )
