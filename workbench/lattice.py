"""1D and 2D discrete coupled-oscillator lattice wave and acoustic-metric solvers."""

from dataclasses import dataclass
import math
import numpy as np
from scipy.signal import find_peaks


@dataclass(frozen=True)
class LatticeResult:
    """Output of a 1D Gaussian wavepacket propagation run."""

    x: np.ndarray
    u_initial: np.ndarray
    u_final: np.ndarray
    energy_history: np.ndarray
    centroid_initial: float
    centroid_final: float
    measured_group_velocity: float
    analytic_group_velocity: float
    total_time: float


@dataclass(frozen=True)
class DoubleSlitResult:
    """Output of a 2D coupled-lattice double-slit interference run."""

    intensity_2d: np.ndarray
    detector_y: np.ndarray
    detector_intensity: np.ndarray
    peak_positions: np.ndarray
    measured_fringe_spacing: float
    analytic_fringe_spacing: float
    wall_x: int
    detector_x: int


@dataclass(frozen=True)
class AcousticResult:
    """Output of a 2D inhomogeneous-coupling acoustic-lens run."""

    intensity_2d: np.ndarray
    c_field: np.ndarray
    detector_y: np.ndarray
    detector_intensity: np.ndarray
    detector_centroid_y: float
    detector_x: int


def analytic_dispersion(
    k: np.ndarray,
    c_s: float = 1.0,
    a: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return exact (omega, v_phase, v_group) for a 1D parity-symmetric harmonic lattice."""
    if c_s <= 0.0 or a <= 0.0:
        raise ValueError("c_s and a must be strictly positive")
    k_arr = np.asarray(k, dtype=float)
    omega = (2.0 * c_s / a) * np.abs(np.sin(0.5 * k_arr * a))
    with np.errstate(divide="ignore", invalid="ignore"):
        v_phase = np.where(np.abs(k_arr) > 0.0, omega / np.abs(k_arr), c_s)
    v_group = c_s * np.cos(0.5 * k_arr * a)
    return omega, v_phase, v_group


def _energy_centroid_1d(u: np.ndarray, v: np.ndarray, x: np.ndarray, c_over_a_sq: float) -> tuple[float, float]:
    du_plus = np.roll(u, -1) - u
    du_minus = u - np.roll(u, 1)
    energy_density = 0.5 * (v**2) + 0.25 * c_over_a_sq * (du_plus**2 + du_minus**2)
    total_energy = float(np.sum(energy_density))
    centroid = float(np.sum(x * energy_density) / total_energy)
    return total_energy, centroid


def simulate_1d_wavepacket(
    n_sites: int,
    steps: int,
    dt: float,
    k0: float,
    sigma: float,
    a: float = 1.0,
    c_s: float = 1.0,
) -> LatticeResult:
    """Propagate a right-moving 1D Gaussian wavepacket using symplectic velocity-Verlet."""
    if n_sites < 32 or steps < 1:
        raise ValueError("n_sites must be >= 32 and steps >= 1")
    if dt <= 0.0 or a <= 0.0 or c_s <= 0.0 or sigma <= 0.0:
        raise ValueError("dt, a, c_s, and sigma must be strictly positive")
    courant = c_s * dt / a
    if courant > 0.5:
        raise ValueError(f"1D CFL stability violated: nu={courant:.3f} > 0.5")

    x = np.arange(n_sites, dtype=float) * a
    x0 = 0.25 * n_sites * a
    dx = x - x0
    omega0 = (2.0 * c_s / a) * math.sin(0.5 * k0 * a)
    vg0 = c_s * math.cos(0.5 * k0 * a)

    env = np.exp(-(dx**2) / (2.0 * sigma**2))
    phase = k0 * dx
    u = env * np.cos(phase)
    # Time derivative of Re[exp(-(x - x0 - vg*t)^2 / (2*sigma^2) + i*(k0*(x-x0) - omega0*t))] at t=0.
    v = env * ((vg0 * dx / (sigma**2)) * np.cos(phase) + omega0 * np.sin(phase))

    u_initial = u.copy()
    c_over_a_sq = (c_s / a) ** 2

    def accel_1d(field: np.ndarray) -> np.ndarray:
        return c_over_a_sq * (np.roll(field, -1) - 2.0 * field + np.roll(field, 1))

    acc = accel_1d(u)
    energy_history = np.empty(steps + 1, dtype=float)
    e0, c0 = _energy_centroid_1d(u, v, x, c_over_a_sq)
    energy_history[0] = e0

    for step in range(1, steps + 1):
        v_half = v + 0.5 * dt * acc
        u = u + dt * v_half
        acc = accel_1d(u)
        v = v_half + 0.5 * dt * acc
        e_now, _ = _energy_centroid_1d(u, v, x, c_over_a_sq)
        energy_history[step] = e_now

    _, c_final = _energy_centroid_1d(u, v, x, c_over_a_sq)
    total_time = steps * dt
    measured_vg = (c_final - c0) / total_time

    return LatticeResult(
        x=x,
        u_initial=u_initial,
        u_final=u.copy(),
        energy_history=energy_history,
        centroid_initial=c0,
        centroid_final=c_final,
        measured_group_velocity=measured_vg,
        analytic_group_velocity=vg0,
        total_time=total_time,
    )


def _build_sponge_damping(nx: int, ny: int, width: int = 18, max_damp: float = 0.08) -> np.ndarray:
    ix = np.arange(nx, dtype=float)[:, None]
    iy = np.arange(ny, dtype=float)[None, :]
    dx = np.maximum(0.0, np.maximum(width - ix, ix - (nx - 1 - width))) / float(width)
    dy = np.maximum(0.0, np.maximum(width - iy, iy - (ny - 1 - width))) / float(width)
    ramp = np.maximum(dx, dy)
    return np.exp(-max_damp * (ramp**2))


def simulate_2d_double_slit(
    nx: int,
    ny: int,
    steps: int,
    dt: float,
    k0: float,
    slit_sep: int,
    slit_width: int,
    a: float = 1.0,
    c_s: float = 1.0,
) -> DoubleSlitResult:
    """Drive a 2D harmonic lattice through two slits and measure detector fringe spacing."""
    if dt <= 0.0 or a <= 0.0 or c_s <= 0.0 or k0 <= 0.0:
        raise ValueError("dt, a, c_s, and k0 must be strictly positive")
    courant = c_s * dt / a
    if courant > 0.35:
        raise ValueError(f"2D CFL stability violated: nu={courant:.3f} > 0.35")

    sponge_w = 18
    if nx < 2 * sponge_w + 40 or ny < 2 * sponge_w + slit_sep + 2 * slit_width + 10:
        raise ValueError("2D grid too small for sponge boundary and slit geometry")

    u = np.zeros((nx, ny), dtype=float)
    v = np.zeros((nx, ny), dtype=float)
    damp = _build_sponge_damping(nx, ny, width=sponge_w, max_damp=0.08)

    src_x = sponge_w + 6
    wall_x = src_x + 12
    det_x = nx - sponge_w - 8

    cy = ny // 2
    half_sep = slit_sep // 2
    half_w = max(1, slit_width // 2)
    wall_mask = np.ones(ny, dtype=bool)
    s1_lo = max(0, cy - half_sep - half_w)
    s1_hi = min(ny, cy - half_sep + (slit_width - half_w))
    s2_lo = max(0, cy + half_sep - half_w)
    s2_hi = min(ny, cy + half_sep + (slit_width - half_w))
    wall_mask[s1_lo:s1_hi] = False
    wall_mask[s2_lo:s2_hi] = False

    omega0 = (2.0 * c_s / a) * math.sin(0.5 * k0 * a)
    c_over_a_sq = (c_s / a) ** 2

    avg_start = max(1, steps - 160)
    intensity_accum = np.zeros((nx, ny), dtype=float)
    avg_count = 0

    def accel_2d(field: np.ndarray) -> np.ndarray:
        out = np.zeros_like(field)
        out[1:-1, 1:-1] = c_over_a_sq * (
            field[2:, 1:-1] + field[:-2, 1:-1] + field[1:-1, 2:] + field[1:-1, :-2] - 4.0 * field[1:-1, 1:-1]
        )
        return out

    acc = accel_2d(u)
    for step in range(1, steps + 1):
        t = step * dt
        ramp = min(1.0, step / 25.0)
        v_half = (v + 0.5 * dt * acc) * damp
        u = u + dt * v_half
        u[src_x, sponge_w:-sponge_w] = ramp * math.sin(omega0 * t)
        u[wall_x, wall_mask] = 0.0
        v_half[wall_x, wall_mask] = 0.0

        acc = accel_2d(u)
        v = (v_half + 0.5 * dt * acc) * damp
        v[wall_x, wall_mask] = 0.0

        if step >= avg_start:
            intensity_accum += u**2
            avg_count += 1

    intensity_2d = intensity_accum / max(1, avg_count)
    det_y = np.arange(sponge_w, ny - sponge_w, dtype=float)
    det_int = intensity_2d[det_x, sponge_w : ny - sponge_w]

    wavelength = 2.0 * math.pi / k0
    screen_dist = float(det_x - wall_x) * a
    analytic_spacing = wavelength * screen_dist / (float(slit_sep) * a)

    min_dist = max(3, int(round(0.55 * analytic_spacing / a)))
    peaks, _ = find_peaks(det_int, distance=min_dist, prominence=0.05 * float(np.max(det_int)))
    peak_y = det_y[peaks]
    # Measure spacing from the central pair of symmetric fringes around cy for clean small-angle comparison.
    measured_spacing = 0.0
    if len(peak_y) >= 3:
        center_idx = int(np.argmin(np.abs(peak_y - cy)))
        if 0 < center_idx < len(peak_y) - 1:
            measured_spacing = 0.5 * float(peak_y[center_idx + 1] - peak_y[center_idx - 1])
        else:
            measured_spacing = float(np.median(np.diff(peak_y)))
    elif len(peak_y) == 2:
        measured_spacing = float(peak_y[1] - peak_y[0])

    return DoubleSlitResult(
        intensity_2d=intensity_2d,
        detector_y=det_y,
        detector_intensity=det_int,
        peak_positions=peak_y,
        measured_fringe_spacing=measured_spacing,
        analytic_fringe_spacing=analytic_spacing,
        wall_x=wall_x,
        detector_x=det_x,
    )


def simulate_2d_acoustic_lens(
    nx: int,
    ny: int,
    steps: int,
    dt: float,
    k0: float,
    c_field: np.ndarray,
    beam_y: float | None = None,
    a: float = 1.0,
) -> AcousticResult:
    """Propagate a collimated beam through an inhomogeneous coupling field c(x, y)."""
    c_arr = np.asarray(c_field, dtype=float)
    if c_arr.shape != (nx, ny):
        raise ValueError(f"c_field shape {c_arr.shape} does not match ({nx}, {ny})")
    if np.any(c_arr <= 0.0):
        raise ValueError("c_field entries must be strictly positive")
    if dt <= 0.0 or a <= 0.0 or k0 <= 0.0:
        raise ValueError("dt, a, and k0 must be strictly positive")

    c_max = float(np.max(c_arr))
    courant = c_max * dt / a
    if courant > 0.35:
        raise ValueError(f"2D CFL stability violated: nu={courant:.3f} > 0.35")

    sponge_w = 18
    u = np.zeros((nx, ny), dtype=float)
    v = np.zeros((nx, ny), dtype=float)
    damp = _build_sponge_damping(nx, ny, width=sponge_w, max_damp=0.08)

    # Half-grid squared wave speeds for the self-adjoint divergence stencil.
    c2 = c_arr**2
    cx2 = 0.5 * (c2[1:, :] + c2[:-1, :])
    cy2 = 0.5 * (c2[:, 1:] + c2[:, :-1])
    inv_a2 = 1.0 / (a**2)

    src_x = sponge_w + 6
    det_x = nx - sponge_w - 8
    y_center = (ny * 0.5) if beam_y is None else float(beam_y)
    y_idx = np.arange(ny, dtype=float)
    beam_profile = np.exp(-((y_idx - y_center) ** 2) / (2.0 * 5.5**2))

    c_src = float(c_arr[src_x, int(round(y_center))])
    omega0 = (2.0 * c_src / a) * math.sin(0.5 * k0 * a)

    avg_start = max(1, steps - 120)
    intensity_accum = np.zeros((nx, ny), dtype=float)
    avg_count = 0

    def accel_inhom(field: np.ndarray) -> np.ndarray:
        out = np.zeros_like(field)
        fx = cx2[1:, 1:-1] * (field[2:, 1:-1] - field[1:-1, 1:-1]) - cx2[:-1, 1:-1] * (
            field[1:-1, 1:-1] - field[:-2, 1:-1]
        )
        fy = cy2[1:-1, 1:] * (field[1:-1, 2:] - field[1:-1, 1:-1]) - cy2[1:-1, :-1] * (
            field[1:-1, 1:-1] - field[1:-1, :-2]
        )
        out[1:-1, 1:-1] = (fx + fy) * inv_a2
        return out

    acc = accel_inhom(u)
    for step in range(1, steps + 1):
        t = step * dt
        ramp = min(1.0, step / 25.0)
        v_half = (v + 0.5 * dt * acc) * damp
        u = u + dt * v_half
        u[src_x, sponge_w:-sponge_w] = ramp * math.sin(omega0 * t) * beam_profile[sponge_w:-sponge_w]
        acc = accel_inhom(u)
        v = (v_half + 0.5 * dt * acc) * damp
        if step >= avg_start:
            intensity_accum += u**2
            avg_count += 1

    intensity_2d = intensity_accum / max(1, avg_count)
    det_y = np.arange(sponge_w, ny - sponge_w, dtype=float)
    det_int = intensity_2d[det_x, sponge_w : ny - sponge_w]
    total_int = float(np.sum(det_int))
    centroid_y = float(np.sum(det_y * det_int) / total_int) if total_int > 0.0 else float(y_center)

    return AcousticResult(
        intensity_2d=intensity_2d,
        c_field=c_arr,
        detector_y=det_y,
        detector_intensity=det_int,
        detector_centroid_y=centroid_y,
        detector_x=det_x,
    )
