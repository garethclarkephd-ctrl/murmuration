"""Analytical and numerical tests for 1D and 2D coupled-lattice wave solvers."""

import math
import numpy as np
import pytest

from workbench.lattice import (
    analytic_dispersion,
    simulate_1d_wavepacket,
    simulate_2d_acoustic_lens,
    simulate_2d_double_slit,
)


def test_cfl_guard_raises_value_error() -> None:
    with pytest.raises(ValueError):
        simulate_1d_wavepacket(n_sites=128, steps=10, dt=0.6, k0=0.2, sigma=8.0, a=1.0, c_s=1.0)
    with pytest.raises(ValueError):
        simulate_2d_double_slit(nx=64, ny=64, steps=10, dt=0.4, k0=0.5, slit_sep=16, slit_width=4)
    c_uniform = np.ones((64, 64), dtype=float)
    with pytest.raises(ValueError):
        simulate_2d_acoustic_lens(nx=64, ny=64, steps=10, dt=0.4, k0=0.5, c_field=c_uniform)


def test_1d_leapfrog_energy_conservation() -> None:
    result = simulate_1d_wavepacket(
        n_sites=512,
        steps=1000,
        dt=0.15,
        k0=0.35,
        sigma=14.0,
        a=1.0,
        c_s=1.0,
    )
    energies = result.energy_history
    rel_drift = float(np.max(np.abs(energies - energies[0])) / energies[0])
    assert rel_drift < 1e-4


@pytest.mark.parametrize("k0", [0.1, 1.2])
def test_1d_simulated_group_velocity_matches_analytic(k0: float) -> None:
    result = simulate_1d_wavepacket(
        n_sites=800,
        steps=1200,
        dt=0.15,
        k0=k0,
        sigma=24.0,
        a=1.0,
        c_s=1.0,
    )
    _, _, expected_vg = analytic_dispersion(np.array([k0]), c_s=1.0, a=1.0)
    assert math.isclose(result.measured_group_velocity, float(expected_vg[0]), rel_tol=0.01)


def test_2d_double_slit_fringe_spacing() -> None:
    # Long-wavelength regime (k0*a ~ 0.48) where 2D square-lattice anisotropy stays small.
    k0 = 2.0 * math.pi / 13.0
    slit_sep = 52
    result = simulate_2d_double_slit(
        nx=180,
        ny=220,
        steps=1050,
        dt=0.2,
        k0=k0,
        slit_sep=slit_sep,
        slit_width=6,
    )
    assert result.measured_fringe_spacing > 0.0
    assert math.isclose(
        result.measured_fringe_spacing,
        result.analytic_fringe_spacing,
        rel_tol=0.05,
    )


def test_2d_acoustic_lens_deflects_beam_inward() -> None:
    nx, ny = 128, 128
    x = np.arange(nx, dtype=float)[:, None]
    y = np.arange(ny, dtype=float)[None, :]
    cx, cy = nx * 0.5, ny * 0.5
    r2 = (x - cx) ** 2 + (y - cy) ** 2
    c_lens = 1.0 - 0.35 * np.exp(-r2 / (2.0 * 14.0**2))
    c_uniform = np.ones((nx, ny), dtype=float)

    beam_y_offset = 16.0
    res_lens = simulate_2d_acoustic_lens(
        nx=nx,
        ny=ny,
        steps=750,
        dt=0.2,
        k0=2.0 * math.pi / 8.0,
        c_field=c_lens,
        beam_y=cy + beam_y_offset,
    )
    res_ctrl = simulate_2d_acoustic_lens(
        nx=nx,
        ny=ny,
        steps=750,
        dt=0.2,
        k0=2.0 * math.pi / 8.0,
        c_field=c_uniform,
        beam_y=cy + beam_y_offset,
    )
    # Beam launched at y > cy should bend inward (toward smaller y, closer to cy).
    inward_shift = res_ctrl.detector_centroid_y - res_lens.detector_centroid_y
    assert inward_shift > 1.5
