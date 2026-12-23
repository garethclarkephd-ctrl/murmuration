"""Diagnostic matplotlib figures for Walls 1, 2, and 3."""

from __future__ import annotations

import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from workbench.bounds import (
    CASSINI_PPN_GAMMA,
    CRAB_CHERENKOV_1P4PEV,
    E_PL_GEV,
    LEP_SYNCHROTRON,
    M_E_GEV,
    RHO_VAC_OBS_GEV4,
    VLBI_SOLAR_DEFLECTION,
)
from workbench.fermions import (
    kaplan_domain_wall_spectrum,
    naive_dirac_dispersion,
    smg_fidkowski_kitaev_gap,
)
from workbench.gravity import (
    SINGLE_SCALAR_CONTENT,
    SM_NO_NU_R_CONTENT,
    SM_WITH_3NU_R_CONTENT,
    bec_yukawa_potential,
    evaluate_sakharov_induced_gravity,
    ppn_light_deflection_arcsec,
    simulate_1d_sonic_horizon,
    trace_weak_field_ray,
)
from workbench.gu_wen_n_type import (
    exact_diag_l1_n_type,
    hilbert_space_report,
    quadratic_n_type_w2,
)
from workbench.lattice import (
    analytic_dispersion,
    simulate_1d_wavepacket,
    simulate_2d_acoustic_lens,
    simulate_2d_double_slit,
)
from workbench.lattice_spin2 import (
    evaluate_lattice_spin2_run,
    free_response_matrix,
    solve_collective_modes,
)
from workbench.matter_coupling import (
    compute_lattice_static_potential,
    microscope_eotvos_eta,
    required_coupling_universality,
)
from workbench.noncubic_gauge import (
    evaluate_geometry_birefringence,
    evaluate_random_bond_scaling,
)
from workbench.nonlinear_deser import (
    evaluate_deser_closure,
    mercury_perihelion_precession_arcsec_per_century,
)
from workbench.rank2_gauge import (
    _mode_spectrum_at_k,
    pinch_point_structure_factor,
)
from workbench.rg_flow import (
    GAMMA_QED,
    evolve_speed_split,
    required_anomalous_dimension,
)
from workbench.scoring import run_all_scores
from workbench.wall4_scorecard import (
    STATUS_ORDER,
    evaluate_wall4_scorecard,
)


def _plot_lattice_dispersion(out_path: Path) -> None:
    k = np.linspace(0.0, math.pi, 300)
    omega, _, v_group = analytic_dispersion(k, c_s=1.0, a=1.0)
    low_k = simulate_1d_wavepacket(n_sites=512, steps=800, dt=0.15, k0=0.1, sigma=20.0)
    high_k = simulate_1d_wavepacket(n_sites=512, steps=800, dt=0.15, k0=1.2, sigma=20.0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), dpi=140)
    ax1.plot(k, k, "--", color="#666666", label="Continuum light cone (w = c_s k)")
    ax1.plot(k, omega, color="#1f77b4", linewidth=2.0, label="Symmetric lattice w(k)")
    ax1.plot(k, v_group, color="#d62728", linestyle=":", linewidth=2.0, label="Group velocity v_g(k)")
    ax1.set_xlabel("Dimensionless wavenumber k*a")
    ax1.set_ylabel("Frequency / velocity (c_s = a = 1)")
    ax1.set_title("Emergent Light Cone and Short-Wavelength Dispersion")
    ax1.legend(fontsize=8)
    ax1.grid(alpha=0.3)

    ax2.plot(low_k.x, low_k.u_final, color="#1f77b4", label=f"k0*a=0.1 (v_g={low_k.measured_group_velocity:.3f})")
    ax2.plot(high_k.x, high_k.u_final, color="#d62728", alpha=0.85, label=f"k0*a=1.2 (v_g={high_k.measured_group_velocity:.3f})")
    ax2.axvline(low_k.centroid_initial, color="#888888", linestyle="--", linewidth=1.0, label="Initial centroid")
    ax2.set_xlabel("Lattice site x/a")
    ax2.set_ylabel("Displacement u(x)")
    ax2.set_title("1D Wavepacket Speed and Dispersive Lag")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_double_slit(out_path: Path) -> None:
    res = simulate_2d_double_slit(
        nx=180,
        ny=220,
        steps=1050,
        dt=0.2,
        k0=2.0 * math.pi / 13.0,
        slit_sep=52,
        slit_width=6,
    )
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), dpi=140)
    transmitted = res.intensity_2d[res.wall_x + 2 :, :]
    vmax = max(1e-6, float(np.percentile(transmitted, 99.5)))
    im = ax1.imshow(res.intensity_2d.T, origin="lower", cmap="magma", aspect="auto", vmin=0.0, vmax=vmax)
    ax1.axvline(res.wall_x, color="white", linestyle="--", linewidth=1.0, label="Slit barrier")
    ax1.axvline(res.detector_x, color="cyan", linestyle=":", linewidth=1.2, label="Detector line")
    ax1.set_xlabel("x (lattice sites)")
    ax1.set_ylabel("y (lattice sites)")
    ax1.set_title("2D Lattice Double-Slit Intensity (Transmitted Scale)")
    ax1.legend(fontsize=8, loc="upper right")
    fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04, extend="max")

    ax2.plot(res.detector_y, res.detector_intensity, color="#1f77b4", linewidth=1.8)
    for py in res.peak_positions:
        ax2.axvline(py, color="#d62728", linestyle="--", alpha=0.5, linewidth=0.9)
    ax2.set_xlabel("Detector coordinate y")
    ax2.set_ylabel("Time-averaged intensity <u^2>")
    ax2.set_title(
        f"Fringe Spacing: measured {res.measured_fringe_spacing:.1f} vs analytic {res.analytic_fringe_spacing:.1f}"
    )
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_acoustic_lens(out_path: Path) -> None:
    nx, ny = 128, 128
    x = np.arange(nx, dtype=float)[:, None]
    y = np.arange(ny, dtype=float)[None, :]
    cx, cy = nx * 0.5, ny * 0.5
    r2 = (x - cx) ** 2 + (y - cy) ** 2
    c_lens = 1.0 - 0.35 * np.exp(-r2 / (2.0 * 14.0**2))
    c_uniform = np.ones((nx, ny), dtype=float)
    beam_y = cy + 16.0

    res_lens = simulate_2d_acoustic_lens(nx, ny, steps=750, dt=0.2, k0=2.0 * math.pi / 8.0, c_field=c_lens, beam_y=beam_y)
    res_ctrl = simulate_2d_acoustic_lens(nx, ny, steps=750, dt=0.2, k0=2.0 * math.pi / 8.0, c_field=c_uniform, beam_y=beam_y)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), dpi=140)
    im = ax1.imshow(res_lens.intensity_2d.T, origin="lower", cmap="viridis", aspect="auto")
    ax1.contour(c_lens.T, levels=[0.72, 0.82, 0.92], colors="white", linewidths=0.9, alpha=0.8)
    ax1.axhline(cy, color="cyan", linestyle="--", linewidth=0.9, label="Lens centre y")
    ax1.set_xlabel("x (lattice sites)")
    ax1.set_ylabel("y (lattice sites)")
    ax1.set_title("Acoustic Metric Ray Bending (No Singularity)")
    ax1.legend(fontsize=8)
    fig.colorbar(im, ax=ax1, fraction=0.046, pad=0.04)

    ax2.plot(res_ctrl.detector_y, res_ctrl.detector_intensity, "--", color="#666666", label=f"Uniform (centroid={res_ctrl.detector_centroid_y:.1f})")
    ax2.plot(res_lens.detector_y, res_lens.detector_intensity, color="#1f77b4", linewidth=2.0, label=f"Acoustic lens (centroid={res_lens.detector_centroid_y:.1f})")
    ax2.axvline(cy, color="cyan", linestyle="--", linewidth=0.9, label="Lens centre")
    ax2.set_xlabel("Detector coordinate y")
    ax2.set_ylabel("Time-averaged intensity <u^2>")
    ax2.set_title(f"Inward Deflection: {res_ctrl.detector_centroid_y - res_lens.detector_centroid_y:.1f} sites")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_rg_flow(out_path: Path) -> None:
    energies = np.logspace(math.log10(M_E_GEV), math.log10(E_PL_GEV), 200)
    gamma_req = required_anomalous_dimension(0.1, CRAB_CHERENKOV_1P4PEV.limit_value, 1.4e6, E_PL_GEV)

    qed_curve = [evolve_speed_split(0.1, float(e), E_PL_GEV, GAMMA_QED) for e in energies]
    req_curve = [evolve_speed_split(0.1, float(e), E_PL_GEV, gamma_req) for e in energies]
    strong_curve = [evolve_speed_split(0.1, float(e), E_PL_GEV, 2.0) for e in energies]

    fig, ax = plt.subplots(figsize=(7.5, 4.5), dpi=140)
    ax.loglog(energies, qed_curve, color="#d62728", linewidth=2.0, label=f"Weak QED (gamma={GAMMA_QED:.4f})")
    ax.loglog(energies, req_curve, color="#ff7f0e", linestyle="--", linewidth=1.8, label=f"Threshold strong UV (gamma={gamma_req:.3f})")
    ax.loglog(energies, strong_curve, color="#2ca02c", linewidth=2.0, label="Strong UV (gamma=2.0)")

    ax.axhline(LEP_SYNCHROTRON.limit_value, color="#444444", linestyle=":", label="LEP synchrotron bound (5e-15)")
    ax.axhline(CRAB_CHERENKOV_1P4PEV.limit_value, color="#1f77b4", linestyle="-.", label="Crab 1.4 PeV Cherenkov (6.66e-20)")
    ax.axvline(1.4e6, color="#1f77b4", alpha=0.3, linewidth=1.0)

    ax.set_xlabel("Energy scale mu (GeV)")
    ax.set_ylabel("Fractional speed mismatch |c_e - c_gamma| / c")
    ax.set_title("Chadha-Nielsen RG Velocity Unification from E_Pl (delta_UV = 0.1)")
    ax.set_ylim(1e-30, 1.0)
    ax.legend(fontsize=8, loc="lower right")
    ax.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_ppn_light_bending(out_path: Path) -> None:
    b = 25.0
    ray_nord = trace_weak_field_ray(-1.0, impact_param=b, r_g=1.0, x_span=500.0, n_steps=3000)
    ray_acou = trace_weak_field_ray(0.0, impact_param=b, r_g=1.0, x_span=500.0, n_steps=3000)
    ray_gr = trace_weak_field_ray(1.0, impact_param=b, r_g=1.0, x_span=500.0, n_steps=3000)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.3), dpi=140)
    ax1.plot(ray_nord.x, ray_nord.y, "--", color="#666666", label=f"Nordstrom (gamma=-1, solar {ppn_light_deflection_arcsec(-1.0):.2f}\")")
    ax1.plot(ray_acou.x, ray_acou.y, color="#ff7f0e", linewidth=2.0, label=f"Static acoustic (gamma=0, solar {ppn_light_deflection_arcsec(0.0):.2f}\")")
    ax1.plot(ray_gr.x, ray_gr.y, color="#1f77b4", linewidth=2.2, label=f"Einstein GR (gamma=1, solar {ppn_light_deflection_arcsec(1.0):.2f}\")")
    ax1.scatter([0.0], [0.0], color="#d62728", s=70, zorder=5, label="Central mass M")
    ax1.set_xlim(-220.0, 260.0)
    ax1.set_ylim(-25.0, 42.0)
    ax1.set_xlabel("x / r_g")
    ax1.set_ylabel("y / r_g")
    ax1.set_title("Weak-Field Ray Deflection (b = 25 r_g)")
    ax1.legend(fontsize=8, loc="lower left")
    ax1.grid(alpha=0.3)

    labels = ["Nordstrom\n(gamma=-1)", "Static acoustic\n(gamma=0)", "VLBI\nlimit", "Cassini\nlimit"]
    values = [2.0, 1.0, VLBI_SOLAR_DEFLECTION.limit_value, CASSINI_PPN_GAMMA.limit_value]
    colors = ["#666666", "#ff7f0e", "#2ca02c", "#1f77b4"]
    bars = ax2.bar(labels, values, color=colors, width=0.55)
    ax2.set_yscale("log")
    ax2.set_ylim(1e-6, 10.0)
    ax2.set_ylabel("|gamma_PPN - 1|")
    ax2.set_title("PPN Spatial-Curvature Deviation vs Empirical Limits")
    ax2.axhline(CASSINI_PPN_GAMMA.limit_value, color="#1f77b4", linestyle="--", linewidth=1.0)
    for bar, val in zip(bars, values):
        ax2.text(bar.get_x() + bar.get_width() / 2.0, val * 1.35, f"{val:.1e}", ha="center", va="bottom", fontsize=8)
    ax2.grid(True, which="both", axis="y", alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_sonic_horizon(out_path: Path) -> None:
    outside = simulate_1d_sonic_horizon(n_sites=220, steps=360, dt=0.12, x_h=110.0, width=12.0, pulse_x0=128.0, alpha=0.8)
    inside = simulate_1d_sonic_horizon(n_sites=220, steps=360, dt=0.12, x_h=110.0, width=12.0, pulse_x0=92.0, alpha=0.8)
    r = np.linspace(0.25, 12.0, 200)
    phi_y, phi_n = bec_yukawa_potential(r, healing_length=2.0, g_eff=1.0)

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.5, 4.1), dpi=140)
    extent = [float(outside.x[0]), float(outside.x[-1]), float(outside.t[0]), float(outside.t[-1])]

    ax1.imshow(outside.history, origin="lower", aspect="auto", extent=extent, cmap="magma")
    ax1.axvline(outside.x_h, color="cyan", linestyle="--", linewidth=1.2, label="Sonic horizon x_h")
    ax1.set_xlabel("x / a")
    ax1.set_ylabel("Time t")
    ax1.set_title("Outside Horizon (x0 > x_h): Escapes")
    ax1.legend(fontsize=8, loc="upper left")

    ax2.imshow(inside.history, origin="lower", aspect="auto", extent=extent, cmap="magma")
    ax2.axvline(inside.x_h, color="cyan", linestyle="--", linewidth=1.2, label="Sonic horizon x_h")
    ax2.set_xlabel("x / a")
    ax2.set_ylabel("Time t")
    ax2.set_title("Inside Horizon (x0 < x_h): Trapped")
    ax2.legend(fontsize=8, loc="upper right")

    ax3.semilogy(r / 2.0, np.abs(phi_n), "--", color="#1f77b4", linewidth=1.8, label="Newtonian / GR (1/r)")
    ax3.semilogy(r / 2.0, np.abs(phi_y), color="#d62728", linewidth=2.0, label="BEC backreaction (Yukawa)")
    ax3.set_xlabel("Distance r / healing length xi")
    ax3.set_ylabel("|Phi(r)| (arb. units)")
    ax3.set_title("BEC Yukawa Screening vs Long-Range Gravity")
    ax3.legend(fontsize=8)
    ax3.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_nielsen_ninomiya(out_path: Path) -> None:
    k = np.linspace(-math.pi, math.pi, 401)
    res = naive_dirac_dispersion(k, mass=0.0, spacing=1.0, wilson_r=1.0)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.2), dpi=140)
    ax1.plot(k, res.energy_plus, color="#1f77b4", linewidth=2.0, label="Naive Dirac +E(k)")
    ax1.plot(k, res.energy_minus, color="#1f77b4", linewidth=2.0, alpha=0.6, label="Naive Dirac -E(k)")
    ax1.scatter([-math.pi, 0.0, math.pi], [0.0, 0.0, 0.0], color="#d62728", s=45, zorder=5, label="Doubler poles (net=0)")
    ax1.set_xlabel("Dimensionless momentum k*a")
    ax1.set_ylabel("Energy E*a")
    ax1.set_title("1D Naive Lattice Dirac Spectrum (Nielsen-Ninomiya)")
    ax1.legend(fontsize=8)
    ax1.grid(alpha=0.3)

    ax2.plot(k, res.energy_plus, "--", color="#666666", label="Naive Dirac |E(k)|")
    ax2.plot(k, res.wilson_plus, color="#2ca02c", linewidth=2.0, label="Wilson fermion (r=1.0)")
    ax2.set_xlabel("Dimensionless momentum k*a")
    ax2.set_ylabel("Energy |E(k)|*a")
    ax2.set_title("Wilson Term Lifts Zone-Edge Doublers (Breaks Chiral)")
    ax2.legend(fontsize=8)
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_domain_wall_and_smg(out_path: Path) -> None:
    n5_values = [8, 12, 16, 20, 24, 28, 32, 36]
    splittings = [kaplan_domain_wall_spectrum(0.0, n_fifth=n, m0=0.8, wilson_r=1.0).zero_mode_splitting for n in n5_values]
    dw = kaplan_domain_wall_spectrum(0.0, n_fifth=28, m0=0.8, wilson_r=1.0)

    couplings = np.linspace(0.0, 2.2, 120)
    gaps = [smg_fidkowski_kitaev_gap(float(g), critical_g=1.0, n_flavors=8).gap for g in couplings]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.5, 4.1), dpi=140)
    ax1.semilogy(n5_values, splittings, "o-", color="#1f77b4", linewidth=2.0)
    ax1.set_xlabel("Fifth-dimension size N_5")
    ax1.set_ylabel("Zero-mode splitting |Delta E|")
    ax1.set_title("Kaplan Domain-Wall Exponential Decoupling")
    ax1.grid(True, which="both", alpha=0.25)

    sites = np.arange(len(dw.density_profile))
    ax2.bar(sites, dw.density_profile, color="#ff7f0e", width=0.8)
    ax2.set_xlabel("Extra-dimension site s")
    ax2.set_ylabel("Bound-state density |psi(s)|^2")
    ax2.set_title("Chiral Modes Localized on Wall & Anti-Wall")
    ax2.grid(axis="y", alpha=0.25)

    ax3.plot(couplings, gaps, color="#2ca02c", linewidth=2.2, label="SMG mirror gap Delta_SMG")
    ax3.axvline(1.0, color="#d62728", linestyle="--", linewidth=1.2, label="Critical coupling g_c = 1.0")
    ax3.set_xlabel("Interaction coupling g / g_c")
    ax3.set_ylabel("Mirror sector gap (UV units)")
    ax3.set_title("Symmetric Mass Generation (Delta S = 0)")
    ax3.legend(fontsize=8)
    ax3.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_sakharov_induced_gravity(out_path: Path) -> None:
    configs = [
        ("1 scalar\n(N=1)", SINGLE_SCALAR_CONTENT, True),
        ("SM\n(N=1)", SM_NO_NU_R_CONTENT, True),
        ("SM + 3 nu_R\n(N=4)", SM_WITH_3NU_R_CONTENT, True),
        ("SM no vec\n(N=49)", SM_NO_NU_R_CONTENT, False),
        ("SM+3nu_R no vec\n(N=52)", SM_WITH_3NU_R_CONTENT, False),
    ]
    labels = [c[0] for c in configs]
    hard_runs = [evaluate_sakharov_induced_gravity(c[1], cutoff_shape="hard", include_vectors=c[2]) for c in configs]
    smooth_runs = [evaluate_sakharov_induced_gravity(c[1], cutoff_shape="smooth", include_vectors=c[2]) for c in configs]

    cutoffs = [float(r.cutoff_over_planck or 0.0) for r in hard_runs]
    log_hard = [math.log10(float(r.rho_vac_abs_gev4 or 1.0) / RHO_VAC_OBS_GEV4) for r in hard_runs]
    log_smooth = [math.log10(float(r.rho_vac_abs_gev4 or 1.0) / RHO_VAC_OBS_GEV4) for r in smooth_runs]

    x = np.arange(len(configs), dtype=float)
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.3), dpi=140)

    bars = ax1.bar(x, cutoffs, color=["#666666", "#1f77b4", "#1f77b4", "#2ca02c", "#2ca02c"], width=0.55)
    ax1.axhline(1.0, color="#444444", linestyle="--", linewidth=1.0, label="Planck energy E_Pl")
    for bar, val in zip(bars, cutoffs):
        ax1.text(bar.get_x() + bar.get_width() / 2.0, val + 0.14, f"{val:.2f}", ha="center", va="bottom", fontsize=8)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels, fontsize=8)
    ax1.set_ylim(0.0, 7.2)
    ax1.set_ylabel("Fitted proper-time cutoff Lambda / E_Pl")
    ax1.set_title("H07-A Gate A1: Cutoff Required to Match Measured G")
    ax1.legend(fontsize=8, loc="upper right")
    ax1.grid(axis="y", alpha=0.3)

    w = 0.34
    ax2.bar(x - w / 2.0, log_hard, width=w, color="#ff7f0e", label="Hard cutoff (c = 1/2)")
    ax2.bar(x + w / 2.0, log_smooth, width=w, color="#d62728", label="Smooth exp(-1/sLambda^2) (c = 1)")
    ax2.set_xticks(x)
    ax2.set_xticklabels(labels, fontsize=8)
    ax2.set_ylim(118.0, 127.0)
    ax2.set_ylabel("log10(|rho_vac| / rho_obs)")
    ax2.set_title("H07-A Gate A3: Induced Vacuum-Energy Overshoot")
    ax2.legend(fontsize=8, loc="upper right")
    ax2.grid(axis="y", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_lattice_spin2_rpa(out_path: Path) -> None:
    lattice_size = 32
    mass = 0.5
    tuned = evaluate_lattice_spin2_run(lattice_size=lattice_size, mass=mass, coupling_mode="tuned")
    shared = evaluate_lattice_spin2_run(lattice_size=lattice_size, mass=mass, coupling_mode="shared")

    n_steps = list(range(0, lattice_size // 2 + 1))
    q_vals = [2.0 * math.pi * n / lattice_size for n in n_steps]

    hel_tracks: dict[str, list[tuple[float, float]]] = {"hel0": [], "hel2_t": [], "hel2_e": [], "hel1": []}
    cont_vals: list[float] = []
    min_eig_shared: list[float] = []
    min_eig_tuned: list[float] = []

    sg_shared = np.sqrt(np.full(5, shared.g_t))
    sg_tuned = np.sqrt(np.array([tuned.g_e, tuned.g_e, tuned.g_t, tuned.g_t, tuned.g_t]))

    for n, qx in zip(n_steps, q_vals):
        modes, _, w_cont = solve_collective_modes(lattice_size, mass, tuned.g_e, tuned.g_t, (n, 0, 0))
        cont_vals.append(w_cont)
        h2 = sorted([m.omega for m in modes if m.dominant_helicity == 2])
        h1 = [m.omega for m in modes if m.dominant_helicity == 1]
        h0 = [m.omega for m in modes if m.dominant_helicity == 0]
        if n == 0:
            for key in hel_tracks:
                hel_tracks[key].append((0.0, 0.0))
        else:
            if h0:
                hel_tracks["hel0"].append((qx, h0[0]))
            if len(h2) >= 1:
                hel_tracks["hel2_t"].append((qx, h2[0]))
            if len(h2) >= 2:
                hel_tracks["hel2_e"].append((qx, h2[1]))
            if h1:
                hel_tracks["hel1"].append((qx, h1[0]))

        pi_q, _ = free_response_matrix(lattice_size, mass, (n, 0, 0), omega=0.0)
        m_sh = np.eye(5) - sg_shared[:, None] * pi_q * sg_shared[None, :]
        m_tu = np.eye(5) - sg_tuned[:, None] * pi_q * sg_tuned[None, :]
        min_eig_shared.append(float(np.linalg.eigvalsh(m_sh)[0]))
        min_eig_tuned.append(float(np.linalg.eigvalsh(m_tu)[0]))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.8, 4.3), dpi=140)
    ax1.plot(q_vals, cont_vals, "--", color="#666666", linewidth=1.4, label="Two-particle continuum")
    for key, label, color, style in (
        ("hel2_t", "Helicity +-2 (T_2, v=0.73)", "#1f77b4", "-"),
        ("hel2_e", "Helicity +-2 (E, v=0.79)", "#2ca02c", "-"),
        ("hel1", "Helicity +-1 (T_2, 2x extra)", "#ff7f0e", "-."),
        ("hel0", "Helicity 0 (E, turns tachyonic)", "#d62728", ":"),
    ):
        pts = hel_tracks[key]
        if pts:
            ax1.plot([p[0] for p in pts], [p[1] for p in pts], style, color=color, linewidth=2.0, label=label)
    ax1.set_xlabel("Wavevector q_x along [100] (1/a)")
    ax1.set_ylabel("Collective mode frequency omega*a")
    ax1.set_title("H07-B Run 2: [100] Collective Branches (L=32, ma=0.5)")
    ax1.legend(fontsize=7.5, loc="lower right")
    ax1.grid(alpha=0.3)

    ax2.axhline(0.0, color="#444444", linestyle="--", linewidth=1.0)
    ax2.plot(q_vals, min_eig_shared, "o-", color="#1f77b4", markersize=3.5, linewidth=1.8, label="Run 1 shared g = g_T^c")
    ax2.plot(q_vals, min_eig_tuned, "s-", color="#d62728", markersize=3.5, linewidth=1.8, label="Run 2 tuned (g_E^c, g_T^c)")
    ax2.set_xlabel("Wavevector q_x along [100] to zone face pi/a")
    ax2.set_ylabel("min eig of [I - g Pi(0, q)]")
    ax2.set_title("H07-B Gate B5: Zone-Boundary Tachyon Instability")
    ax2.legend(fontsize=8, loc="lower left")
    ax2.grid(alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_rank2_gauge_geometry(out_path: Path) -> None:
    """H08 diagnostic figure following ADR 0002: exact invariant reductions + BZ spectral companion panel."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.2), dpi=140)

    # Panel 1: Exact null-manifold phase diagram (u_E/u_T vs j_E/j_T).
    r_vals = np.linspace(0.5, 4.0, 200)
    ax1.plot(r_vals, r_vals, color="#1f77b4", linewidth=2.0, label="M1 isotropic (u = r)")
    ax1.plot(r_vals, 1.0 / r_vals, color="#d62728", linestyle="--", linewidth=2.0, label="M2 isotropic (u = 1/r)")
    ax1.scatter([1.0], [1.0], color="#2ca02c", s=70, zorder=5, label="Exact SO(3) (1, 1)")
    ax1.scatter([2.0], [1.0], color="#111827", marker="x", s=75, linewidths=2.0, zorder=6, label="Generic cubic (2, 1)")
    ax1.set_xlim(0.5, 4.0)
    ax1.set_ylim(0.0, 4.0)
    ax1.set_xlabel("Magnetic stiffness ratio j_E / j_T")
    ax1.set_ylabel("Electric coupling ratio u_E / u_T")
    ax1.set_title("H08 Null Manifolds (Zero Birefringence)")
    ax1.legend(fontsize=7.5, loc="upper left")
    ax1.grid(alpha=0.3)

    # Panel 2: Polar pinch-point angular signatures in k_z = 0 (exact invariants).
    theta = np.linspace(0.0, 2.0 * math.pi, 360)
    ax2.remove()
    ax2 = fig.add_subplot(1, 3, 2, projection="polar")
    kr = 0.45
    s_m0 = [pinch_point_structure_factor("M0", kr * math.cos(t), kr * math.sin(t)) for t in theta]
    s_m1 = [pinch_point_structure_factor("M1", kr * math.cos(t), kr * math.sin(t)) for t in theta]
    s_m2 = [pinch_point_structure_factor("M2", kr * math.cos(t), kr * math.sin(t), channel="xyxy") for t in theta]
    ax2.plot(theta, s_m0, color="#666666", linestyle=":", linewidth=1.8, label="M0 spin-1 (2-fold)")
    ax2.plot(theta, s_m1, color="#1f77b4", linewidth=2.0, label="M1 scalar R2 (4-fold)")
    ax2.plot(theta, s_m2, color="#ff7f0e", linestyle="--", linewidth=1.8, label="M2 vector xyxy")
    ax2.set_title("Pinch-Point Angular Multipoles (k_z = 0)", pad=12, fontsize=10)
    ax2.set_ylim(0.0, 1.08)
    ax2.set_yticks([0.5, 1.0])
    ax2.legend(fontsize=7, loc="upper right", bbox_to_anchor=(1.22, 1.12))

    # Panel 3: Companion spectral band panel along Gamma - X - M - R - Gamma (M2, r=2, u=1).
    pts = [
        ("G", np.array([0.0, 0.0, 0.0])),
        ("X", np.array([math.pi, 0.0, 0.0])),
        ("M", np.array([math.pi, math.pi, 0.0])),
        ("R", np.array([math.pi, math.pi, math.pi])),
        ("G", np.array([0.0, 0.0, 0.0])),
    ]
    n_seg = 24
    s_axis: list[float] = []
    w_lo: list[float] = []
    w_hi: list[float] = []
    ticks = [0.0]
    for seg in range(len(pts) - 1):
        k_start, k_end = pts[seg][1], pts[seg + 1][1]
        for j in range(n_seg):
            t = j / float(n_seg)
            kv = (1.0 - t) * k_start + t * k_end
            freqs, _, _, _ = _mode_spectrum_at_k("M2", kv, u_ratio=1.0, j_ratio=2.0)
            s_axis.append(seg + t)
            w_lo.append(float(freqs[0]))
            w_hi.append(float(freqs[-1]))
        ticks.append(float(seg + 1))
    s_axis.append(float(len(pts) - 1))
    freqs_end, _, _, _ = _mode_spectrum_at_k("M2", pts[-1][1], u_ratio=1.0, j_ratio=2.0)
    w_lo.append(float(freqs_end[0]))
    w_hi.append(float(freqs_end[-1]))

    ax3.plot(s_axis, w_lo, color="#1f77b4", linewidth=2.0, label="Lower branch (h_x / T_2g)")
    ax3.plot(s_axis, w_hi, color="#d62728", linestyle="--", linewidth=2.0, label="Upper branch (h_+ / E_g)")
    for t in ticks:
        ax3.axvline(t, color="#888888", linestyle=":", linewidth=0.8)
    ax3.set_xticks(ticks)
    ax3.set_xticklabels([p[0] for p in pts])
    ax3.set_ylabel("Mode frequency omega (a = 1)")
    ax3.set_title("M2 Irreducible-BZ Bands (r = 2, u = 1)")
    ax3.legend(fontsize=7.5, loc="upper left")
    ax3.grid(axis="y", alpha=0.3)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_h09_matter_coupling_wep(out_path: Path) -> None:
    """H09 diagnostic figure following ADR 0002: exact static potentials + finite-size residual + WEP cap."""
    sizes = [16, 24, 32, 48]
    gr_res = [compute_lattice_static_potential("GR", L) for L in sizes]
    m1_res = [compute_lattice_static_potential("M1", L) for L in sizes]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(13.8, 4.2), dpi=140)

    # Panel 1: Normalized static potential scaling (exact invariants).
    gr48, m1_48 = gr_res[-1], m1_res[-1]
    ax1.plot(gr48.r_values, gr48.potential_values / gr48.potential_values[0], "o-", color="#1f77b4", label="GR / Newton (~ 1/r)")
    ax1.plot(m1_48.r_values, m1_48.potential_values / m1_48.potential_values[0], "s-", color="#d62728", label="M1 scalar R2 (~ +r confining)")
    ax1.axhline(0.0, color="#666666", linestyle="--", linewidth=1.2, label="M2 vector R2 (T_00 = 0)")
    ax1.set_xlabel("Separation r / a (L = 48)")
    ax1.set_ylabel("Normalized |V(r) - V_ref|")
    ax1.set_title("H09 Static Rest-Mass Potential Scaling")
    ax1.legend(fontsize=7.5, loc="upper left")
    ax1.grid(alpha=0.3)

    # Panel 2: Companion spatial residual panel vs r/a at L = 48 (exposing UV core vs IR image crossover).
    gr_r_err = np.abs(gr48.potential_values / gr48.analytic_values - 1.0)
    m1_r_err = np.abs(m1_48.potential_values / m1_48.analytic_values - 1.0)
    ax2.semilogy(gr48.r_values, gr_r_err, "o-", color="#1f77b4", linewidth=2.0, label="GR |V_lat/V_cont - 1| (UV core + IR box)")
    ax2.semilogy(m1_48.r_values, m1_r_err, "s-", color="#d62728", linewidth=2.0, label="M1 |V_lat/(r/8pi) - 1| (periodic image)")
    ax2.set_xlabel("Separation r / a (L = 48)")
    ax2.set_ylabel("Fractional residual")
    ax2.set_title("Spatial Residual Profile (UV Core vs IR Box)")
    ax2.legend(fontsize=7.2)
    ax2.grid(True, which="both", alpha=0.25)

    # Panel 3: MICROSCOPE WEP constraint on bare neutron/proton coupling mismatch delta_g.
    dgs = np.logspace(-16, -1, 200)
    etas = [microscope_eotvos_eta(float(d)) for d in dgs]
    max_dg = required_coupling_universality()
    ax3.loglog(dgs, etas, color="#2ca02c", linewidth=2.0, label="|eta(Ti, Pt)| ~ 0.0598 |delta_g|")
    ax3.axhline(7.0e-15, color="#d62728", linestyle="--", linewidth=1.4, label="MICROSCOPE 2-sigma (7.0e-15)")
    ax3.axvline(max_dg, color="#1f77b4", linestyle=":", linewidth=1.4, label=f"Allowed |delta_g| <= {max_dg:.2e}")
    ax3.scatter([0.1], [microscope_eotvos_eta(0.1)], color="#d62728", s=55, zorder=5, label="Bare UV split = 0.1")
    ax3.set_xlabel("Neutron/proton coupling mismatch |delta_g|")
    ax3.set_ylabel("Eotvos parameter |eta(Ti, Pt)|")
    ax3.set_title("H09 WEP Universality Threshold")
    ax3.legend(fontsize=7.0, loc="upper left")
    ax3.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_h10_noncubic_icosahedral(out_path: Path) -> None:
    """H10 diagnostic figure following ADR 0002: Mollweide sky maps + harmonic residual + random N^(-1/2) decay."""
    geoms = ["SC", "FCC", "BCC", "tetrahedral", "hexagonal", "icosahedral"]
    res_map = {g: evaluate_geometry_birefringence(g, n_dirs=600) for g in geoms}  # type: ignore[arg-type]
    scaling = evaluate_random_bond_scaling(bond_counts=(12, 32, 128, 512, 2048), n_trials=32, n_dirs=128, seed=42)

    fig = plt.figure(figsize=(14.0, 7.6), dpi=140)
    gs = fig.add_gridspec(2, 6, height_ratios=[1.1, 1.0], hspace=0.38, wspace=0.55)

    # Top row: three exact Mollweide sky maps of |c_+ - c_x| / c_bar over S^2.
    sky_specs = [
        (gs[0, 0:2], res_map["FCC"], "rank4", "FCC (O_h, rank-4) max = 0.34"),
        (gs[0, 2:4], res_map["hexagonal"], "rank4", "Hexagonal (D_6h, rank-4) max = 1.99"),
        (gs[0, 4:6], res_map["icosahedral"], "rank6", "Icosahedral (I_h, rank-6 / l=6) max = 1.83"),
    ]
    for slot, res, mode, title in sky_specs:
        ax = fig.add_subplot(slot, projection="mollweide")
        dirs = res.directions
        lon = np.arctan2(dirs[:, 1], dirs[:, 0])
        lat = np.arcsin(np.clip(dirs[:, 2], -1.0, 1.0))
        vals = res.biref_rank4_map if mode == "rank4" else res.biref_rank6_map
        sc = ax.scatter(lon, lat, c=vals, s=14, cmap="inferno", vmin=0.0, vmax=max(0.35, float(np.max(vals))))
        ax.set_title(title, fontsize=9.5, pad=8)
        ax.set_xticklabels([])
        ax.set_yticklabels([])
        ax.grid(alpha=0.25)
        fig.colorbar(sc, ax=ax, orientation="horizontal", fraction=0.06, pad=0.06)

    # Bottom left: companion isotropic residual panel comparing rank-4 (l=4) vs rank-6 (l=6).
    ax_res = fig.add_subplot(gs[1, 0:3])
    x = np.arange(len(geoms), dtype=float)
    r4 = [max(1e-16, res_map[g].rank4_iso_residual) for g in geoms]
    r6 = [max(1e-16, res_map[g].rank6_iso_residual) for g in geoms]
    w = 0.36
    ax_res.bar(x - w / 2.0, r4, width=w, color="#1f77b4", label="Rank-4 (l=4) isotropic residual")
    ax_res.bar(x + w / 2.0, r6, width=w, color="#d62728", label="Rank-6 (l=6) isotropic residual")
    ax_res.set_yscale("log")
    ax_res.set_ylim(1e-17, 1.0)
    ax_res.set_xticks(x)
    ax_res.set_xticklabels(["SC", "FCC", "BCC", "Tet", "Hex", "Ico (I_h)"])
    ax_res.set_ylabel("Frobenius residual from SO(3)")
    ax_res.set_title("H10 Companion Residual Spectrum (l = 4 Vanishes Only for I_h)")
    ax_res.legend(fontsize=8, loc="lower left")
    ax_res.grid(True, which="both", axis="y", alpha=0.25)

    # Bottom right: random-bond ensemble decay vs N_bonds.
    ax_rnd = fig.add_subplot(gs[1, 3:6])
    ns = np.asarray(scaling.bond_counts, dtype=float)
    mu = np.asarray(scaling.mean_max_biref, dtype=float)
    sd = np.asarray(scaling.std_max_biref, dtype=float)
    ax_rnd.errorbar(ns, mu, yerr=sd, fmt="o-", color="#2ca02c", linewidth=2.0, capsize=3, label="Random bonds (mean ± 1σ)")
    ref = mu[0] * np.sqrt(ns[0] / ns)
    ax_rnd.loglog(ns, ref, "--", color="#666666", label=f"N^(-1/2) ref (fit slope = {scaling.log_log_slope:.2f})")
    ax_rnd.set_xscale("log")
    ax_rnd.set_yscale("log")
    ax_rnd.set_xlabel("Number of random bonds N_bonds")
    ax_rnd.set_ylabel("Max |c_+ - c_x| / c_bar over S^2")
    ax_rnd.set_title("Disordered Bond Shells: Statistical Averaging Only")
    ax_rnd.legend(fontsize=8)
    ax_rnd.grid(True, which="both", alpha=0.25)

    fig.savefig(out_path, bbox_inches="tight")
    plt.close(fig)


def _plot_h11_nonlinear_deser_ppn(out_path: Path) -> None:
    """H11 diagnostic figure following ADR 0002: exact (gamma, beta) invariant plane + Deser residual scaling."""
    deser = evaluate_deser_closure(kappa_values=(1e-3, 3e-3, 1e-2, 3e-2))

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.4), dpi=140)

    # Panel 1: Exact invariant (gamma_PPN, beta_PPN) plane with iso-precession lines.
    g_grid = np.linspace(-1.3, 1.35, 200)
    for factor, label, ls in (
        (0.0, "0 (no precession)", ":"),
        (2.0 / 3.0, "2/3 GR", "-."),
        (1.0, "1 GR (42.98\"/cy)", "--"),
        (4.0 / 3.0, "4/3 GR", ":"),
    ):
        b_line = 2.0 + 2.0 * g_grid - 3.0 * factor
        ax1.plot(g_grid, b_line, linestyle=ls, color="#999999", linewidth=1.1, label=label)

    # Cassini & MESSENGER tight crosshairs around GR (1, 1).
    ax1.axvline(1.0, color="#1f77b4", alpha=0.28, linewidth=2.5, label="Cassini |gamma-1| <= 2.3e-5")
    ax1.axhline(1.0, color="#2ca02c", alpha=0.28, linewidth=2.5, label="MESSENGER |beta-1| <= 1.05e-4")

    pts = [
        ("Einstein GR\n(42.98\"/cy)", 1.0, 1.0, "#1f77b4", (-82, -16)),
        ("Linearized FP\n(57.31\"/cy)", 1.0, 0.0, "#d62728", (-94, -18)),
        ("Static acoustic\n(28.65\"/cy)", 0.0, 0.0, "#ff7f0e", (-32, 12)),
        ("Nordstrom\n(-7.16\"/cy)", -1.0, 0.5, "#666666", (8, -10)),
    ]
    for label, gam, bet, color, offset in pts:
        ax1.scatter([gam], [bet], color=color, s=70, zorder=6, edgecolors="white", linewidths=0.8)
        ax1.annotate(
            label,
            xy=(gam, bet),
            xytext=offset,
            textcoords="offset points",
            fontsize=7.6,
            color=color,
            fontweight="bold",
        )
    ax1.set_xlim(-1.3, 1.35)
    ax1.set_ylim(-0.35, 1.35)
    ax1.set_xlabel("PPN spatial curvature gamma_PPN")
    ax1.set_ylabel("PPN nonlinearity beta_PPN")
    ax1.set_title("H11 Exact Invariant (gamma_PPN, beta_PPN) Plane")
    ax1.legend(fontsize=6.8, loc="upper left", ncol=1)
    ax1.grid(alpha=0.25)

    # Panel 2: Companion Deser (1970) gauge-variation residual vs coupling kappa.
    kaps = np.asarray(deser.kappa_values, dtype=float)
    ab_res = np.asarray(deser.abelian_residuals, dtype=float)
    na_res = np.maximum(np.asarray(deser.nonabelian_residuals, dtype=float), 1e-18)
    ax2.loglog(kaps, ab_res, "o-", color="#d62728", linewidth=2.0, markersize=6, label=f"Abelian d_0 h (slope = {deser.abelian_violation_slope:.2f})")
    ref = ab_res[0] * (kaps / kaps[0])
    ax2.loglog(kaps, ref, "--", color="#666666", linewidth=1.2, label="Exact O(kappa^1) scaling")
    ax2.loglog(kaps, na_res, "s-", color="#2ca02c", linewidth=2.0, markersize=6, label="Non-abelian d_0 h + kappa L_xi h")
    ax2.axhline(1e-12, color="#444444", linestyle=":", linewidth=1.0, label="Closure gate (1e-12)")
    ax2.set_xlabel("Self-coupling strength kappa (g = eta + kappa h)")
    ax2.set_ylabel("max |delta G - kappa L_xi G| / kappa")
    ax2.set_title("Deser (1970) Off-Shell Gauge-Closure Residual")
    ax2.set_ylim(1e-19, 1e-2)
    ax2.legend(fontsize=7.4, loc="center right")
    ax2.grid(True, which="both", alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_h12_gu_wen_n_type(out_path: Path) -> None:
    """H12 diagnostic figure following ADR 0002: quadratic spectrum + L=1 ED + Hilbert-space wall."""
    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.5, 4.3), dpi=140)

    # Panel 1: Exact quadratic omega^2 / q_comp^2 along [111] & [100] near (pi, pi, pi).
    qc = np.linspace(0.01, 0.70, 120)
    iso_hi = np.zeros_like(qc)
    aniso_hi = np.zeros_like(qc)
    aniso_lo = np.zeros_like(qc)
    aniso_100_lo = np.zeros_like(qc)
    aniso_100_hi = np.zeros_like(qc)
    for idx, val in enumerate(qc):
        w_iso = np.sort(quadratic_n_type_w2(math.pi + val, math.pi + val, math.pi + val, j_ratio=1.0).real)
        w_ani = np.sort(quadratic_n_type_w2(math.pi + val, math.pi + val, math.pi + val, j_ratio=2.0).real)
        w_100 = np.sort(quadratic_n_type_w2(math.pi + val, math.pi, math.pi, j_ratio=2.0).real)
        iso_hi[idx] = w_iso[-1] / (val * val)
        aniso_hi[idx] = w_ani[-1] / (val * val)
        aniso_lo[idx] = w_ani[0] / (val * val)
        aniso_100_lo[idx] = w_100[-2] / (val * val)
        aniso_100_hi[idx] = w_100[-1] / (val * val)

    ax1.axhline(0.0, color="#444444", linewidth=0.9)
    ax1.plot(qc, iso_hi, color="#1f77b4", linewidth=2.0, label="Iso j_T=j_E ([111], 2 deg.)")
    ax1.plot(qc, aniso_hi, "--", color="#2ca02c", linewidth=1.8, label="j_T=2 j_E ([111], 2 deg.)")
    ax1.plot(qc, aniso_100_lo, ":", color="#ff7f0e", linewidth=1.8, label="j_T=2 j_E ([100] E_g, c=1.00)")
    ax1.plot(qc, aniso_100_hi, "-.", color="#9467bd", linewidth=1.8, label="j_T=2 j_E ([100] T_2g, c=1.41)")
    ax1.plot(qc, aniso_lo, color="#d62728", linewidth=2.2, label="j_T=2 j_E ([111] tachyon)")
    ax1.fill_between(qc, aniso_lo, 0.0, where=aniso_lo < 0.0, color="#d62728", alpha=0.18)
    ax1.set_xlabel("Offset q_comp from (pi, pi, pi)")
    ax1.set_ylabel("omega^2 / q_comp^2")
    ax1.set_title("H12 Quadratic Branches (j_T != j_E Splits & Destabilises)")
    ax1.set_ylim(-1.55, 5.6)
    ax1.legend(fontsize=6.5, loc="lower right")
    ax1.grid(alpha=0.25)

    # Panel 2: Compactified L = 1 ED low-lying excitation spectrum (E - E_0).
    ed2 = exact_diag_l1_n_type(2)
    ed3 = exact_diag_l1_n_type(3)
    e2 = np.asarray(ed2.low_eigenvalues, dtype=float) - ed2.e0
    e3 = np.asarray(ed3.low_eigenvalues, dtype=float) - ed3.e0
    idx_lvl = np.arange(len(e2))
    ax2.plot(idx_lvl, e2, "o-", color="#7f7f7f", linewidth=1.8, label=f"n_G=2 (dim=64, gap={ed2.gap:.2f}, |[H_U,H_J]|=0)")
    ax2.plot(idx_lvl, e3, "s-", color="#d62728", linewidth=2.0, label=f"n_G=3 (dim=729, gap={ed3.gap:.2f}, |[H_U,H_J]|={ed3.hu_hj_commutator:.0f})")
    ax2.set_xlabel("Low-lying eigenstate index")
    ax2.set_ylabel("Excitation energy E_n - E_0")
    ax2.set_title("L = 1 Compactified ED (Algebra Only, Not k-Dispersion)")
    ax2.legend(fontsize=6.8, loc="lower right")
    ax2.grid(alpha=0.25)

    # Panel 3: Hilbert-space memory wall n_G^(6 L^3) vs cluster size L.
    ls = np.array([1, 2, 3, 4], dtype=int)
    for n_g, color in ((2, "#1f77b4"), (3, "#ff7f0e"), (4, "#d62728")):
        logs = [hilbert_space_report(n_g=n_g, lattice_size=int(l_sz)).log10_dim for l_sz in ls]
        ax3.plot(ls, logs, "o-", color=color, linewidth=2.0, label=f"n_G = {n_g} (6 L^3 qudits)")
    ax3.axhline(9.0, color="#2ca02c", linestyle=":", linewidth=1.2, label="~16 GB laptop RAM (10^9 states)")
    ax3.axhline(14.0, color="#444444", linestyle="--", linewidth=1.2, label="~1 PB supercomputer (10^14 states)")
    ax3.set_yscale("linear")
    ax3.set_xticks(ls)
    ax3.set_ylim(0.0, 260.0)
    ax3.set_xlabel("Cubic lattice linear size L")
    ax3.set_ylabel("log10 dim(H) = 6 L^3 log10(n_G)")
    ax3.set_title("H12 Exact-Diagonalisation Memory Wall")
    ax3.legend(fontsize=7.0, loc="upper left")
    ax3.grid(alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path)
    plt.close(fig)


def _plot_h13_wall4_joint_scorecard(out_path: Path) -> None:
    """H13 Wall 4 joint diagnostic figure following ADR 0002: exact candidate x wall matrix + burden panel."""
    scorecards = evaluate_wall4_scorecard(run_all_scores())
    n_cand = len(scorecards)

    status_to_code = {name: i for i, name in enumerate(STATUS_ORDER)}
    # Ordered worst-first: pass-reference, pass-derived, pass-assumed, open, fail-assumed, fail-derived.
    palette = [
        "#1f77b4",  # pass-reference (blue)
        "#2ca02c",  # pass-derived (green)
        "#f2c14e",  # pass-assumed (amber)
        "#94a3b8",  # open (slate)
        "#fb923c",  # fail-assumed (orange)
        "#dc2626",  # fail-derived (red)
    ]
    short_text = {
        "pass-reference": "ref",
        "pass-derived": "pass",
        "pass-assumed": "assm",
        "open": "open",
        "fail-assumed": "fail*",
        "fail-derived": "FAIL",
    }
    cmap = matplotlib.colors.ListedColormap(palette)

    grid = np.zeros((n_cand, 4), dtype=int)
    for i, sc in enumerate(scorecards):
        grid[i, 0] = status_to_code[sc.walls["wall1"].status]
        grid[i, 1] = status_to_code[sc.walls["wall2"].status]
        grid[i, 2] = status_to_code[sc.walls["wall3"].status]
        grid[i, 3] = status_to_code[sc.overall_status]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 6.2), dpi=140, gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Panel 1: Exact invariant candidate x wall verdict matrix (no laundering).
    ax1.imshow(grid, cmap=cmap, vmin=-0.5, vmax=len(STATUS_ORDER) - 0.5, aspect="auto")
    y_labels = [sc.short_label for sc in scorecards]
    ax1.set_yticks(np.arange(n_cand))
    ax1.set_yticklabels(y_labels, fontsize=8.4)
    ax1.set_xticks([0, 1, 2, 3])
    ax1.set_xticklabels(["Wall 1\n(LIV / RG)", "Wall 2\n(Spin-2 / GR)", "Wall 3\n(Chiral / EW)", "Joint\nVerdict"], fontsize=8.8)
    ax1.axvline(2.5, color="white", linewidth=2.4)
    for r in range(n_cand):
        sc = scorecards[r]
        for c, wk in enumerate(("wall1", "wall2", "wall3", "joint")):
            st = sc.overall_status if wk == "joint" else sc.walls[wk].status
            mlog = sc.worst_margin_log10 if wk == "joint" else sc.walls[wk].worst_margin_log10
            label = short_text[st]
            if st == "fail-derived" and mlog is not None:
                label = f"FAIL\n10^{mlog:.0f}x" if mlog >= 2.0 else f"FAIL\n10^{mlog:.1f}x"
            text_color = "#111827" if st in ("pass-assumed", "open") else "white"
            ax1.text(c, r, label, ha="center", va="center", fontsize=7.0, fontweight="bold", color=text_color)
    ax1.set_xticks(np.arange(-0.5, 4, 1), minor=True)
    ax1.set_yticks(np.arange(-0.5, n_cand, 1), minor=True)
    ax1.grid(which="minor", color="white", linewidth=1.2)
    ax1.tick_params(which="minor", bottom=False, left=False)
    ax1.set_title("H13 Wall 4 Joint Scorecard (No-Laundering Lattice)", fontsize=10.5)

    # Panel 2: Companion assumption / open-gate / failure burden panel (ADR 0002).
    y = np.arange(n_cand)
    p_ref = np.array([sc.n_pass_reference for sc in scorecards], dtype=float)
    p_der = np.array([sc.n_pass_derived for sc in scorecards], dtype=float)
    p_ass = np.array([sc.n_pass_assumed for sc in scorecards], dtype=float)
    n_opn = np.array([sc.n_open for sc in scorecards], dtype=float)
    f_ass = np.array([sc.n_fail_assumed for sc in scorecards], dtype=float)
    f_der = np.array([sc.n_fail_derived for sc in scorecards], dtype=float)

    left = np.zeros(n_cand, dtype=float)
    for arr, col, lab in (
        (p_ref, "#1f77b4", "pass-reference"),
        (p_der, "#2ca02c", "pass-derived"),
        (p_ass, "#f2c14e", "pass-assumed"),
        (n_opn, "#94a3b8", "open"),
        (f_ass, "#fb923c", "fail-assumed"),
        (f_der, "#dc2626", "fail-derived"),
    ):
        ax2.barh(y, arr, left=left, color=col, height=0.68, label=lab, edgecolor="white", linewidth=0.5)
        left += arr

    ax2.set_yticks(y)
    ax2.set_yticklabels(["" for _ in scorecards])
    ax2.invert_yaxis()
    ax2.set_xlabel("Check count across Walls 1, 2, and 3")
    ax2.set_title("Companion Check Breakdown (Assumed vs Derived vs Open)", fontsize=10.5)
    ax2.grid(axis="x", alpha=0.25)

    handles, labels = ax2.get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc="lower center",
        ncol=6,
        fontsize=8.2,
        frameon=True,
        bbox_to_anchor=(0.55, 0.01),
    )
    fig.tight_layout(rect=(0.0, 0.06, 1.0, 1.0))
    fig.savefig(out_path)
    plt.close(fig)


def run_simulations(out_dir: Path) -> list[Path]:
    """Generate all sixteen simulation plots into out_dir."""
    out_dir.mkdir(parents=True, exist_ok=True)
    outputs = [
        out_dir / "01-lattice-dispersion.png",
        out_dir / "02-double-slit-fringes.png",
        out_dir / "03-acoustic-metric-bending.png",
        out_dir / "04-chadha-nielsen-rg-flow.png",
        out_dir / "05-ppn-light-bending-comparison.png",
        out_dir / "06-sonic-horizon-trapping.png",
        out_dir / "07-nielsen-ninomiya-doublers.png",
        out_dir / "08-domain-wall-and-smg.png",
        out_dir / "09-sakharov-induced-gravity.png",
        out_dir / "10-lattice-spin2-rpa.png",
        out_dir / "11-rank2-gauge-geometry.png",
        out_dir / "12-h09-matter-coupling-wep.png",
        out_dir / "13-h10-noncubic-icosahedral.png",
        out_dir / "14-h11-nonlinear-deser-ppn.png",
        out_dir / "15-h12-gu-wen-n-type.png",
        out_dir / "16-h13-wall4-joint-scorecard.png",
    ]
    _plot_lattice_dispersion(outputs[0])
    _plot_double_slit(outputs[1])
    _plot_acoustic_lens(outputs[2])
    _plot_rg_flow(outputs[3])
    _plot_ppn_light_bending(outputs[4])
    _plot_sonic_horizon(outputs[5])
    _plot_nielsen_ninomiya(outputs[6])
    _plot_domain_wall_and_smg(outputs[7])
    _plot_sakharov_induced_gravity(outputs[8])
    _plot_lattice_spin2_rpa(outputs[9])
    _plot_rank2_gauge_geometry(outputs[10])
    _plot_h09_matter_coupling_wep(outputs[11])
    _plot_h10_noncubic_icosahedral(outputs[12])
    _plot_h11_nonlinear_deser_ppn(outputs[13])
    _plot_h12_gu_wen_n_type(outputs[14])
    _plot_h13_wall4_joint_scorecard(outputs[15])
    return outputs
