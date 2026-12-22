"""Command-line entry point for scoring hypotheses and rendering lattice/RG plots."""

from __future__ import annotations

import argparse
import math
from pathlib import Path
from typing import Sequence

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from workbench.bounds import (
    CASSINI_PPN_GAMMA,
    CHIRAL_GAUGE_ANOMALY_U1Y3,
    CRAB_CHERENKOV_1P4PEV,
    E_PL_GEV,
    EW_OBLIQUE_S,
    GRB_LIV_N1,
    GRB_LIV_N1_CONSERVATIVE,
    GRB_LIV_N2,
    GW170817_SPEED,
    GW_TENSOR_POLARIZATIONS,
    LEP_SYNCHROTRON,
    M_E_GEV,
    NET_CHIRAL_INDEX,
    VLBI_SOLAR_DEFLECTION,
    Z_POLE_N_NU,
    CheckResult,
    evaluate_lower_bound,
    evaluate_upper_bound,
)
from workbench.fermions import (
    MIRROR_DOUBLETS_PER_GENERATION,
    check_u1y_cubic_anomaly,
    evaluate_yukawa_mirror_oblique_s,
    domain_wall_chiral_index,
    kaplan_domain_wall_spectrum,
    naive_dirac_dispersion,
    smg_fidkowski_kitaev_gap,
)
from workbench.gravity import (
    bec_yukawa_potential,
    ppn_light_deflection_arcsec,
    simulate_1d_sonic_horizon,
    trace_weak_field_ray,
)
from workbench.lattice import (
    analytic_dispersion,
    simulate_1d_wavepacket,
    simulate_2d_acoustic_lens,
    simulate_2d_double_slit,
)
from workbench.rg_flow import (
    GAMMA_QED,
    evolve_speed_split,
    required_anomalous_dimension,
)


def run_all_scores() -> list[CheckResult]:
    """Evaluate the H01-H06 models against their experimental and consistency bounds."""
    results: list[CheckResult] = []

    # H01-symmetric-planck: inversion-symmetric lattice at a = l_Pl kills linear n=1 LIV
    # and omega^2 = k^2 (1 - (k*a)^2 / 12) gives E_QG,2 = sqrt(12) * E_Pl in the LHAASO convention
    # E^2 = p^2 c^2 [1 - (E / E_QG,2)^2].
    e_qg2_planck = math.sqrt(12.0) * E_PL_GEV
    results.append(evaluate_lower_bound("H01-symmetric-planck", GRB_LIV_N1, math.inf, basis="derived"))
    results.append(evaluate_lower_bound("H01-symmetric-planck", GRB_LIV_N1_CONSERVATIVE, math.inf, basis="derived"))
    results.append(evaluate_lower_bound("H01-symmetric-planck", GRB_LIV_N2, e_qg2_planck, basis="derived"))

    # H01-asymmetric-gut: parity-broken lattice at a = 1 / (1e16 GeV) produces linear n=1 LIV.
    results.append(
        evaluate_lower_bound(
            "H01-asymmetric-gut",
            GRB_LIV_N1,
            1.0e16,
            basis="assumed",
            basis_note="the linear dispersion scale is set equal to the chosen 1e16 GeV cutoff",
        )
    )
    results.append(
        evaluate_lower_bound(
            "H01-asymmetric-gut",
            GRB_LIV_N1_CONSERVATIVE,
            1.0e16,
            basis="assumed",
            basis_note="the linear dispersion scale is set equal to the chosen 1e16 GeV cutoff",
        )
    )

    # H02-weak-qed-rg: bare UV velocity split delta_UV = 0.1 run under weak one-loop QED.
    delta_lep_qed = evolve_speed_split(0.1, mu_ir=100.0, lambda_uv=E_PL_GEV, gamma=GAMMA_QED)
    delta_crab_qed = evolve_speed_split(0.1, mu_ir=1.4e6, lambda_uv=E_PL_GEV, gamma=GAMMA_QED)
    results.append(evaluate_upper_bound("H02-weak-qed-rg", LEP_SYNCHROTRON, delta_lep_qed, basis="derived"))
    results.append(evaluate_upper_bound("H02-weak-qed-rg", CRAB_CHERENKOV_1P4PEV, delta_crab_qed, basis="derived"))

    # H02-strong-uv-rg: same UV split delta_UV = 0.1 run with strong UV anomalous dimension gamma = 1.5.
    delta_lep_strong = evolve_speed_split(0.1, mu_ir=100.0, lambda_uv=E_PL_GEV, gamma=1.5)
    delta_crab_strong = evolve_speed_split(0.1, mu_ir=1.4e6, lambda_uv=E_PL_GEV, gamma=1.5)
    results.append(
        evaluate_upper_bound(
            "H02-strong-uv-rg",
            LEP_SYNCHROTRON,
            delta_lep_strong,
            basis="assumed",
            basis_note="gamma = 1.5 is chosen above the required threshold; no fixed point is calculated",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H02-strong-uv-rg",
            CRAB_CHERENKOV_1P4PEV,
            delta_crab_strong,
            basis="assumed",
            basis_note="gamma = 1.5 is chosen above the required threshold; no fixed point is calculated",
        )
    )

    # H03: PPN spatial-curvature parameter |gamma_PPN - 1| vs Cassini and VLBI solar deflection.
    results.append(evaluate_upper_bound("H03-static-acoustic", CASSINI_PPN_GAMMA, abs(0.0 - 1.0), basis="derived"))
    results.append(evaluate_upper_bound("H03-static-acoustic", VLBI_SOLAR_DEFLECTION, abs(0.0 - 1.0), basis="derived"))
    results.append(evaluate_upper_bound("H03-nordstrom-scalar", CASSINI_PPN_GAMMA, abs(-1.0 - 1.0), basis="derived"))
    results.append(evaluate_upper_bound("H03-nordstrom-scalar", VLBI_SOLAR_DEFLECTION, abs(-1.0 - 1.0), basis="derived"))
    results.append(evaluate_upper_bound("H03-einstein-gr", CASSINI_PPN_GAMMA, abs(1.0 - 1.0), basis="reference"))
    results.append(evaluate_upper_bound("H03-einstein-gr", VLBI_SOLAR_DEFLECTION, abs(1.0 - 1.0), basis="reference"))

    # H04: Fluid/BEC scalar backreaction vs spin-2 tensor polarizations and GW170817 speed.
    results.append(evaluate_lower_bound("H04-scalar-bec-backreaction", GW_TENSOR_POLARIZATIONS, 0.0, basis="derived"))
    results.append(evaluate_upper_bound("H04-scalar-bec-backreaction", GW170817_SPEED, None))
    results.append(evaluate_lower_bound("H04-spin2-gr", GW_TENSOR_POLARIZATIONS, 2.0, basis="reference"))
    results.append(evaluate_upper_bound("H04-spin2-gr", GW170817_SPEED, 0.0, basis="reference"))

    # H05: Nielsen-Ninomiya lattice doubling vs Kaplan domain-wall chiral boundary mode.
    sm_gen = [(6, 1.0 / 6.0), (3, -2.0 / 3.0), (3, 1.0 / 3.0), (2, -0.5), (1, 1.0)]
    sm_anomaly = check_u1y_cubic_anomaly(sm_gen)
    naive = naive_dirac_dispersion(np.linspace(-math.pi, math.pi, 101))
    dw = domain_wall_chiral_index(m_first=-0.8, m_second=0.8, n_fifth=24, wilson_r=1.0)
    results.append(evaluate_lower_bound("H05-naive-lattice", NET_CHIRAL_INDEX, float(naive.net_chirality), basis="derived"))
    results.append(evaluate_upper_bound("H05-naive-lattice", CHIRAL_GAUGE_ANOMALY_U1Y3, sm_anomaly, basis="derived"))
    results.append(
        evaluate_lower_bound(
            "H05-domain-wall",
            NET_CHIRAL_INDEX,
            float(abs(dw.boundary_index)),
            basis="derived",
            basis_note="calculated for a 2+1D bulk with a 1+1D wall, free fermions; Kaplan's 4+1D case is not calculated",
        )
    )
    results.append(evaluate_upper_bound("H05-domain-wall", CHIRAL_GAUGE_ANOMALY_U1Y3, sm_anomaly, basis="derived"))

    # H06: Electroweak Yukawa mirror fermions vs Symmetric Mass Generation (SMG).
    s_mirror = evaluate_yukawa_mirror_oblique_s(n_doublets=3 * MIRROR_DOUBLETS_PER_GENERATION)
    smg = smg_fidkowski_kitaev_gap(coupling_g=1.8, critical_g=1.0, n_flavors=8)
    results.append(evaluate_upper_bound("H06-yukawa-mirror", EW_OBLIQUE_S, s_mirror, basis="derived"))
    results.append(
        evaluate_upper_bound(
            "H06-yukawa-mirror",
            Z_POLE_N_NU,
            3.0,
            basis="assumed",
            basis_note="one light mirror neutrino is assumed for each of three mirror generations",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H06-smg-gap",
            EW_OBLIQUE_S,
            smg.delta_oblique_s,
            basis="assumed",
            basis_note="zero is set by hand; the threshold model does not calculate Delta S",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H06-smg-gap",
            Z_POLE_N_NU,
            smg.delta_n_nu,
            basis="assumed",
            basis_note="zero is set by hand; the threshold model does not calculate Delta N_nu",
        )
    )
    results.append(
        evaluate_lower_bound(
            "H06-smg-gap",
            NET_CHIRAL_INDEX,
            1.0,
            basis="assumed",
            basis_note="the index of 1 is set by hand",
        )
    )

    return results


def format_matrix_markdown(results: Sequence[CheckResult]) -> str:
    """Format CheckResult rows as a deterministic Markdown falsification matrix."""
    gamma_req = required_anomalous_dimension(
        delta_uv=0.1,
        target_bound=CRAB_CHERENKOV_1P4PEV.limit_value,
        mu_ir=1.4e6,
        lambda_uv=E_PL_GEV,
    )
    lines = [
        "---",
        "project: murmuration",
        "status: generated",
        "---",
        "",
        "# Wall 1, Wall 2, and Wall 3 Falsification Matrix",
        "",
        "Generated automatically by `python -m workbench score --write-matrix`. Do not edit by hand.",
        "",
        "**Basis** says where each value comes from. `derived`: follows from the model's stated equations and inputs, by "
        "code or a textbook analytic result. `assumed`: set by hand, or fixed by an input chosen rather than calculated, "
        "so a pass shows what the model would need, not that it achieves it. `reference`: general relativity, included "
        "as a control.",
        "",
        "| Model | Bound | Predicted | Limit | Status | Basis | Summary |",
        "| --- | --- | --- | --- | --- | --- | --- |",
    ]
    for r in results:
        pred_str = "open" if r.predicted is None else ("inf" if math.isinf(r.predicted) else f"{r.predicted:.3e}")
        lines.append(
            f"| `{r.model_id}` | `{r.bound_id}` | `{pred_str}` | `{r.limit:.3e}` | {r.status} | "
            f"{r.basis or 'n/a'} | {r.summary} |"
        )
    lines.extend(["", "Assumed values:", ""])
    lines.extend(f"- `{r.model_id}` / `{r.bound_id}`: {r.basis_note}." for r in results if r.basis == "assumed")
    lines.extend(["", "Limits on derived values:", ""])
    lines.extend(
        f"- `{r.model_id}` / `{r.bound_id}`: {r.basis_note}." for r in results if r.basis == "derived" and r.basis_note
    )
    lines.extend(
        [
            "",
            f"Minimum anomalous dimension to suppress $\\delta_{{\\text{{UV}}}} = 0.1$ below "
            f"`CRAB_CHERENKOV_1P4PEV` ($6.66 \\times 10^{{-20}}$) from $E_{{\\text{{Pl}}}}$ to "
            f"$1.4\\text{{ PeV}}$: $\\gamma \\ge {gamma_req:.4f}$ "
            f"(compared against weak one-loop QED $\\gamma_{{\\text{{QED}}}} = {GAMMA_QED:.5f}$).",
            "",
            f"Solar-limb light deflection: general relativity ($\\gamma_{{\\text{{PPN}}}} = 1$) gives "
            f"${ppn_light_deflection_arcsec(1.0):.4f}\\text{{ arcsec}}$, a static acoustic metric "
            f"($\\gamma_{{\\text{{PPN}}}} = 0$) gives ${ppn_light_deflection_arcsec(0.0):.4f}\\text{{ arcsec}}$, "
            f"and conformal Nordström gravity ($\\gamma_{{\\text{{PPN}}}} = -1$) gives "
            f"${ppn_light_deflection_arcsec(-1.0):.4f}\\text{{ arcsec}}$.",
            "",
            f"Wall 3 mirror-fermion decoupling: three Yukawa mirror generations (12 doublets) give $\\Delta S = "
            f"{evaluate_yukawa_mirror_oblique_s(12):.4f}$ (versus `EW_OBLIQUE_S` $\\le {EW_OBLIQUE_S.limit_value:.2f}$); "
            f"one generation alone gives ${evaluate_yukawa_mirror_oblique_s(MIRROR_DOUBLETS_PER_GENERATION):.4f}$ "
            f"and also fails. The SMG threshold model opens a mirror gap at $g = 1.8\\,g_c$ and assumes "
            f"$\\Delta S = 0$.",
            "",
        ]
    )
    return "\n".join(lines)


def _plot_lattice_dispersion(out_path: Path) -> None:
    k = np.linspace(0.0, math.pi, 300)
    omega, v_phase, v_group = analytic_dispersion(k, c_s=1.0, a=1.0)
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


def run_simulations(out_dir: Path) -> list[Path]:
    """Generate all eight simulation plots into out_dir."""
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
    ]
    _plot_lattice_dispersion(outputs[0])
    _plot_double_slit(outputs[1])
    _plot_acoustic_lens(outputs[2])
    _plot_rg_flow(outputs[3])
    _plot_ppn_light_bending(outputs[4])
    _plot_sonic_horizon(outputs[5])
    _plot_nielsen_ninomiya(outputs[6])
    _plot_domain_wall_and_smg(outputs[7])
    return outputs


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(prog="workbench", description="Murmuration falsification workbench")
    sub = parser.add_subparsers(dest="command", required=True)

    p_score = sub.add_parser("score", help="Score the H01-H06 models against their bounds")
    p_score.add_argument("--write-matrix", action="store_true", help="Write research/falsification-matrix.md")
    p_score.add_argument(
        "--matrix-path",
        default="research/falsification-matrix.md",
        help="Output path for the generated markdown falsification matrix",
    )

    p_sim = sub.add_parser("simulate", help="Generate all eight simulation plots")
    p_sim.add_argument("--out-dir", default="outputs", help="Directory for generated PNG figures")
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.command == "score":
        results = run_all_scores()
        md = format_matrix_markdown(results)
        print(md)
        if args.write_matrix:
            out_path = Path(args.matrix_path)
            out_path.parent.mkdir(parents=True, exist_ok=True)
            out_path.write_text(md, encoding="utf-8")
        return 0

    if args.command == "simulate":
        paths = run_simulations(Path(args.out_dir))
        for p in paths:
            print(f"Wrote {p}")
        return 0

    return 2
