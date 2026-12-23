"""Hypothesis scoring and deterministic Markdown falsification-matrix formatting."""

from __future__ import annotations

import math
from typing import Sequence

import numpy as np

from workbench.bounds import (
    ABELIAN_SELF_COUPLING_CLOSURE,
    CASSINI_PPN_GAMMA,
    CHIRAL_GAUGE_ANOMALY_U1Y3,
    CRAB_CHERENKOV_1P4PEV,
    E_PL_GEV,
    EW_OBLIQUE_S,
    GRB_LIV_N1,
    GRB_LIV_N1_CONSERVATIVE,
    GRB_LIV_N2,
    GW170817_SPEED,
    GW_DISPERSION_INDEX,
    GW_EXTRA_POLARIZATIONS,
    GW_LINEAR_BIREFRINGENCE,
    GW_TENSOR_POLARIZATIONS,
    INDUCED_G_SIGN,
    LEP_SYNCHROTRON,
    MESSENGER_PPN_BETA,
    NET_CHIRAL_INDEX,
    NEWTONIAN_POTENTIAL_INDEX,
    STRONG_FIELD_MERGER,
    VACUUM_ENERGY,
    VLBI_SOLAR_DEFLECTION,
    WEP_MICROSCOPE_ETA,
    Z_POLE_N_NU,
    CheckResult,
    evaluate_lower_bound,
    evaluate_upper_bound,
)
from workbench.domain_wall_4d import (
    domain_wall_4d_chiral_index,
    evaluate_weyl_cone_dispersion_4d,
)
from workbench.fermions import (
    MIRROR_DOUBLETS_PER_GENERATION,
    check_u1y_cubic_anomaly,
    evaluate_yukawa_mirror_oblique_s,
    naive_dirac_dispersion,
    smg_fidkowski_kitaev_gap,
)
from workbench.gravity import (
    SM_NO_NU_R_CONTENT,
    evaluate_sakharov_induced_gravity,
    ppn_light_deflection_arcsec,
    run_h07_part_a_sweep,
)
from workbench.gu_wen_n_type import (
    build_n_type_operators,
    evaluate_n_type_near_pi,
    exact_diag_l1_n_type,
    hilbert_space_report,
    scan_n_type_bz,
)
from workbench.lattice_spin2 import evaluate_lattice_spin2_run
from workbench.matter_coupling import (
    evaluate_h09_matter_coupling,
    required_coupling_universality,
)
from workbench.noncubic_gauge import (
    count_spin2_quadratic_invariants,
    evaluate_geometry_birefringence,
    evaluate_random_bond_scaling,
)
from workbench.nonlinear_deser import (
    evaluate_deser_closure,
    mercury_perihelion_precession_arcsec_per_century,
)
from workbench.rank2_gauge import (
    evaluate_rank2_gauge_model,
    evaluate_spin1_photon_control,
)
from workbench.rg_flow import (
    GAMMA_QED,
    evolve_speed_split,
    required_anomalous_dimension,
)
from workbench.smg_fk import evaluate_fk_0d
from workbench.wall4_scorecard import (
    evaluate_wall4_scorecard,
    format_wall4_markdown,
)


def run_all_scores() -> list[CheckResult]:
    """Evaluate the H01-H13 models against their experimental and consistency bounds."""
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
    h02_strong_note = (
        "gamma = 1.5 is assumed; exponents of this size occur in some strongly coupled CFTs "
        "(planar N=4 SYM at lambda >= 29 with SU(4)_R preserved), but no theory containing the electron "
        "and photon is known to produce it (see research/notes-h02-uv-gamma.md)"
    )
    results.append(
        evaluate_upper_bound(
            "H02-strong-uv-rg",
            LEP_SYNCHROTRON,
            delta_lep_strong,
            basis="assumed",
            basis_note=h02_strong_note,
        )
    )
    results.append(
        evaluate_upper_bound(
            "H02-strong-uv-rg",
            CRAB_CHERENKOV_1P4PEV,
            delta_crab_strong,
            basis="assumed",
            basis_note=h02_strong_note,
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

    # H05: Nielsen-Ninomiya lattice doubling vs Kaplan 4+1D domain-wall 3+1D Weyl boundary mode.
    sm_gen = [(6, 1.0 / 6.0), (3, -2.0 / 3.0), (3, 1.0 / 3.0), (2, -0.5), (1, 1.0)]
    sm_anomaly = check_u1y_cubic_anomaly(sm_gen)
    naive = naive_dirac_dispersion(np.linspace(-math.pi, math.pi, 101))
    dw4 = domain_wall_4d_chiral_index(m_first=-0.8, m_second=0.8, n_fifth=24, wilson_r=1.0)
    results.append(evaluate_lower_bound("H05-naive-lattice", NET_CHIRAL_INDEX, float(naive.net_chirality), basis="derived"))
    results.append(evaluate_upper_bound("H05-naive-lattice", CHIRAL_GAUGE_ANOMALY_U1Y3, sm_anomaly, basis="derived"))
    results.append(
        evaluate_lower_bound(
            "H05-domain-wall",
            NET_CHIRAL_INDEX,
            float(abs(dw4.boundary_index)),
            basis="derived",
            basis_note=(
                "calculated for a 4+1D bulk with a 3+1D Weyl wall (matching 2nd Chern difference = +1 across all 8 "
                "3D TRIM), free fermions without dynamical gauge fields"
            ),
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
            basis_note=(
                "zero is set by hand; 1+1D Fidkowski-Kitaev ED (workbench/smg_fk.py) demonstrates bilinear-free "
                "gapping in 1+1D but does not calculate 3+1D Delta S"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H06-smg-gap",
            Z_POLE_N_NU,
            smg.delta_n_nu,
            basis="assumed",
            basis_note="zero is set by hand; 1+1D Fidkowski-Kitaev ED does not calculate 3+1D Delta N_nu",
        )
    )
    results.append(
        evaluate_lower_bound(
            "H06-smg-gap",
            NET_CHIRAL_INDEX,
            1.0,
            basis="assumed",
            basis_note="the 3+1D index of 1 is set by hand; exact 8-Majorana gapping is verified only in 1+1D",
        )
    )

    # H07 Part A: Sakharov one-loop induced gravity on an assumed background metric.
    h07_sweep = run_h07_part_a_sweep()
    sm_induced = evaluate_sakharov_induced_gravity(SM_NO_NU_R_CONTENT, cutoff_shape="hard", include_vectors=True)
    min_g_sign = float(min(r.inv_g_sign for r in h07_sweep))
    results.append(
        evaluate_lower_bound(
            "H07-induced-gravity",
            INDUCED_G_SIGN,
            min_g_sign,
            basis="derived",
            basis_note=(
                "positive across all tested minimal-coupling field contents, though minimal SM passes by "
                "near-cancellation (N = 4 + 45 - 48 = 1) and non-minimal scalar couplings can flip the sign"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H07-induced-gravity",
            VACUUM_ENERGY,
            sm_induced.rho_vac_abs_gev4,
            basis="derived",
            basis_note=(
                "evaluated for minimal SM with hard proper-time cutoff; across all tested field contents and cutoff "
                "shapes |rho_vac| spans 1.70e+75 to 6.20e+78 GeV^4, with EW and QCD condensates omitted"
            ),
        )
    )
    results.append(
        evaluate_lower_bound(
            "H07-induced-gravity",
            GW_TENSOR_POLARIZATIONS,
            float(sm_induced.tensor_polarizations),
            basis="assumed",
            basis_note="the Lorentzian background metric is an input; one-loop matter induces 1/G, not the spin-2 field",
        )
    )

    # H07 Part B: Large-N_f spin-2 collective modes on a 3D cubic scalar lattice with no background metric.
    spin2_shared = evaluate_lattice_spin2_run(lattice_size=32, mass=0.5, coupling_mode="shared")
    spin2_tuned = evaluate_lattice_spin2_run(lattice_size=32, mass=0.5, coupling_mode="tuned")
    results.append(
        evaluate_lower_bound(
            "H07-lattice-spin2-shared",
            GW_TENSOR_POLARIZATIONS,
            float(spin2_shared.tensor_mode_count_100),
            basis="derived",
            basis_note=(
                f"at g = g_T^c = {spin2_shared.g_t_critical:.2f} (ma = 0.5, L = 32, converged at L = 48), T_2 goes "
                f"gapless before E (g_E^c = {spin2_shared.g_e_critical:.2f}), giving only one helicity-2 mode along "
                f"[100]; fails +-1% protection (B2) and uniform-vacuum stability "
                f"(B5 min eig {spin2_shared.min_static_eigenvalue:.2f} at q = (0, 0, pi))"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H07-lattice-spin2-shared",
            GW_EXTRA_POLARIZATIONS,
            float(spin2_shared.extra_mode_count_100),
            basis="derived",
            basis_note=(
                "idealised theoretical zero bound (LIGO/Virgo disfavours pure non-tensor signals rather than excluding "
                "every mixture); T_2 criticality brings two gapless helicity-+-1 vector modes along [100]"
            ),
        )
    )
    results.append(evaluate_upper_bound("H07-lattice-spin2-shared", GW170817_SPEED, None))

    results.append(
        evaluate_lower_bound(
            "H07-lattice-spin2-tuned",
            GW_TENSOR_POLARIZATIONS,
            float(spin2_tuned.tensor_mode_count_100),
            basis="assumed",
            basis_note=(
                f"two separate couplings (g_E = {spin2_tuned.g_e_critical:.2f}, g_T = {spin2_tuned.g_t_critical:.2f}) "
                f"are tuned by hand to criticality (failing B2 +-1% protection), splitting [100] tensor speeds "
                f"({spin2_tuned.tensor_speeds_100[0]:.3f} vs {spin2_tuned.tensor_speeds_100[1]:.3f}), while the uniform "
                f"vacuum is already unstable at q = (0, 0, pi) (B5 min eig {spin2_tuned.min_static_eigenvalue:.2f})"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H07-lattice-spin2-tuned",
            GW_EXTRA_POLARIZATIONS,
            float(spin2_tuned.extra_mode_count_100),
            basis="derived",
            basis_note=(
                "idealised theoretical zero bound (not a strict mixed-signal experimental exclusion); tuning both E "
                "and T_2 brings one helicity-0 scalar and two helicity-+-1 vector modes along [100]"
            ),
        )
    )
    results.append(evaluate_upper_bound("H07-lattice-spin2-tuned", GW170817_SPEED, None))

    # H08: Rank-2 symmetric-tensor U(1) gauge theories vs spin-1 photon control and Gu-Wen L-type benchmark.
    m0 = evaluate_spin1_photon_control(lattice_size=16)
    m1 = evaluate_rank2_gauge_model("M1", lattice_size=32, u_ratio=1.0, j_ratio=2.0)
    m2 = evaluate_rank2_gauge_model("M2", lattice_size=32, u_ratio=1.0, j_ratio=2.0)
    m2_iso = evaluate_rank2_gauge_model("M2", lattice_size=32, u_ratio=1.0, j_ratio=1.0)

    results.append(
        evaluate_upper_bound(
            "H08-spin1-photon-control",
            GW_LINEAR_BIREFRINGENCE,
            m0.fractional_birefringence_100,
            basis="reference",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H08-spin1-photon-control",
            GW_DISPERSION_INDEX,
            abs(m0.dispersion_exponent_100 - 1.0),
            basis="reference",
        )
    )

    results.append(
        evaluate_lower_bound(
            "H08-rank2-scalar-cubic",
            GW_TENSOR_POLARIZATIONS,
            float(m1.tensor_mode_count_100),
            basis="derived",
            basis_note="traceless scalar-charge rank-2 U(1) at u_E/u_T = 1, j_E/j_T = 2 (symmetrized curl B_(ij))",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H08-rank2-scalar-cubic",
            GW_EXTRA_POLARIZATIONS,
            float(m1.extra_mode_count_100),
            basis="derived",
            basis_note="idealised zero bound; single scalar-charge Gauss law leaves two helicity-+-1 vector modes",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H08-rank2-scalar-cubic",
            GW_LINEAR_BIREFRINGENCE,
            m1.fractional_birefringence_100,
            basis="derived",
            basis_note=(
                "order-unity benchmark (cf. Haegel et al. 2023 dimension-5 circular bounds); first curl swaps "
                "E_g <-> T_2g so c_+/c_x = sqrt(u_E j_T / u_T j_E)"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H08-rank2-scalar-cubic",
            GW_DISPERSION_INDEX,
            abs(m1.dispersion_exponents["[100]"] - 1.0),
            basis="derived",
        )
    )

    results.append(
        evaluate_lower_bound(
            "H08-rank2-vector-cubic",
            GW_TENSOR_POLARIZATIONS,
            float(m2.tensor_mode_count_100),
            basis="derived",
            basis_note="traceless vector-charge rank-2 U(1) (Xu 2006 core) at u_E/u_T = 1, j_E/j_T = 2",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H08-rank2-vector-cubic",
            GW_EXTRA_POLARIZATIONS,
            float(m2.extra_mode_count_100),
            basis="derived",
            basis_note="idealised zero bound; vector-charge Gauss law d_i E_ij = 0 plus Tr(E) = 0 kills helicities 0, +-1",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H08-rank2-vector-cubic",
            GW_LINEAR_BIREFRINGENCE,
            m2.fractional_birefringence_100,
            basis="derived",
            basis_note=(
                "double curl preserves E_g and T_2g separately (h_+ in E_g, h_x in T_2g along [001]), giving "
                "omega_+/omega_x = sqrt(u_E j_E / u_T j_T)"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H08-rank2-vector-cubic",
            GW_DISPERSION_INDEX,
            abs(m2.dispersion_exponents["[100]"] - 1.0),
            basis="derived",
            basis_note="quadratic soft-graviton dispersion omega ~ k^2 replaces the leading linear term excluded by GWTC-3",
        )
    )

    results.append(
        evaluate_upper_bound(
            "H08-rank2-vector-isotropic",
            GW_LINEAR_BIREFRINGENCE,
            m2_iso.fractional_birefringence_100,
            basis="assumed",
            basis_note="u_E = u_T and j_E = j_T are set by hand; cubic O_h symmetry does not force E_g = T_2g",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H08-rank2-vector-isotropic",
            GW_DISPERSION_INDEX,
            abs(m2_iso.dispersion_exponents["[100]"] - 1.0),
            basis="derived",
            basis_note="even with exact isotropy assumed, quadratic vector-charge dynamics still yields omega ~ k^2",
        )
    )

    results.append(
        evaluate_upper_bound(
            "H08-gu-wen-l-type",
            GW_DISPERSION_INDEX,
            abs(3.0 - 1.0),
            basis="derived",
            basis_note="analytic dispersion omega ~ |k|^3 from Gu & Wen (2012, arXiv:0907.1203) L-type qubit model",
        )
    )

    # H09: Matter coupling, static rest-mass potentials, GW170817 speed universality, and MICROSCOPE WEP.
    h09_m1 = evaluate_h09_matter_coupling("M1", lattice_size=32, bare_speed_split=0.1, bare_coupling_split=0.1)
    h09_m2 = evaluate_h09_matter_coupling("M2", lattice_size=32, bare_speed_split=0.1, bare_coupling_split=0.1)
    h09_uni = evaluate_h09_matter_coupling("M2", lattice_size=32, bare_speed_split=0.0, bare_coupling_split=0.0)
    h09_gr = evaluate_h09_matter_coupling("GR", lattice_size=32, bare_speed_split=0.0, bare_coupling_split=0.0)

    results.append(
        evaluate_upper_bound(
            "H09-rank2-scalar-matter",
            NEWTONIAN_POTENTIAL_INDEX,
            abs((h09_m1.potential.exponent_p or 0.0) + 1.0),
            basis="derived",
            basis_note=(
                f"raw periodic-box slope p = {h09_m1.potential.exponent_p:+.2f} (image-subtracted continuum slope "
                f"A -> 1/(8*pi), linearly confining -G_4(r) = const + r/(8*pi) rather than -1/(4*pi*r))"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H09-rank2-scalar-matter",
            GW170817_SPEED,
            h09_m1.speed_split_ir,
            basis="derived",
            basis_note=(
                "benchmark bare UV split 0.1 (chosen input, not derived from M1) evolved to m_e under photon-only "
                "QED self-energy gamma = 2*alpha/(3*pi)"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H09-rank2-scalar-matter",
            WEP_MICROSCOPE_ETA,
            h09_m1.eotvos_eta,
            basis="derived",
            basis_note=(
                "pure Ti/Pt neutron-fraction difference (0.0598) times benchmark bare coupling split 0.1 "
                "(chosen input; derived threshold is |delta_g| <= 1.17e-13)"
            ),
        )
    )
    results.append(evaluate_upper_bound("H09-rank2-scalar-matter", CASSINI_PPN_GAMMA, None))

    results.append(evaluate_upper_bound("H09-rank2-vector-matter", NEWTONIAN_POTENTIAL_INDEX, None))
    results.append(
        evaluate_upper_bound(
            "H09-rank2-vector-matter",
            GW170817_SPEED,
            h09_m2.speed_split_ir,
            basis="derived",
            basis_note=(
                "benchmark bare UV split 0.1 evolved to m_e under photon-only QED gamma = 2*alpha/(3*pi); "
                "vector-charge Gauss law d_i E_ij = T_0j has zero monopole coupling to static rest mass T_00"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H09-rank2-vector-matter",
            WEP_MICROSCOPE_ETA,
            h09_m2.eotvos_eta,
            basis="derived",
            basis_note=(
                "pure Ti/Pt neutron-fraction difference (0.0598) times benchmark bare coupling split 0.1 "
                "(chosen input; derived threshold is |delta_g| <= 1.17e-13)"
            ),
        )
    )
    results.append(evaluate_upper_bound("H09-rank2-vector-matter", CASSINI_PPN_GAMMA, None))

    results.append(
        evaluate_upper_bound(
            "H09-rank2-universal-assumed",
            GW170817_SPEED,
            h09_uni.speed_split_ir,
            basis="assumed",
            basis_note="exact speed universality c_GW = c_gamma is set by hand at the UV cutoff",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H09-rank2-universal-assumed",
            WEP_MICROSCOPE_ETA,
            h09_uni.eotvos_eta,
            basis="assumed",
            basis_note="exact coupling universality delta_g = 0 is set by hand (no protecting equivalence principle)",
        )
    )

    results.append(
        evaluate_upper_bound(
            "H09-linearized-gr-control",
            NEWTONIAN_POTENTIAL_INDEX,
            abs((h09_gr.potential.exponent_p or 0.0) + 1.0),
            basis="reference",
        )
    )
    results.append(
        evaluate_upper_bound("H09-linearized-gr-control", GW170817_SPEED, h09_gr.speed_split_ir, basis="reference")
    )
    results.append(
        evaluate_upper_bound("H09-linearized-gr-control", WEP_MICROSCOPE_ETA, h09_gr.eotvos_eta, basis="reference")
    )
    results.append(
        evaluate_upper_bound(
            "H09-linearized-gr-control", CASSINI_PPN_GAMMA, h09_gr.gamma_ppn_deviation, basis="reference"
        )
    )

    # H10: Non-cubic, icosahedral (I_h), and disordered rank-2 bond-tensor birefringence over S^2.
    h10_fcc = evaluate_geometry_birefringence("FCC", n_dirs=256)
    h10_hex = evaluate_geometry_birefringence("hexagonal", n_dirs=256)
    h10_ico = evaluate_geometry_birefringence("icosahedral", n_dirs=256)

    results.append(
        evaluate_upper_bound(
            "H10-fcc-rank4",
            GW_LINEAR_BIREFRINGENCE,
            h10_fcc.max_biref_rank4,
            basis="derived",
            basis_note="cubic FCC still has point group O_h (2 spin-2 stiffnesses, l=4 invariant); fails over S^2",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H10-hexagonal-rank4",
            GW_LINEAR_BIREFRINGENCE,
            h10_hex.max_biref_rank4,
            basis="derived",
            basis_note="hexagonal D_6h has 3 independent spin-2 stiffnesses; strongly birefringent over S^2",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H10-icosahedral-rank4",
            GW_LINEAR_BIREFRINGENCE,
            h10_ico.max_biref_rank4,
            basis="derived",
            basis_note=(
                "exact I_h symmetry (1 irreducible 5D spin-2 stiffness, zero l=4 invariant) forces the 4-index local "
                "stiffness tensor E_ij E_kl / B_ij B_kl isotropic across S^2 (requires isotropic curl; does NOT "
                "protect 6-index k_m k_n h_ij h_kl gradient operators; cannot exist as a periodic 3D crystal)"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H10-icosahedral-rank6",
            GW_LINEAR_BIREFRINGENCE,
            h10_ico.max_biref_rank6,
            basis="derived",
            basis_note=(
                "6-index k_m k_n h_ij h_kl gradient operators contain l=6 in Sym^2(l=2) x Sym^2(l=1), giving O(1) "
                "leading birefringence even under exact I_h symmetry (e.g. (b.k)^2 (b_i b_j h_ij)^2 gives 1.87)"
            ),
        )
    )

    # H11: Nonlinear self-interaction, Deser (1970) gauge closure, and MESSENGER PPN beta.
    deser = evaluate_deser_closure()
    results.append(
        evaluate_upper_bound(
            "H11-linearized-fp",
            MESSENGER_PPN_BETA,
            abs(0.0 - 1.0),
            basis="derived",
            basis_note=(
                f"linearized spin-2 Fierz-Pauli omits the h^2 self-coupling (beta_PPN = 0, Mercury precession "
                f"{mercury_perihelion_precession_arcsec_per_century(1.0, 0.0):.2f} arcsec/century vs GR 42.98)"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H11-linearized-fp",
            ABELIAN_SELF_COUPLING_CLOSURE,
            deser.self_stress_divergence,
            basis="derived",
            basis_note=(
                f"off-shell self-stress divergence d^mu G^(2)_{{mu nu}}[h] = {deser.self_stress_divergence:.3f} "
                f"(|h| ~ 0.35, |k| ~ 0.5; on-shell TT-wave control gives {deser.on_shell_tt_self_stress_divergence:.2e}, "
                f"so the decisive obstruction is off-shell abelian variation failing as O(kappa), "
                f"slope {deser.abelian_violation_slope:.2f})"
            ),
        )
    )
    results.append(evaluate_upper_bound("H11-linearized-fp", STRONG_FIELD_MERGER, None))
    results.append(
        evaluate_upper_bound(
            "H11-static-acoustic",
            MESSENGER_PPN_BETA,
            abs(0.0 - 1.0),
            basis="derived",
            basis_note=(
                f"static acoustic metric with g_00 = -c(r)^2 = -(1 - 2U) gives gamma_PPN = 0, beta_PPN = 0 "
                f"(Mercury {mercury_perihelion_precession_arcsec_per_century(0.0, 0.0):.2f} arcsec/century; "
                f"linear c(r) = 1 - U instead gives beta_PPN = 0.5, "
                f"{mercury_perihelion_precession_arcsec_per_century(0.0, 0.5):.2f} arcsec/century)"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H11-nordstrom-scalar",
            MESSENGER_PPN_BETA,
            abs(0.5 - 1.0),
            basis="derived",
            basis_note=(
                f"conformal Nordstrom scalar gravity gives gamma_PPN = -1, beta_PPN = 0.5 (retrograde Mercury "
                f"precession {mercury_perihelion_precession_arcsec_per_century(-1.0, 0.5):.2f} arcsec/century)"
            ),
        )
    )
    results.append(
        evaluate_upper_bound(
            "H11-einstein-gr-control",
            MESSENGER_PPN_BETA,
            abs(1.0 - 1.0),
            basis="reference",
        )
    )
    results.append(
        evaluate_upper_bound(
            "H11-einstein-gr-control",
            ABELIAN_SELF_COUPLING_CLOSURE,
            deser.full_covariant_bianchi_residual,
            basis="reference",
        )
    )

    # H12: Gu-Wen (2012, arXiv:0907.1203) strongly-interacting N-type model.
    # Full model stays honestly open (L >= 2 ED exceeds 4.5 PB; quadratic expansion is uncontrolled).
    h12_aniso = evaluate_n_type_near_pi(q=0.02, j_ratio=2.0, u1=1.0, u2=1.0)
    h12_bz_aniso = scan_n_type_bz(n_grid=16, j_ratio=2.0, u1=1.0, u2=1.0)
    results.append(evaluate_upper_bound("H12-gu-wen-n-type", GW_DISPERSION_INDEX, None))
    results.append(evaluate_lower_bound("H12-gu-wen-n-type", GW_TENSOR_POLARIZATIONS, None))
    results.append(evaluate_upper_bound("H12-gu-wen-n-type", GW_EXTRA_POLARIZATIONS, None))
    results.append(evaluate_upper_bound("H12-gu-wen-n-type", GW_LINEAR_BIREFRINGENCE, None))
    results.append(
        evaluate_upper_bound(
            "H12-gu-wen-n-type-quadratic-aniso",
            GW_LINEAR_BIREFRINGENCE,
            h12_aniso.birefringence_100,
            basis="derived",
            basis_note=(
                f"conditional on the uncontrolled quadratic spin-wave expansion with generic cubic O_h coupling "
                f"j_T = 2 j_E (splits h_+ in E_g and h_x in T_2g along [100]; also breaks eta^T A_J eta = 0 and "
                f"activates a tachyonic [111] mode with w^2/q_comp^2 = {h12_aniso.tachyonic_w2_over_qcomp2_111:.3f} "
                f"and {h12_bz_aniso.n_negative_physical}/{h12_bz_aniso.total_points} negative momenta on a 16^3 grid)"
            ),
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
    h07_sweep = run_h07_part_a_sweep()
    lam_vec = [r.cutoff_over_planck for r in h07_sweep if r.include_vectors and r.cutoff_over_planck is not None]
    lam_novec = [r.cutoff_over_planck for r in h07_sweep if not r.include_vectors and r.cutoff_over_planck is not None]
    spin2_sh = evaluate_lattice_spin2_run(lattice_size=32, mass=0.5, coupling_mode="shared")
    spin2_tu = evaluate_lattice_spin2_run(lattice_size=32, mass=0.5, coupling_mode="tuned")
    m1_h08 = evaluate_rank2_gauge_model("M1", lattice_size=32, u_ratio=1.0, j_ratio=2.0)
    m2_h08 = evaluate_rank2_gauge_model("M2", lattice_size=32, u_ratio=1.0, j_ratio=2.0)
    h09_m1_s = evaluate_h09_matter_coupling("M1", lattice_size=48, bare_speed_split=0.1, bare_coupling_split=0.1)
    max_dg_wep = required_coupling_universality()
    h10_ico_s = evaluate_geometry_birefringence("icosahedral", n_dirs=256)
    h10_rnd_s = evaluate_random_bond_scaling(bond_counts=(12, 32, 128, 512, 2048), n_trials=32, n_dirs=128, seed=42)
    n_inv_i = count_spin2_quadratic_invariants("I")
    deser_s = evaluate_deser_closure()
    h12_ops = build_n_type_operators(0.7, 1.3, 2.1)
    h12_iso = evaluate_n_type_near_pi(q=0.01, j_ratio=1.0, u1=1.0, u2=1.0)
    h12_aniso = evaluate_n_type_near_pi(q=0.02, j_ratio=2.0, u1=1.0, u2=1.0)
    h12_bz_iso = scan_n_type_bz(n_grid=12, j_ratio=1.0, u1=1.0, u2=1.0)
    h12_hs_22 = hilbert_space_report(n_g=2, lattice_size=2)
    h12_hs_32 = hilbert_space_report(n_g=3, lattice_size=2)
    h12_ed2 = exact_diag_l1_n_type(2)
    h12_ed3 = exact_diag_l1_n_type(3)
    dw4_s = domain_wall_4d_chiral_index(m_first=-0.8, m_second=0.8, n_fifth=24, wilson_r=1.0)
    weyl_s = evaluate_weyl_cone_dispersion_4d(n_fifth=20, m0=0.8, wilson_r=1.0)
    fk0_s = evaluate_fk_0d(1.0)
    wall4_md = format_wall4_markdown(evaluate_wall4_scorecard(results))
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
            f"Wall 2 Sakharov induced gravity (`H07-A`, $\\Lambda$ fitted to $G$ and not scored): matching $G$ requires "
            f"$\\Lambda / E_{{\\text{{Pl}}}} \\in [{min(lam_vec):.2f}, {max(lam_vec):.2f}]$ with gauge vectors and "
            f"$[{min(lam_novec):.2f}, {max(lam_novec):.2f}]$ without, while $|\\rho_{{\\text{{vac}}}}|$ exceeds "
            f"`VACUUM_ENERGY` ($2.52 \\times 10^{{-47}}\\text{{ GeV}}^4$) by "
            f"$6.76 \\times 10^{{121}}\\times$ to $2.46 \\times 10^{{125}}\\times$.",
            "",
            f"Wall 2 interacting lattice spin-2 channel (`H07-B`, large-$N_f$ RPA at $m a = 0.5$, converged across "
            f"$L = 32, 48$): cubic symmetry splits the critical couplings ($g_T^c = {spin2_sh.g_t_critical:.2f}$, "
            f"$g_E^c = {spin2_sh.g_e_critical:.2f}$), a $\\pm 1\\%$ detuning either opens an $O(0.7\\,m)$ gap or drives "
            f"$\\mathbf{{q}} = \\mathbf{{0}}$ tachyonic (`B2` fails), gapless non-tensor modes ($2$ in Run 1, $3$ in Run 2) "
            f"accompany the tensor poles (`B3` fails), and zone-boundary modes at $\\mathbf{{q}} = (0, 0, \\pi)$ go "
            f"tachyonic first ($\\lambda_{{\\min}} = {spin2_sh.min_static_eigenvalue:.2f}$ and "
            f"${spin2_tu.min_static_eigenvalue:.2f}$, `B5` fails).",
            "",
            f"Wall 2 rank-2 emergent gauge theories (`H08`, $u_E/u_T = 1$, $j_E/j_T = 2$, $L = 32$): Gauss laws "
            f"restore gapless stability (`G1`, `G6` pass) and sharp pinch-point signatures (`G5` residual $< 10^{{-12}}$), "
            f"and vector-charge traceless `M2` eliminates all non-tensor modes (`G2` passes). However, cubic anisotropy "
            f"splits $h_+ \\in E_g$ and $h_\\times \\in T_{{2g}}$ by "
            f"${m1_h08.fractional_birefringence_100 * 100:.1f}\\%$ (`M1`) and "
            f"${m2_h08.fractional_birefringence_100 * 100:.1f}\\%$ (`M2`) along $[100]$ (while vanishing identically "
            f"along $[111]$), and both `M2` ($n \\approx 2$) and Gu-Wen L-type ($n = 3$) fail linear dispersion.",
            "",
            f"Wall 2 matter coupling & WEP (`H09`, $L = 48$): scalar-charge `M1` yields a confining static potential "
            f"(raw box $p = {h09_m1_s.potential.exponent_p:+.2f}$, image-subtracted slope $A \\to 1/8\\pi$), while "
            f"vector-charge `M2` has zero monopole coupling to static rest mass $T_{{00}}$. With a benchmark bare UV "
            f"split of $0.1$, photon-only QED running to $m_e$ gives $|c_{{\\text{{GW}}}} - c_\\gamma|/c = "
            f"{h09_m1_s.speed_split_ir:.4f}$ (failing `GW170817_SPEED`), and pure Ti/Pt gives "
            f"$\\eta = {h09_m1_s.eotvos_eta * 1e3:.2f} \\times 10^{{-3}}$ versus $7.00 \\times 10^{{-15}}$ "
            f"(`WEP_MICROSCOPE_ETA`), requiring bare neutron/proton coupling universality "
            f"$|\\delta_g| \\le {max_dg_wep * 1e13:.2f} \\times 10^{{-13}}$.",
            "",
            f"Wall 2 non-cubic & icosahedral geometries (`H10`): all standard periodic crystals (SC, FCC, BCC, "
            f"tetrahedral: $2$ stiffnesses; hexagonal: $3$) fail at $\\ell = 4$ (note single-shell zero modes inflate "
            f"SC/BCC/tet splits to $1.87\\text{{--}}2.00$, with BCC = tet by inversion symmetry). Only icosahedral "
            f"$I_h$ (${n_inv_i}$ irreducible 5D stiffness) forces 4-index local stiffness tensors isotropic across $S^2$ "
            f"($\\max \\Delta c / \\bar{{c}} = {h10_ico_s.max_biref_rank4 * 1e16:.2f} \\times 10^{{-16}}$), whereas "
            f"6-index $k_m k_n h_{{ij}} h_{{kl}}$ gradient operators still contain $\\ell = 6$ at leading order "
            f"($\\max = {h10_ico_s.max_biref_rank6:.2f}$). Random bond networks decay as "
            f"$N^{{{h10_rnd_s.log_log_slope:.2f}}}$ with nonzero finite-sample variance.",
            "",
            f"Wall 2 nonlinear self-interaction & Deser closure (`H11`): linearized Fierz-Pauli ($\\gamma = 1$, "
            f"$\\beta = 0$: Mercury ${mercury_perihelion_precession_arcsec_per_century(1.0, 0.0):.2f}''$/century), "
            f"static acoustic ($0, 0$ for $g_{{00}} = -(1-2U)$: "
            f"${mercury_perihelion_precession_arcsec_per_century(0.0, 0.0):.2f}''$/century; linear $c = 1-U$ gives "
            f"$\\beta = 0.5$, ${mercury_perihelion_precession_arcsec_per_century(0.0, 0.5):.2f}''$/century), "
            f"and Nordström ($-1, 0.5$: ${mercury_perihelion_precession_arcsec_per_century(-1.0, 0.5):.2f}''$/century) "
            f"all fail `MESSENGER_PPN_BETA` ($|\\beta - 1| \\le 1.05 \\times 10^{{-4}}$). On generic off-shell 4D "
            f"perturbations, linearized Bianchi holds up to $O(\\kappa_{{\\text{{exp}}}}^2)$ truncation "
            f"($\\max |\\partial^\\mu G^{{(1)}}_{{\\mu\\nu}}| = {deser_s.linearized_bianchi_residual:.2e}$), "
            f"off-shell quadratic self-stress is non-conserved "
            f"($\\max |\\partial^\\mu G^{{(2)}}_{{\\mu\\nu}}| = {deser_s.self_stress_divergence:.3f}$; on-shell "
            f"colliding TT-wave control gives ${deser_s.on_shell_tt_self_stress_divergence:.2e}$), and abelian "
            f"gauge variation fails linearly as $O(\\kappa)$ (log-log slope ${deser_s.abelian_violation_slope:.2f}$), "
            f"whereas full non-abelian diffeomorphisms cancel the residual to machine precision "
            f"(${max(deser_s.nonabelian_residuals):.2e}$; covariant Bianchi "
            f"${deser_s.full_covariant_bianchi_residual:.2e}$). `STRONG_FIELD_MERGER` remains `open`.",
            "",
            f"Wall 2 Gu-Wen (2012) N-type model (`H12`, primary LaTeX audit of `arXiv:0907.1203`): at generic momentum "
            f"`(0.7, 1.3, 2.1)`, `[Q, eta]` vanishes (`{h12_ops.q_eta_commutator:.2e}`), `V_g Q^T = 0` "
            f"(`{h12_ops.vg_qt_residual:.2e}`), while `[Q, rho]` (`{h12_ops.q_rho_commutator:.2f}`) and `[eta, A_J]` "
            f"(`{h12_ops.eta_aj_commutator:.2f}`) confirm `[H_U, H_g] != 0` and `[H_U, H_J] != 0`. In the uncontrolled "
            f"quadratic spin-wave expansion with fine-tuned `j_T = j_E`, exact trace invariants confirm 4 zero modes "
            f"(char-poly tail `{h12_bz_iso.max_charpoly_zero_tail:.2e}` over `12^3` momenta) and 2 isotropic linear "
            f"modes near `(pi, pi, pi)` (`c = {h12_iso.speeds_by_dir['[100]'][0]:.4f}`, "
            f"`n = {h12_iso.dispersion_exponents['[100]']:.4f}`), though unprojected `A` retains a permanent "
            f"conformal-factor negative eigenvalue `{h12_bz_iso.min_a_full_eig:.2f}` (`V_g` min "
            f"`{h12_bz_iso.min_vg_eig:.2f}`). Generic cubic coupling `j_T = 2 j_E` splits `[100]` modes by "
            f"`{h12_aniso.birefringence_100 * 100:.1f}%` (failing `GW_LINEAR_BIREFRINGENCE`) and breaks "
            f"`eta^T A_J eta = 0`, activating a tachyonic `[111]` branch (`w^2/q_comp^2 = "
            f"{h12_aniso.tachyonic_w2_over_qcomp2_111:.3f}`). Full `L >= 2` ED is classically intractable (`n_G = 2`: "
            f"`2^48` states, `{h12_hs_22.petabytes_complex128:.2f}` PB; `n_G = 3`: `10^{{{h12_hs_32.log10_dim:.1f}}}` "
            f"states); periodic `L = 1` ED tests only the algebra (accidentally commuting at `n_G = 2`, strongly "
            f"non-commuting at `n_G = 3`: `||[H_U, H_J]|| = {h12_ed3.hu_hj_commutator:.1f}`, `||[H_U, H_g]|| = "
            f"{h12_ed3.hu_hg_commutator:.1f}`, gap `{h12_ed3.gap:.2f}`). All four full-model `H12` gates remain `open`.",
            "",
            f"Wall 3 mirror-fermion decoupling: three Yukawa mirror generations (12 doublets) give $\\Delta S = "
            f"{evaluate_yukawa_mirror_oblique_s(12):.4f}$ (versus PDG 2024 free-$U$ `EW_OBLIQUE_S` $\\le "
            f"{EW_OBLIQUE_S.limit_value:.2f}$, failing by $2.77\\times$); one generation alone gives "
            f"${evaluate_yukawa_mirror_oblique_s(MIRROR_DOUBLETS_PER_GENERATION):.4f}$ (marginally below $0.23$). "
            f"In 4+1D free-fermion Kaplan domain-wall calculations (`workbench/domain_wall_4d.py`), the $s = 0$ wall "
            f"carries boundary Weyl index `{dw4_s.boundary_index}` matching the 4+1D bulk 2nd-Chern difference "
            f"`{dw4_s.bulk_index}` with isotropic 3+1D Weyl speed $v = {weyl_s.mean_velocity:.6f}$ (max anisotropy "
            f"${weyl_s.max_velocity_anisotropy:.2e}$). Exact 1+1D Fidkowski-Kitaev 8-Majorana ED (`workbench/smg_fk.py`) "
            f"confirms a unique gapped symmetric singlet at $w = 1$ (ground energy `{fk0_s.ground_energy:.1f}`, gap "
            f"`{fk0_s.gap:.1f}`, max bilinear VEV `{fk0_s.max_bilinear:.1e}`), while 3+1D `H06-smg-gap` passes remain "
            f"`assumed` inputs.",
            "",
            wall4_md,
            "",
        ]
    )
    return "\n".join(lines)
