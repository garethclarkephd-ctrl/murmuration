"""H11: Nonlinear self-interaction, Deser (1970) gauge closure, and PPN beta."""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Callable, Sequence

import numpy as np

from workbench.bounds import GM_SUN_OVER_C2_M

# Mercury orbital constants (NASA Planetary Fact Sheet / IAU J2000).
MERCURY_SEMI_MAJOR_AXIS_M: float = 5.790905e10
MERCURY_ECCENTRICITY: float = 0.205630
MERCURY_ORBITAL_PERIOD_DAYS: float = 87.9691
JULIAN_CENTURY_DAYS: float = 36525.0

_ETA = np.diag([-1.0, 1.0, 1.0, 1.0])


@dataclass(frozen=True)
class DeserClosureResult:
    """Exact 4D numerical test of Deser (1970) non-abelian diffeomorphism closure."""

    kappa_values: tuple[float, ...]
    linearized_bianchi_residual: float
    self_stress_divergence: float
    on_shell_tt_g1_residual: float
    on_shell_tt_self_stress_divergence: float
    full_covariant_bianchi_residual: float
    abelian_residuals: tuple[float, ...]
    nonabelian_residuals: tuple[float, ...]
    abelian_violation_slope: float


def ppn_perihelion_factor(gamma_ppn: float, beta_ppn: float) -> float:
    """Return PPN perihelion precession relative to general relativity: (2 + 2 gamma - beta) / 3."""
    return (2.0 + 2.0 * gamma_ppn - beta_ppn) / 3.0


def mercury_perihelion_precession_arcsec_per_century(gamma_ppn: float, beta_ppn: float) -> float:
    """Return Mercury's anomalous perihelion precession in arcsec per Julian century."""
    dphi_gr_rad = (
        6.0 * math.pi * GM_SUN_OVER_C2_M / (MERCURY_SEMI_MAJOR_AXIS_M * (1.0 - MERCURY_ECCENTRICITY**2))
    )
    orbits_per_century = JULIAN_CENTURY_DAYS / MERCURY_ORBITAL_PERIOD_DAYS
    gr_arcsec_century = dphi_gr_rad * orbits_per_century * (180.0 * 3600.0 / math.pi)
    return ppn_perihelion_factor(gamma_ppn, beta_ppn) * gr_arcsec_century


def _einstein_tensor(g: np.ndarray, dg: np.ndarray, ddg: np.ndarray) -> np.ndarray:
    """Compute covariant 4D Einstein tensor G_{mu nu} from g, dg[a,mu,nu], ddg[a,b,mu,nu].

    Works for both real and complex arrays so complex-step directional derivatives stay exact.
    """
    g_inv = np.linalg.inv(g)
    # Christoffel Gamma^r_{mn} = 1/2 g^{rs} (d_m g_{sn} + d_n g_{sm} - d_s g_{mn}).
    comb_dg = np.einsum("msn->mns", dg) + np.einsum("nsm->mns", dg) - np.einsum("smn->mns", dg)
    gamma = 0.5 * np.einsum("rs,mns->rmn", g_inv, comb_dg)

    # d_a g^{rs} = - g^{rp} (d_a g_{pq}) g^{qs}.
    dg_inv = -np.einsum("rp,apq,qs->ars", g_inv, dg, g_inv)

    # d_a Gamma^r_{mn}.
    comb_ddg = np.einsum("amsn->amns", ddg) + np.einsum("ansm->amns", ddg) - np.einsum("asmn->amns", ddg)
    dgamma = 0.5 * (
        np.einsum("ars,mns->armn", dg_inv, comb_dg) + np.einsum("rs,amns->armn", g_inv, comb_ddg)
    )

    # Ricci R_{mn} = d_r Gamma^r_{mn} - d_n Gamma^r_{mr} + Gamma^r_{rs} Gamma^s_{mn} - Gamma^r_{ns} Gamma^s_{mr}.
    ricci = (
        np.einsum("rrmn->mn", dgamma)
        - np.einsum("nrmr->mn", dgamma)
        + np.einsum("rrs,smn->mn", gamma, gamma)
        - np.einsum("rns,smr->mn", gamma, gamma)
    )
    ricci = 0.5 * (ricci + ricci.T)
    scalar_r = np.einsum("mn,mn->", g_inv, ricci)
    return ricci - 0.5 * g * scalar_r


def _make_smooth_test_fields() -> tuple[
    Callable[[np.ndarray], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
    Callable[[np.ndarray], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
]:
    """Return holomorphic analytic (0, 1, 2, 3)-derivatives for generic off-shell h_{mu nu}(x) and xi_mu(x)."""
    rng = np.random.default_rng(11)
    ks_h = np.array([[0.7, -0.4, 0.3, 0.2], [0.2, 0.6, -0.5, 0.4], [-0.3, 0.2, 0.5, -0.6]])
    amps_h = []
    for _ in range(3):
        m = rng.normal(scale=0.35, size=(4, 4))
        amps_h.append(0.5 * (m + m.T))
    phases_h = rng.uniform(0.0, 2.0 * math.pi, size=3)

    ks_x = np.array([[0.5, 0.3, -0.2, 0.4], [-0.4, 0.5, 0.6, -0.1]])
    amps_x = rng.normal(scale=0.4, size=(2, 4))
    phases_x = rng.uniform(0.0, 2.0 * math.pi, size=2)

    def eval_h(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        dtype = complex if np.iscomplexobj(x) else float
        h = np.zeros((4, 4), dtype=dtype)
        dh = np.zeros((4, 4, 4), dtype=dtype)
        ddh = np.zeros((4, 4, 4, 4), dtype=dtype)
        dddh = np.zeros((4, 4, 4, 4, 4), dtype=dtype)
        for k, a, ph in zip(ks_h, amps_h, phases_h):
            arg = np.dot(k, x) + float(ph)
            s = np.sin(arg)
            c = np.cos(arg)
            h = h + a * s
            dh = dh + np.einsum("m,ab->mab", k, a) * c
            ddh = ddh - np.einsum("m,n,ab->mnab", k, k, a) * s
            dddh = dddh - np.einsum("m,n,p,ab->mnpab", k, k, k, a) * c
        return h, dh, ddh, dddh

    def eval_xi(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        dtype = complex if np.iscomplexobj(x) else float
        xi = np.zeros(4, dtype=dtype)
        dxi = np.zeros((4, 4), dtype=dtype)
        ddxi = np.zeros((4, 4, 4), dtype=dtype)
        dddxi = np.zeros((4, 4, 4, 4), dtype=dtype)
        for k, a, ph in zip(ks_x, amps_x, phases_x):
            arg = np.dot(k, x) + float(ph)
            s = np.sin(arg)
            c = np.cos(arg)
            xi = xi + a * s
            dxi = dxi + np.einsum("m,n->mn", k, a) * c
            ddxi = ddxi - np.einsum("m,n,p->mnp", k, k, a) * s
            dddxi = dddxi - np.einsum("m,n,p,q->mnpq", k, k, k, a) * c
        return xi, dxi, ddxi, dddxi

    return eval_h, eval_xi


def _analytic_g_and_derivs(
    eval_h: Callable[[np.ndarray], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
    x: np.ndarray,
    kappa: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    """Return exact (g, dg, ddg, dddg) for g = eta + kappa * h."""
    h, dh, ddh, dddh = eval_h(x)
    return _ETA + kappa * h, kappa * dh, kappa * ddh, kappa * dddh


def _einstein_and_div_exact(
    eval_h: Callable[[np.ndarray], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]],
    x: np.ndarray,
    kappa: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact (G_{mu nu}, d^mu G_{mu nu}, nabla^mu G_{mu nu}) via analytic derivatives and complex step."""
    g0, dg0, ddg0, _ = _analytic_g_and_derivs(eval_h, x, kappa)
    g_inv = np.linalg.inv(g0)
    big_g = _einstein_tensor(g0, dg0, ddg0)

    comb_dg = np.einsum("msn->mns", dg0) + np.einsum("nsm->mns", dg0) - np.einsum("smn->mns", dg0)
    gamma = 0.5 * np.einsum("rs,mns->rmn", g_inv, comb_dg)

    # Complex-step spatial/temporal derivative d_a G_{mn} (exact to machine precision).
    eps = 1e-30
    d_big_g = np.zeros((4, 4, 4), dtype=float)
    eye = np.eye(4, dtype=float)
    for a in range(4):
        xc = x.astype(complex) + 1j * eps * eye[a]
        gc, dgc, ddgc, _ = _analytic_g_and_derivs(eval_h, xc, kappa)
        d_big_g[a] = np.imag(_einstein_tensor(gc, dgc, ddgc)) / eps

    flat_div = np.einsum("ma,amn->n", _ETA, d_big_g)
    cov_d = (
        d_big_g
        - np.einsum("ram,rn->amn", gamma, big_g)
        - np.einsum("ran,mr->amn", gamma, big_g)
    )
    cov_div = np.einsum("ma,amn->n", g_inv, cov_d)
    return big_g, flat_div, cov_div


def _lie_deriv_cov2_derivs(
    t: np.ndarray,
    dt: np.ndarray,
    ddt: np.ndarray,
    dddt: np.ndarray,
    xi_cov: np.ndarray,
    dxi_cov: np.ndarray,
    ddxi_cov: np.ndarray,
    dddxi_cov: np.ndarray,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact (L_xi T, d_a L_xi T, d_a d_b L_xi T) for a covariant 2-tensor T and covector xi."""
    xi = _ETA @ xi_cov
    dxi = np.einsum("ra,ma->mr", _ETA, dxi_cov)
    ddxi = np.einsum("ra,pma->pmr", _ETA, ddxi_cov)
    dddxi = np.einsum("ra,qpma->qpmr", _ETA, dddxi_cov)

    lie = (
        np.einsum("r,rmn->mn", xi, dt)
        + np.einsum("rn,mr->mn", t, dxi)
        + np.einsum("mr,nr->mn", t, dxi)
    )
    dlie = (
        np.einsum("ar,rmn->amn", dxi, dt)
        + np.einsum("r,armn->amn", xi, ddt)
        + np.einsum("arn,mr->amn", dt, dxi)
        + np.einsum("rn,amr->amn", t, ddxi)
        + np.einsum("amr,nr->amn", dt, dxi)
        + np.einsum("mr,anr->amn", t, ddxi)
    )
    ddlie = (
        np.einsum("bar,rmn->abmn", ddxi, dt)
        + np.einsum("ar,brmn->abmn", dxi, ddt)
        + np.einsum("br,armn->abmn", dxi, ddt)
        + np.einsum("r,barmn->abmn", xi, dddt)
        + np.einsum("barn,mr->abmn", ddt, dxi)
        + np.einsum("arn,bmr->abmn", dt, ddxi)
        + np.einsum("brn,amr->abmn", dt, ddxi)
        + np.einsum("rn,bamr->abmn", t, dddxi)
        + np.einsum("bamr,nr->abmn", ddt, dxi)
        + np.einsum("amr,bnr->abmn", dt, ddxi)
        + np.einsum("bmr,anr->abmn", dt, ddxi)
        + np.einsum("mr,banr->abmn", t, dddxi)
    )
    return lie, dlie, ddlie


def _make_on_shell_tt_wave_pair() -> (
    Callable[[np.ndarray], tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]]
):
    """Return holomorphic analytic derivatives for two colliding on-shell TT waves (G^(1)[h] = 0)."""
    specs = (
        (np.array([0.8, 0.0, 0.0, -0.8]), np.diag([0.0, 0.3, -0.3, 0.0]), 0.4),
        (
            np.array([0.6, -0.6, 0.0, 0.0]),
            np.array([[0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.0, 0.0], [0.0, 0.0, 0.25, 0.0], [0.0, 0.0, 0.0, -0.25]]),
            1.1,
        ),
    )

    def eval_tt(x: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
        dtype = complex if np.iscomplexobj(x) else float
        h = np.zeros((4, 4), dtype=dtype)
        dh = np.zeros((4, 4, 4), dtype=dtype)
        ddh = np.zeros((4, 4, 4, 4), dtype=dtype)
        dddh = np.zeros((4, 4, 4, 4, 4), dtype=dtype)
        for k, a, ph in specs:
            arg = np.dot(k, x) + ph
            s = np.sin(arg)
            c = np.cos(arg)
            h = h + a * s
            dh = dh + np.einsum("m,ab->mab", k, a) * c
            ddh = ddh - np.einsum("m,n,ab->mnab", k, k, a) * s
            dddh = dddh - np.einsum("m,n,p,ab->mnpab", k, k, k, a) * c
        return h, dh, ddh, dddh

    return eval_tt


def evaluate_deser_closure(
    kappa_values: Sequence[float] = (1e-3, 3e-3, 1e-2, 3e-2),
) -> DeserClosureResult:
    """Test linearized Bianchi, off-shell/on-shell self-stress divergence, and abelian vs non-abelian diffeo closure."""
    x0 = np.array([0.13, -0.21, 0.17, 0.09], dtype=float)
    eval_h, eval_xi = _make_smooth_test_fields()
    eval_tt = _make_on_shell_tt_wave_pair()

    # Exact expansion G = k G^(1) + k^2 G^(2) + O(k^3) via small central difference in kappa.
    # O(k_exp^2) truncation controls linearized Bianchi extraction (use k_exp = 1e-5 for ~1e-11 floor).
    k_exp = 1e-5
    _, fdiv_p, _ = _einstein_and_div_exact(eval_h, x0, k_exp)
    _, fdiv_m, _ = _einstein_and_div_exact(eval_h, x0, -k_exp)
    lin_bianchi = float(np.max(np.abs((fdiv_p - fdiv_m) / (2.0 * k_exp))))
    self_stress_div = float(np.max(np.abs((fdiv_p + fdiv_m) / (k_exp**2))))

    # On-shell control: two colliding TT gravitational waves satisfy G^(1) = 0, so d^mu G^(2) = 0 (like Maxwell
    # d_mu T^{mu nu} = -F^{nu rho} J_rho = 0 on shell). This isolates off-shell gauge closure as the decisive test.
    g_tt_p, fdiv_tt_p, _ = _einstein_and_div_exact(eval_tt, x0, k_exp)
    g_tt_m, fdiv_tt_m, _ = _einstein_and_div_exact(eval_tt, x0, -k_exp)
    on_shell_g1 = float(np.max(np.abs((g_tt_p - g_tt_m) / (2.0 * k_exp))))
    on_shell_ss = float(np.max(np.abs((fdiv_tt_p + fdiv_tt_m) / (k_exp**2))))

    # Full nonlinear contracted Bianchi identity at finite kappa = 0.05.
    k_fin = 0.05
    _, _, cov_div = _einstein_and_div_exact(eval_h, x0, k_fin)
    full_cov_bianchi = float(np.max(np.abs(cov_div)))

    h0, dh0, ddh0, dddh0 = eval_h(x0)
    xi0, dxi0, ddxi0, dddxi0 = eval_xi(x0)
    xi_up = _ETA @ xi0
    dxi_up = np.einsum("ra,ma->mr", _ETA, dxi0)

    # Abelian variation: delta0_{mn} = d_m xi_n + d_n xi_m and its exact 1st and 2nd derivatives.
    del0 = dxi0 + np.einsum("nm->mn", dxi0)
    ddel0 = ddxi0 + np.einsum("anm->amn", ddxi0)
    dddel0 = dddxi0 + np.einsum("abnm->abmn", dddxi0)

    # Non-abelian piece: L_xi h_{mn} and its exact 1st and 2nd derivatives.
    lh, dlh, ddlh = _lie_deriv_cov2_derivs(h0, dh0, ddh0, dddh0, xi0, dxi0, ddxi0, dddxi0)

    ab_res: list[float] = []
    nonab_res: list[float] = []
    eps = 1e-30
    k_tuple = tuple(float(k) for k in kappa_values)

    for kap in k_tuple:
        g0, dg0, ddg0, _ = _analytic_g_and_derivs(eval_h, x0, kap)
        big_g0 = _einstein_tensor(g0, dg0, ddg0)

        # Exact d_a G_{mn} at x0 via complex step.
        d_big_g = np.zeros((4, 4, 4), dtype=float)
        eye = np.eye(4, dtype=float)
        for a in range(4):
            xc = x0.astype(complex) + 1j * eps * eye[a]
            gc, dgc, ddgc, _ = _analytic_g_and_derivs(eval_h, xc, kap)
            d_big_g[a] = np.imag(_einstein_tensor(gc, dgc, ddgc)) / eps

        # Exact Lie derivative of G[g] under vector field kap * xi^mu.
        target_lg = kap * (
            np.einsum("r,rmn->mn", xi_up, d_big_g)
            + np.einsum("rn,mr->mn", big_g0, dxi_up)
            + np.einsum("mr,nr->mn", big_g0, dxi_up)
        )

        # Complex-step variation of G[g + eps * delta_g]:
        # Abelian variation: delta_g = kap * (d_m xi_n + d_n xi_m).
        dg_ab = np.imag(
            _einstein_tensor(g0 + 1j * eps * kap * del0, dg0 + 1j * eps * kap * ddel0, ddg0 + 1j * eps * kap * dddel0)
        ) / eps

        # Non-abelian diffeomorphism: delta_g = kap * (delta0 + kap * L_xi h).
        dg_na = np.imag(
            _einstein_tensor(
                g0 + 1j * eps * kap * (del0 + kap * lh),
                dg0 + 1j * eps * kap * (ddel0 + kap * dlh),
                ddg0 + 1j * eps * kap * (dddel0 + kap * ddlh),
            )
        ) / eps

        # Normalize by kappa so pure linearized invariance cancels out -> abelian scales as O(kappa^1).
        ab_res.append(float(np.max(np.abs(dg_ab - target_lg))) / kap)
        nonab_res.append(float(np.max(np.abs(dg_na - target_lg))) / kap)

    slope = float(
        np.polyfit(np.log(np.asarray(k_tuple, dtype=float)), np.log(np.maximum(ab_res, 1e-16)), 1)[0]
    )
    return DeserClosureResult(
        kappa_values=k_tuple,
        linearized_bianchi_residual=lin_bianchi,
        self_stress_divergence=self_stress_div,
        on_shell_tt_g1_residual=on_shell_g1,
        on_shell_tt_self_stress_divergence=on_shell_ss,
        full_covariant_bianchi_residual=full_cov_bianchi,
        abelian_residuals=tuple(ab_res),
        nonabelian_residuals=tuple(nonab_res),
        abelian_violation_slope=slope,
    )
