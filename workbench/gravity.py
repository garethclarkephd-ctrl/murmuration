"""Wall 2 physics models: PPN light bending, sonic horizon, BEC backreaction, and Sakharov induced gravity."""

from dataclasses import dataclass
from fractions import Fraction
import math
from typing import Literal
import numpy as np

from workbench.bounds import E_PL_GEV, GM_SUN_OVER_C2_M, R_SUN_M

RAD_TO_ARCSEC: float = (180.0 * 3600.0) / math.pi
CutoffShape = Literal["hard", "smooth"]


@dataclass(frozen=True)
class MatterFieldContent:
    """Minimally coupled flat-space field multiplicities for one-loop Sakharov induced gravity."""

    name: str
    n_real_scalars: int
    n_weyl_fermions: int
    n_gauge_vectors: int


@dataclass(frozen=True)
class InducedGravityResult:
    """One-loop proper-time induced Newton constant and vacuum-energy evaluation (H07 Part A)."""

    content_name: str
    cutoff_shape: CutoffShape
    include_vectors: bool
    n_eff: float
    inv_g_sign: int
    n_boson_dof: int
    n_fermion_dof: int
    cutoff_gev: float | None
    cutoff_over_planck: float | None
    rho_vac_abs_gev4: float | None
    tensor_polarizations: int


SINGLE_SCALAR_CONTENT = MatterFieldContent(
    name="single-scalar",
    n_real_scalars=1,
    n_weyl_fermions=0,
    n_gauge_vectors=0,
)

# Standard Model: complex Higgs doublet (4 real scalars), 3 x 15 = 45 Weyl fermions, SU(3)xSU(2)xU(1) = 12 vectors.
SM_NO_NU_R_CONTENT = MatterFieldContent(
    name="sm-no-nu-r",
    n_real_scalars=4,
    n_weyl_fermions=45,
    n_gauge_vectors=12,
)

SM_WITH_3NU_R_CONTENT = MatterFieldContent(
    name="sm-with-3nu-r",
    n_real_scalars=4,
    n_weyl_fermions=48,
    n_gauge_vectors=12,
)


@dataclass(frozen=True)
class RayTraceResult:
    """Output of a weak-field grazing null ray integration in a PPN effective refractive index."""

    gamma_ppn: float
    impact_param: float
    r_g: float
    x: np.ndarray
    y: np.ndarray
    deflection_rad: float
    analytic_deflection_rad: float


@dataclass(frozen=True)
class HorizonResult:
    """Output of a 1D Painleve-Gullstrand flowing-fluid acoustic horizon simulation."""

    x: np.ndarray
    t: np.ndarray
    v_flow: np.ndarray
    v_char_plus: np.ndarray
    history: np.ndarray
    x_h: float
    pulse_x0: float
    centroid_initial: float
    centroid_final: float
    escaped: bool


def ppn_light_deflection_arcsec(
    gamma_ppn: float,
    gm_over_c2_m: float = GM_SUN_OVER_C2_M,
    impact_param_m: float = R_SUN_M,
) -> float:
    """Return exact first-order PPN light deflection angle in arcseconds."""
    if gm_over_c2_m <= 0.0 or impact_param_m <= 0.0:
        raise ValueError("gm_over_c2_m and impact_param_m must be strictly positive")
    deflection_rad = ((1.0 + gamma_ppn) / 2.0) * (4.0 * gm_over_c2_m / impact_param_m)
    return deflection_rad * RAD_TO_ARCSEC


def trace_weak_field_ray(
    gamma_ppn: float,
    impact_param: float,
    r_g: float = 1.0,
    x_span: float | None = None,
    n_steps: int = 4000,
) -> RayTraceResult:
    """Integrate a grazing null ray through n(r) = 1 + (1 + gamma_PPN) * r_g / r using RK4."""
    if r_g <= 0.0 or impact_param <= 0.0 or n_steps < 100:
        raise ValueError("r_g > 0, impact_param > 0, and n_steps >= 100 are required")
    if r_g / impact_param > 0.05:
        raise ValueError(f"Weak-field condition violated: r_g / b = {r_g / impact_param:.4f} > 0.05")

    span = 30.0 * impact_param if x_span is None else float(x_span)
    if span < 20.0 * impact_param:
        raise ValueError(f"x_span ({span}) must be >= 20 * impact_param ({20.0 * impact_param})")

    k_coeff = (1.0 + gamma_ppn) * r_g
    ds = (2.0 * span) / float(n_steps)

    def rhs(state: np.ndarray) -> np.ndarray:
        rx, ry, tx, ty = state
        r2 = rx * rx + ry * ry
        r = math.sqrt(r2)
        n_val = 1.0 + k_coeff / r
        inv_r3 = 1.0 / (r2 * r)
        gnx = -k_coeff * rx * inv_r3
        gny = -k_coeff * ry * inv_r3
        tdotg = tx * gnx + ty * gny
        dtx = (gnx - tdotg * tx) / n_val
        dty = (gny - tdotg * ty) / n_val
        return np.array([tx, ty, dtx, dty], dtype=float)

    state = np.array([-span, impact_param, 1.0, 0.0], dtype=float)
    xs = np.empty(n_steps + 1, dtype=float)
    ys = np.empty(n_steps + 1, dtype=float)
    xs[0], ys[0] = state[0], state[1]

    for i in range(1, n_steps + 1):
        k1 = rhs(state)
        k2 = rhs(state + 0.5 * ds * k1)
        k3 = rhs(state + 0.5 * ds * k2)
        k4 = rhs(state + ds * k3)
        state = state + (ds / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        # Keep unit tangent normalized against floating-point drift.
        tnorm = math.hypot(state[2], state[3])
        state[2] /= tnorm
        state[3] /= tnorm
        xs[i], ys[i] = state[0], state[1]

    deflection_rad = -math.atan2(state[3], state[2])
    analytic_rad = ((1.0 + gamma_ppn) / 2.0) * (4.0 * r_g / impact_param)
    return RayTraceResult(
        gamma_ppn=gamma_ppn,
        impact_param=impact_param,
        r_g=r_g,
        x=xs,
        y=ys,
        deflection_rad=deflection_rad,
        analytic_deflection_rad=analytic_rad,
    )


def simulate_1d_sonic_horizon(
    n_sites: int,
    steps: int,
    dt: float,
    x_h: float,
    width: float,
    pulse_x0: float,
    alpha: float = 0.8,
    c_s: float = 1.0,
    a: float = 1.0,
) -> HorizonResult:
    """Propagate an upstream acoustic characteristic across a 1D Painleve-Gullstrand sonic horizon."""
    if n_sites < 64 or steps < 1:
        raise ValueError("n_sites must be >= 64 and steps >= 1")
    if dt <= 0.0 or width <= 0.0 or c_s <= 0.0 or a <= 0.0:
        raise ValueError("dt, width, c_s, and a must be strictly positive")
    if not (0.0 < alpha <= 1.0):
        raise ValueError(f"alpha must lie in (0, 1], got {alpha}")

    x = np.arange(n_sites, dtype=float) * a
    v_flow = -c_s * (1.0 - alpha * np.tanh((x - x_h) / width))
    v_max = float(np.max(np.abs(v_flow)))
    courant = (c_s + v_max) * dt / a
    if courant > 0.5:
        raise ValueError(f"Advective CFL stability violated: nu={courant:.3f} > 0.5")

    # Upstream characteristic speed v_+(x) = v(x) + c_s changes sign cleanly at x = x_h.
    v_plus = v_flow + c_s
    v_face = 0.5 * (v_plus[:-1] + v_plus[1:])
    v_face_pos = np.maximum(v_face, 0.0)
    v_face_neg = np.minimum(v_face, 0.0)

    sigma = max(3.5 * a, 0.4 * width)
    w = np.exp(-((x - pulse_x0) ** 2) / (2.0 * sigma**2))

    # Mild boundary sponge on outermost 6 cells to guarantee zero edge reflection.
    sponge = np.ones(n_sites, dtype=float)
    edge = 6
    for k in range(edge):
        ramp = float(edge - k) / float(edge)
        factor = math.exp(-0.25 * ramp * ramp)
        sponge[k] = factor
        sponge[n_sites - 1 - k] = factor

    stride = max(1, steps // 120)
    snapshots = [w.copy()]
    times = [0.0]

    def centroid(arr: np.ndarray) -> float:
        total = float(np.sum(arr))
        if total <= 0.0:
            return float(pulse_x0)
        return float(np.sum(x * arr) / total)

    c_init = centroid(w)
    inv_a = 1.0 / a
    for step in range(1, steps + 1):
        # Conservative Godunov upwind flux splitting across v_+(x_h) = 0.
        flux = v_face_pos * w[:-1] + v_face_neg * w[1:]
        w_next = w.copy()
        w_next[1:-1] = w[1:-1] - dt * inv_a * (flux[1:] - flux[:-1])
        # Outflow boundaries (v_+ < 0 at left edge, v_+ > 0 at right edge).
        w_next[0] = max(0.0, w[0] - dt * inv_a * (flux[0] - min(v_plus[0], 0.0) * w[0]))
        w_next[-1] = max(0.0, w[-1] - dt * inv_a * (max(v_plus[-1], 0.0) * w[-1] - flux[-1]))
        w = np.maximum(0.0, w_next * sponge)
        if step % stride == 0 or step == steps:
            snapshots.append(w.copy())
            times.append(step * dt)

    c_final = centroid(w)
    return HorizonResult(
        x=x,
        t=np.array(times, dtype=float),
        v_flow=v_flow,
        v_char_plus=v_plus,
        history=np.vstack(snapshots),
        x_h=x_h,
        pulse_x0=pulse_x0,
        centroid_initial=c_init,
        centroid_final=c_final,
        escaped=(c_final > pulse_x0),
    )


def bec_yukawa_potential(
    r: np.ndarray,
    healing_length: float,
    g_eff: float = 1.0,
) -> tuple[np.ndarray, np.ndarray]:
    """Return (phi_yukawa, phi_newton) comparing Finazzi-Liberati-Sindoni BEC screening to 1/r."""
    if healing_length <= 0.0 or g_eff <= 0.0:
        raise ValueError("healing_length and g_eff must be strictly positive")
    r_arr = np.asarray(r, dtype=float)
    if np.any(r_arr <= 0.0):
        raise ValueError("All radial distances r must be strictly positive")
    phi_newton = -g_eff / r_arr
    phi_yukawa = phi_newton * np.exp(-r_arr / healing_length)
    return phi_yukawa, phi_newton


def _seeley_dewitt_a1_over_r(
    bundle_rank: int,
    endomorphism_trace_over_r: Fraction,
    loop_factor: Fraction,
) -> Fraction:
    """Return exact rational loop_factor * tr(R/6 * I - E) / R for a 4D Laplace-type operator Delta = -nabla^2 + E."""
    return loop_factor * (Fraction(bundle_rank, 6) - endomorphism_trace_over_r)


def heat_kernel_curvature_weights() -> tuple[float, float, float]:
    """Derive per-field induced-1/G weights (w_0, w_{1/2}, w_1) from 4D Seeley-DeWitt heat-kernel traces."""
    # Minimally coupled real scalar: rank 1, E = 0, bosonic determinant sign +1 -> c_R = +1/6.
    c_r_scalar = _seeley_dewitt_a1_over_r(
        bundle_rank=1, endomorphism_trace_over_r=Fraction(0), loop_factor=Fraction(1)
    )
    # 2-component Weyl spinor = 1/2 of 4-component Dirac Lichnerowicz D^2 = -nabla^2 + (R/4) I_4, fermionic sign -1.
    c_r_weyl = _seeley_dewitt_a1_over_r(
        bundle_rank=4, endomorphism_trace_over_r=Fraction(1), loop_factor=Fraction(-1, 2)
    )
    # Feynman-gauge vector: 1-form (-delta^mu_nu nabla^2 + R^mu_nu, tr E = R) plus two fermionic FP scalar ghosts.
    c_r_vec = _seeley_dewitt_a1_over_r(
        bundle_rank=4, endomorphism_trace_over_r=Fraction(1), loop_factor=Fraction(1)
    ) + 2 * _seeley_dewitt_a1_over_r(
        bundle_rank=1, endomorphism_trace_over_r=Fraction(0), loop_factor=Fraction(-1)
    )
    return (float(c_r_scalar / c_r_scalar), float(c_r_weyl / c_r_scalar), float(c_r_vec / c_r_scalar))


def evaluate_sakharov_induced_gravity(
    content: MatterFieldContent,
    cutoff_shape: CutoffShape = "hard",
    include_vectors: bool = True,
    e_pl_gev: float = E_PL_GEV,
) -> InducedGravityResult:
    """Evaluate one-loop proper-time induced 1/G cutoff and vacuum energy density for a matter multiplet."""
    if content.n_real_scalars < 0 or content.n_weyl_fermions < 0 or content.n_gauge_vectors < 0:
        raise ValueError("Field multiplicities must be non-negative")
    if cutoff_shape not in ("hard", "smooth"):
        raise ValueError(f"cutoff_shape must be 'hard' or 'smooth', got {cutoff_shape!r}")
    if e_pl_gev <= 0.0:
        raise ValueError(f"e_pl_gev must be positive, got {e_pl_gev}")

    w0, w12, w1 = heat_kernel_curvature_weights()
    n_vec = content.n_gauge_vectors if include_vectors else 0
    n_eff = w0 * content.n_real_scalars + w12 * content.n_weyl_fermions + w1 * n_vec
    inv_g_sign = 1 if n_eff > 0.0 else (-1 if n_eff < 0.0 else 0)

    n_boson_dof = content.n_real_scalars + 2 * n_vec
    n_fermion_dof = 2 * content.n_weyl_fermions

    if n_eff > 0.0:
        # Both hard s >= 1/Lambda^2 and smooth exp(-1/(s Lambda^2)) give int s^-2 f(s Lambda^2) ds = Lambda^2.
        cutoff_over_planck = math.sqrt(12.0 * math.pi / n_eff)
        cutoff_gev = cutoff_over_planck * e_pl_gev
        c_shape = 0.5 if cutoff_shape == "hard" else 1.0
        rho_vac_abs_gev4 = c_shape * abs(n_boson_dof - n_fermion_dof) * (cutoff_gev**4) / (32.0 * math.pi**2)
    else:
        cutoff_over_planck = None
        cutoff_gev = None
        rho_vac_abs_gev4 = None

    return InducedGravityResult(
        content_name=content.name,
        cutoff_shape=cutoff_shape,
        include_vectors=include_vectors,
        n_eff=n_eff,
        inv_g_sign=inv_g_sign,
        n_boson_dof=n_boson_dof,
        n_fermion_dof=n_fermion_dof,
        cutoff_gev=cutoff_gev,
        cutoff_over_planck=cutoff_over_planck,
        rho_vac_abs_gev4=rho_vac_abs_gev4,
        tensor_polarizations=2,
    )


def run_h07_part_a_sweep(e_pl_gev: float = E_PL_GEV) -> list[InducedGravityResult]:
    """Run all ten pre-registered H07 Part A field-content, vector-inclusion, and cutoff-shape evaluations."""
    results: list[InducedGravityResult] = []
    for content in (SINGLE_SCALAR_CONTENT, SM_NO_NU_R_CONTENT, SM_WITH_3NU_R_CONTENT):
        for shape in ("hard", "smooth"):
            results.append(
                evaluate_sakharov_induced_gravity(content, cutoff_shape=shape, include_vectors=True, e_pl_gev=e_pl_gev)
            )
    for content in (SM_NO_NU_R_CONTENT, SM_WITH_3NU_R_CONTENT):
        for shape in ("hard", "smooth"):
            results.append(
                evaluate_sakharov_induced_gravity(content, cutoff_shape=shape, include_vectors=False, e_pl_gev=e_pl_gev)
            )
    return results
