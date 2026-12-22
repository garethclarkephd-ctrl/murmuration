---
project: murmuration
status: active
date: 2026-12-09
---

# Baseline Brief 03: Wall 2 — Emergent Einstein Dynamics Versus Kinematic Acoustic Metrics

## 1. Kinematics Versus Dynamics in Analogue Gravity

Milestone 1 demonstrated that spatial variations in local coupling speed $c(x, y)$ bend waves on a discrete lattice
along curved rays (`outputs/03-acoustic-metric-bending.png`). In William Unruh's acoustic-gravity construction
(Unruh 1981) and the review by Carlos Barceló, Stefano Liberati, and Matt Visser (2011), acoustic perturbations of a
barotropic, irrotational fluid with sound speed $c_s$ and background flow velocity $\mathbf{v}(x, t)$ obey the
d'Alembert wave equation of a massless scalar field on an effective Lorentzian spacetime:

$$ds^2 = \frac{\rho_0}{c_s} \left[ -(c_s^2 - v^2)\, dt^2 - 2\, \mathbf{v} \cdot d\mathbf{x}\, dt + d\mathbf{x}^2 \right]$$

When radial inflow reaches $|v(x_h)| = c_s$, the upstream characteristic velocity $v_+(x) = v(x) + c_s$ reverses sign.
Acoustic waves launched inside the transonic radius $x < x_h$ are dragged inward past the sonic horizon, while waves
launched outside $x > x_h$ escape (`workbench/gravity.py::simulate_1d_sonic_horizon`).

This equivalence is strictly kinematic: it governs how test perturbations propagate on a given background flow. It
does not constrain how the background metric itself responds to matter stress-energy. In a laboratory fluid or
Bose-Einstein condensate (BEC), the background is set by the Euler or Gross-Pitaevskii equations, whereas general
relativity links metric curvature to stress-energy through Einstein's nonlinear tensor field equations:

$$G_{\mu\nu} + \Lambda g_{\mu\nu} = \frac{8 \pi G}{c^4} T_{\mu\nu}$$

## 2. Static Acoustic Metrics Versus PPN Light Bending and Cassini

In the weak-field Parameterised Post-Newtonian (PPN) expansion around a spherical mass $M$ with Newtonian potential
$\Phi(r) = -G M / r$, isotropic spacetime curvature takes the form:

$$ds^2 = -\left(1 + \frac{2 \Phi}{c^2}\right) c^2 dt^2 + \left(1 - \frac{2 \gamma_{\text{PPN}} \Phi}{c^2}\right) (dx^2 + dy^2 + dz^2)$$

The dimensionless parameter $\gamma_{\text{PPN}}$ measures how much spatial curvature unit rest mass produces. A grazing
null ray with impact parameter $b$ is deflected by:

$$\Delta\theta(\gamma_{\text{PPN}}) = \left(\frac{1 + \gamma_{\text{PPN}}}{2}\right) \frac{4 G M}{b c^2}$$

Three cases separate general relativity cleanly from simple scalar or static acoustic models (`tests/test_gravity.py`):

1. **General relativity (massless spin-2, $\gamma_{\text{PPN}} = 1$):** spatial curvature equals temporal curvature,
   giving solar-limb deflection $\Delta\theta_{\text{GR}} = 4 G M_\odot / (R_\odot c^2) \approx 1.7512\text{ arcsec}$.
2. **Static acoustic metric ($ds^2 = -c(r)^2 dt^2 + d\mathbf{x}^2$, $\gamma_{\text{PPN}} = 0$):** only $g_{00}$ varies
   while spatial slices remain flat, producing exactly half the general-relativistic bending ($0.8756\text{ arcsec}$).
3. **Conformal scalar gravity (Nordström 1913, $g_{\mu\nu} = \Omega(x)^2 \eta_{\mu\nu}$, $\gamma_{\text{PPN}} = -1$):**
   null cones are conformally invariant, yielding zero light deflection ($0.0\text{ arcsec}$).

Radio Shapiro time-delay tracking of the Cassini spacecraft bounds $|\gamma_{\text{PPN}} - 1| \le 2.3 \times 10^{-5}$
(Bertotti, Iess & Tortora 2003), reinforced independently by VLBI solar deflection measurements
($|\gamma_{\text{PPN}} - 1| \le 1.2 \times 10^{-4}$; Lambert & Le Poncin-Lafitte 2011). Both static acoustic metrics
($|\gamma_{\text{PPN}} - 1| = 1.0$) and conformal scalar theories ($|\gamma_{\text{PPN}} - 1| = 2.0$) fail Cassini by
more than four orders of magnitude (`H03`).

## 3. BEC Backreaction, Spin-2 Polarizations, and GW170817

Even when fluid backreaction is computed directly in a quantum medium, Einstein dynamics do not appear automatically.
Stefano Finazzi, Stefano Liberati, and Lorenzo Sindoni (2012) analysed quasiparticle backreaction on a BEC background
governed by the Gross-Pitaevskii equation and found an effective modified scalar Poisson equation whose static
potential screens exponentially as a Yukawa law $-g_{\text{eff}} e^{-r/\xi} / r$ beyond the condensate healing length
$\xi$ (`workbench/gravity.py::bec_yukawa_potential`).

Two gravitational-wave observables sharpen this dynamical wall further (`H04`):

1. **Transverse-traceless spin-2 polarizations:** General relativity propagates exactly two transverse-traceless tensor
   polarization modes ($h_+$ and $h_\times$). Multi-detector LIGO/Virgo observations (GW170814, GW170817, GWTC-3)
   confirm pure tensor polarizations and strongly disfavour pure scalar (spin-0 breathing or longitudinal) modes.
   Acoustic perturbations of a scalar condensate supply zero spin-2 tensor polarizations.
2. **Universal tensor speed:** Coincident arrival of gravitational waves (GW170817) and gamma rays (GRB 170817A) from
   NGC 4993 pins the fractional speed difference between tensor gravity waves and photons to
   $-3 \times 10^{-15} \le (c_{\text{GW}} - c_\gamma)/c \le +7 \times 10^{-16}$ (Abbott et al. 2017), tying Wall 2 back
   to Wall 1's species-universality constraint.

## 4. Candidate Routes Toward Emergent Einstein Dynamics

Two prominent theoretical frameworks aim to derive $G_{\mu\nu} = 8\pi G T_{\mu\nu}$ from microscopic degrees of freedom
without starting from an elementary Einstein-Hilbert action:

1. **Sakharov induced gravity (Sakharov 1967; Visser 2002):** Integrating out one-loop quantum matter fluctuations on a
   fluctuating background metric generates an effective Einstein-Hilbert term $\int d^4x \sqrt{-g}\, R / (16\pi G)$
   with $G^{-1} \propto \Lambda_{\text{UV}}^2$. This route recovers spin-2 Einstein dynamics at low energy, yet it still
   assumes a free, diffeomorphism-invariant fluctuating metric $g_{\mu\nu}$ at the outset (which flat-lattice acoustic
   fluids lack) and generates a huge $\Lambda_{\text{UV}}^4$ vacuum-energy term requiring cancellation.
2. **Thermodynamic gravity (Jacobson 1995):** Requiring the Clausius relation $\delta Q = T dS$ across every local
   Rindler causal horizon, together with universal Bekenstein-Hawking area-law entropy $S = \eta A$ and Unruh
   temperature, yields Einstein's field equations as a macroscopic equation of state. This reframes gravity as
   collective thermodynamics, while leaving open which microscopic quantum substrate generates both exact local Lorentz
   invariance and universal area-law entanglement entropy without violating Wall 1 limits.

## References

- Abbott, B. P. et al. [LIGO Scientific, Virgo, Fermi-GBM, and INTEGRAL Collaborations] (2017). Gravitational waves and gamma-rays from a binary neutron star merger: GW170817 and GRB 170817A. *The Astrophysical Journal Letters*, 848, L13.
- Barceló, C., Liberati, S., & Visser, M. (2011). Analogue gravity. *Living Reviews in Relativity*, 14, 3.
- Bertotti, B., Iess, L., & Tortora, P. (2003). A test of general relativity using radio links with the Cassini spacecraft. *Nature*, 425, 374-376.
- Finazzi, S., Liberati, S., & Sindoni, L. (2012). Cosmological constant: A lesson from Bose-Einstein condensates. *Physical Review Letters*, 108, 071101.
- Jacobson, T. (1995). Thermodynamics of spacetime: The Einstein equation of state. *Physical Review Letters*, 75, 1260-1263.
- Lambert, S. B., & Le Poncin-Lafitte, C. (2011). Improved determination of $\gamma$ by VLBI. *Astronomy & Astrophysics*, 529, A70.
- Nordström, G. (1913). Zur Theorie der Gravitation vom Standpunkt des Relativitätsprinzips. *Annalen der Physik*, 347, 533-554.
- Sakharov, A. D. (1967). Vacuum quantum fluctuations in curved space and the theory of gravitation. *Soviet Physics Doklady*, 12, 1040-1041.
- Unruh, W. G. (1981). Experimental black-hole evaporation? *Physical Review Letters*, 46, 1351-1353.
- Visser, M. (2002). Sakharov's induced gravity: A modern perspective. *Modern Physics Letters A*, 17, 977-991.
