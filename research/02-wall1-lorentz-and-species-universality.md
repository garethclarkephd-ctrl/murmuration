---
project: murmuration
status: active
date: 2026-12-09
---

# Baseline Brief 02: Wall 1 — Lattice Dispersion, Vacuum Cherenkov Bounds, and RG Velocity Unification

## 1. Discrete Coupled-Lattice Dispersion and Parity Protection

A 1D nearest-neighbour harmonic chain with lattice spacing $a$ and uniform long-wavelength propagation speed $c_s$
obeys:

$$\ddot{u}_i = \frac{c_s^2}{a^2} (u_{i+1} - 2 u_i + u_{i-1})$$

Substituting a plane wave $u_j(t) = e^{i(k j a - \omega t)}$ yields the exact dispersion relation:

$$\omega(k) = \frac{2 c_s}{a} \left|\sin\left(\frac{k a}{2}\right)\right| = c_s |k| \left(1 - \frac{(k a)^2}{24} + O((k a)^4)\right)$$

Two consequences follow directly from this expansion and are verified numerically in `tests/test_lattice.py`:

1. **Emergent relativistic cone at long wavelengths:** For $k a \ll 1$, both phase velocity $v_p = \omega / k$ and group
   velocity $v_g = d\omega / dk = c_s \cos(k a / 2)$ converge to $c_s$. A 2D lattice driven through two slits therefore
   reproduces standard continuum interference fringes with spacing $\Delta y = \lambda L / d$.
2. **Parity suppression of linear Lorentz violation:** Because the nearest-neighbour lattice is invariant under spatial
   inversion ($k \to -k$), the dispersion relation is an even function of $k$. The leading linear ($n = 1$)
   Lorentz-invariance violation term vanishes identically, leaving a quadratic ($n = 2$) correction suppressed by
   $(k a)^2 / 24$.

Astrophysical gamma-ray burst time-of-flight studies, notably the LHAASO analysis of GRB 221009A (Cao et al.
2024), constrain linear photon dispersion scales to $E_{\text{QG},1} > 10\, E_{\text{Pl}} \approx 1.22 \times
10^{20}\text{ GeV}$ (with cosmology-independent multi-GRB bounds above $1.5 \times 10^{15}\text{ GeV}$), whereas
the quadratic bound is $E_{\text{QG},2} > 6 \times 10^{-8}\, E_{\text{Pl}} \approx 7.3 \times 10^{11}\text{ GeV}$. In the
same convention, $E^2 = p^2 c^2 [1 - (E / E_{\text{QG},2})^2]$, a parity-symmetric lattice with spacing
$a = \ell_{\text{Pl}}$ has $E_{\text{QG},2} = \sqrt{12}\, E_{\text{Pl}}$. It therefore survives current photon
time-of-flight limits by more than seven orders of magnitude in energy (`H01`).

## 2. Kinematic Acoustic Curvature Without a Gravitational Singularity

When local coupling stiffness varies smoothly across a 2D lattice as $c(x, y) = c_0 (1 - \epsilon \exp(-r^2 / 2 w^2))$,
the self-adjoint discrete wave equation

$$\ddot{u}_{i,j} = \frac{1}{a^2} \left( c_{i+1/2,j}^2 (u_{i+1,j} - u_{i,j}) - c_{i-1/2,j}^2 (u_{i,j} - u_{i-1,j}) + c_{i,j+1/2}^2 (u_{i,j+1} - u_{i,j}) - c_{i,j-1/2}^2 (u_{i,j} - u_{i,j-1}) \right)$$

conserves discrete mechanical energy while steering high-frequency wavepackets along null geodesics of the effective
acoustic metric $ds^2 = -c(x, y)^2 dt^2 + dx^2 + dy^2$. Regions of reduced wave speed refract passing wavepackets inward
like a gravitational lens. That refraction produces kinematic curvature with zero spacetime singularity
(`workbench/lattice.py`).

## 3. Species-Universal Limiting Speed and Vacuum Cherenkov Bounds

In a generic condensed-matter medium, distinct quasiparticle branches propagate at distinct limiting speeds. Suppose an
emergent electron branch has maximum attainable speed $c_e$ and an emergent photon branch has speed $c_\gamma$, with
fractional mismatch $\delta_{e\gamma} = (c_e - c_\gamma) / c$.

If $c_e > c_\gamma$, an ultrarelativistic electron of energy $E \gg m_e c^2$ reaches group velocity

$$v_e \approx c_e \left(1 - \frac{m_e^2 c_e^4}{2 E^2}\right)$$

Once $v_e > c_\gamma$, vacuum Cherenkov radiation ($e \to e + \gamma$) becomes kinematically allowed and drains electron
energy almost instantaneously. The threshold opens when:

$$\delta_{e\gamma} = \frac{c_e - c_\gamma}{c} > \frac{m_e^2 c^4}{2 E^2}$$

Using $m_e c^2 = 0.51099895\text{ MeV}$ and LHAASO's detection of $1.4\text{ PeV}$ ($1.4 \times 10^6\text{ GeV}$) gamma
rays from the Crab Nebula (LHAASO Collaboration 2021; Li & Ma 2022), parent electrons must reach at least $1.4\text{ PeV}$
without catastrophic Cherenkov losses, bounding:

$$\delta_{e\gamma} \le \frac{(5.1099895 \times 10^{-4}\text{ GeV})^2}{2 (1.4 \times 10^6\text{ GeV})^2} \approx 6.66 \times 10^{-20}$$

This tightens prior LEP synchrotron limits ($|\delta_{e\gamma}| < 5 \times 10^{-15}$; Altschul 2009) by more than
four orders of magnitude.

## 4. The Chadha-Nielsen Renormalisation-Group Bottleneck

Chadha and Nielsen (1983) showed that gauge interactions pull mismatched species velocities toward a shared infrared
fixed point under renormalisation-group (RG) flow:

$$\mu \frac{d \delta_{e\gamma}}{d \mu} = \gamma \, \delta_{e\gamma} \implies \delta_{e\gamma}(\mu) = \delta_{e\gamma}(\Lambda) \left(\frac{\mu}{\Lambda}\right)^{\gamma}$$

In weakly coupled QED with one charged Dirac fermion, linearising the one-loop speed equations of Anber & Donoghue (2011,
Eq. 33) gives $\gamma_{\text{QED}} = 2 \alpha_{\text{EM}} / \pi \approx 4.65 \times 10^{-3}$: $4\alpha/3\pi$ from the
electron speed and $2\alpha/3\pi$ from the photon speed. Running from $\Lambda = E_{\text{Pl}} = 1.22 \times 10^{19}\text{ GeV}$ down to $\mu =
1.4 \times 10^6\text{ GeV}$ spans a ratio $\mu / \Lambda \approx 1.15 \times 10^{-13}$, yielding:

$$\left(\frac{\mu}{\Lambda}\right)^{\gamma_{\text{QED}}} \approx 0.871$$

Weak QED running therefore reduces an $O(0.1)$ UV speed split by only $12.9\%$, missing the Crab Nebula bound by over
eighteen orders of magnitude. Suppressing $\delta_{\text{UV}} = 0.1$ below
$6.66 \times 10^{-20}$ over those thirteen decades requires an anomalous dimension of at least $\gamma \approx 1.405$
(`tests/test_rg_flow.py`), pointing either to strongly coupled UV dynamics or to a microscopic symmetry that locks
$c_e = c_\gamma$ directly at the UV cutoff (`H02`).

## References

- Altschul, B. (2009). Bounding isotropic Lorentz violation using synchrotron losses at LEP. *Physical Review D*, 80, 091901(R).
- Anber, M. M., & Donoghue, J. F. (2011). Emergence of a universal limiting speed. *Physical Review D*, 83, 105027.
- Cao, Z. et al. [LHAASO Collaboration] (2024). Stringent tests of Lorentz invariance violation from LHAASO observations of GRB 221009A. *Physical Review Letters*, 133, 071501.
- Chadha, S., & Nielsen, H. B. (1983). Lorentz invariance as a low energy phenomenon. *Nuclear Physics B*, 217, 125-144.
- LHAASO Collaboration (2021). Peta-electron volt gamma-ray emission from the Crab Nebula. *Science*, 373, 425-430.
- Li, H., & Ma, B.-Q. (2022). Testing Lorentz invariance violation with LHAASO observations of Crab Nebula. *Astroparticle Physics*, 142, 102725.
