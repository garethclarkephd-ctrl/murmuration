---
project: murmuration
status: active
date: 2026-12-23
---

# Research Protocol H08: Rank-2 Emergent Gauge Symmetry, Cubic Birefringence, and Pinch Points

The gates and expected outcomes below are fixed before any H08 code is written. A change after the first result must be
recorded in section 7 with its reason.

## 1. Question and Hypotheses

H07 Part B showed that an attractive spin-2 interaction in flat-lattice scalar matter fails every emergence gate because
it lacks a protecting gauge constraint: all five symmetric-traceless components propagate, $T_{2g}$ and $E_g$ split by
$3.33\times$, detuning opens an $O(0.7\,m)$ gap or tachyons, and a zone-boundary instability at $\mathbf{q} = (0, 0, \pi)$
condenses first.

H08 tests the natural follow-on: **quadratic rank-2 symmetric-tensor $\mathrm{U}(1)$ gauge theories on a 3D cubic
lattice**, representing the Gauss-law-protected sector of qubit/tensor-liquid models (Xu 2006; Gu & Wen 2012;
Rasmussen, You & Xu 2016; Prem et al. 2018). The central hypothesis is a sharp contrast with spin-1 emergent photons:

- **Gauss-law protection works** for gaplessness and uniform-vacuum stability (no fine-tuning, no $\mathbf{q} = (0,0,\pi)$
  tachyon), and leaves a sharp **pinch-point** signature in the equal-time electric-tensor structure factor $S(\mathbf{q})$.
- **Cubic symmetry does not protect spin-2 isotropy.** For a spin-1 photon, both polarizations sit in one 3D cubic irrep
  ($T_1$), forcing $c_1 = c_2$. For a spin-2 graviton, the two transverse-traceless polarizations along $[001]$ split into
  **two distinct cubic irreps**: $h_+ = e^1 \in E_g$ and $h_\times = e^3 \in T_{2g}$. Without an extra symmetry equating
  $E_g$ and $T_{2g}$ stiffnesses, the theory exhibits **order-unity gravitational-wave birefringence** ($c_+ \neq c_\times$)
  even when the mode is gapless and stable.

## 2. Models and Exact Symmetry Structure

All three models live on a periodic 3D cubic spatial lattice ($a = 1$, size $L^3$) in continuous time with canonical
symmetric tensor variables $[h_{ij}(\mathbf{r}), E_{kl}(\mathbf{r}')] = i\delta_{\mathbf{r}\mathbf{r}'}\frac{1}{2}(\delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk})$,
projected onto the five Frobenius-orthonormal symmetric-traceless basis matrices $e^a$ from H07
($E_g$: $e^1, e^2$; $T_{2g}$: $e^3, e^4, e^5$; plus the trace $e^0 = \mathbb{I}_3/\sqrt{3}$ where unconstrained).

The general $O_h$-symmetric quadratic Hamiltonian is:

$$H = \frac{1}{2} \sum_{\mathbf{k}} \left[ u_E |E_E(\mathbf{k})|^2 + u_T |E_T(\mathbf{k})|^2 + j_E |B_E(\mathbf{k})|^2 + j_T |B_T(\mathbf{k})|^2 \right]$$

with positive electric couplings $(u_E, u_T)$ and magnetic stiffnesses $(j_E, j_T)$.

| Model | Gauss law & trace | Gauge symmetry | Magnetic field $B_{ij}$ | Polarizations along $[001]$ |
| --- | --- | --- | --- | --- |
| **M0 — Spin-1 control** (compact $\mathrm{U}(1)$ photon) | $\partial_i E_i = 0$ | $\delta A_i = \partial_i \lambda$ | $B_i = \epsilon_{ijk}\partial_j A_k$ | $2$ (both in $T_1$; $c_1 = c_2$ forced) |
| **M1 — Scalar-charge rank-2 $\mathrm{U}(1)$** (traceless) | $\partial_i \partial_j E_{ij} = 0$, $\operatorname{Tr}(E) = 0$ | $\delta h_{ij} = \partial_i \partial_j \lambda + \psi\,\delta_{ij}$ | $B_{(ij)} = \frac{1}{2}(\epsilon_{ikl}\partial_k h_{lj} + \epsilon_{jkl}\partial_k h_{li})$ | $4$ (helicity $\pm 2$ and $\pm 1$) |
| **M2 — Vector-charge traceless rank-2 $\mathrm{U}(1)$** (Xu 2006 / linearized-diff core) | $\partial_i E_{ij} = 0$, $\operatorname{Tr}(E) = 0$ | $\delta h_{ij} = \frac{1}{2}(\partial_i \xi_j + \partial_j \xi_i)$ | $G_{ij} = \epsilon_{ikl}\epsilon_{jmn}\partial_k \partial_m h_{ln}$ | $2$ ($h_+ \in E_g$, $h_\times \in T_{2g}$) |

**Continuum $[001]$ birefringence predictions (to be verified on the lattice):**

- **M1 (first-order curl swaps $E_g \leftrightarrow T_{2g}$):** Along $\mathbf{k} = (0,0,k)$, $B(e^1) = +ik\,e^3$ and
  $B(e^3) = -ik\,e^1$, yielding linear dispersion ($\omega \propto k$) with
  $$\omega_+(k) = \sqrt{u_E j_T}\, k, \qquad \omega_\times(k) = \sqrt{u_T j_E}\, k, \qquad \frac{c_+}{c_\times} = \sqrt{\frac{u_E j_T}{u_T j_E}}.$$
  Thus M1 propagates without birefringence only when $u_E j_T = u_T j_E$. Using the **symmetrized** curl
  $B_{(ij)} = \frac{1}{2}(\epsilon_{ikl}\partial_k h_{lj} + \epsilon_{jkl}\partial_k h_{li})$ is forced by exact gauge
  invariance under the trace shift $\delta h_{ij} = \psi\,\delta_{ij}$ conjugate to $\operatorname{Tr}(E) = 0$: the
  unsymmetrized curl picks up a purely antisymmetric remainder ($\propto \epsilon_{ikj} k_k \psi \neq 0$), whereas
  $B_{(ij)}$ annihilates both $\partial_i\partial_j\lambda$ and $\psi\,\delta_{ij}$ identically. Symmetrizing leaves
  the helicity-$\pm 2$ speeds unchanged ($\omega^2/k^2 = 1$) in the isotropic case and along $[001]$, and halves
  $\omega^2/k^2$ for the helicity-$\pm 1$ pair ($0.5 \to 0.25$).
- **M2 (double curl preserves $E_g$ and $T_{2g}$):** Along $\mathbf{k} = (0,0,k)$, $G(e^1) = +k^2 e^1$ and
  $G(e^3) = +k^2 e^3$, yielding quadratic dispersion ($\omega \propto k^2$) with
  $$\omega_+(k) = \sqrt{u_E j_E}\, k^2, \qquad \omega_\times(k) = \sqrt{u_T j_T}\, k^2, \qquad \frac{\omega_+}{\omega_\times} = \sqrt{\frac{u_E j_E}{u_T j_T}}.$$
- **M3 — Gu–Wen (2012) L-type literature benchmark:** Semiclassical linearized-diffeomorphism qubit model with
  3-derivative flux coupling giving gapless helicity $\pm 2$ modes and **$\omega \propto k^3$** (reported analytically;
  not simulated as a microscopic spin Hamiltonian here). Their **N-type** model is reported as a candidate for linear
  dispersion ($\omega \propto k$), explicitly flagged by the authors as requiring more reliable numerical confirmation;
  it stays `open` pending a microscopic solver.

## 3. Discretization, Inputs, and Controls

- **Spatial derivatives:** Use symmetric lattice momenta $\tilde{k}_i = 2\sin(k_i/2)$ (standard nearest-neighbour
  forward/backward curl pair on the staggered/Yee cubic lattice) so no spurious central-difference doubling enters the
  Gauss law or magnetic operator.
- **Parameter sweep (un-tuned anisotropy):** Report two fixed coupling sets for M1 and M2:
  1. **Generic cubic** ($u_E/u_T = 1.0$, $j_E/j_T = 2.0$ — representative $O(1)$ cubic lattice anisotropy, plus a
     wider sweep over $r \equiv j_E/j_T \in [0.5, 4.0]$ to map the birefringence curve).
  2. **Isotropic fine-tuned** ($u_E = u_T$, $j_E = j_T$) — explicitly labelled `assumed` because $O_h$ symmetry does not
     enforce equality between $E_g$ and $T_{2g}$ couplings.
- **Lattice sizes:** $L = 16, 24, 32, 48$; a gate counts only if the outcome agrees at $L = 32$ and $L = 48$.
- **Controls (not scored as emergence):**
  - M0 (spin-1 compact $\mathrm{U}(1)$ photon) with $u = 1, j = 1$ must yield exactly 2 gapless helicity-$\pm 1$ modes,
    $\omega \propto k$, **zero** birefringence under any $O_h$-symmetric coupling, and **two-fold** pinch points in
    $S_{ii}(\mathbf{q})$.
  - Switching off the Gauss-law projector in M1/M2 must restore the excluded helicity modes ($0$ and $\pm 1$), confirming
    the constraint is what removes them.

## 4. Quantitative Gates

| Gate | Criterion | Basis if scored | Expected (generic cubic) |
| --- | --- | --- | --- |
| **G1 Gaplessness & protection** | $\omega(\mathbf{0}) < 10^{-6}$ across all $r \in [0.5, 4.0]$ with no fine-tuning of a critical coupling | derived | **pass** (M0, M1, M2) |
| **G2 Polarization count** | Along $[100]$, exactly $2$ gapless helicity-$\pm 2$ modes and $0$ helicity $0, \pm 1$ modes | derived | M1 **fail** ($4$ modes: $\pm 2, \pm 1$); M2 **pass** ($2$ modes: $\pm 2$) |
| **G3 Dispersion exponent** | $\omega \propto |\mathbf{q}|^n$ with $n = 1.00 \pm 0.02$ along $[100]$, $[110]$, $[111]$ | derived | M1 **pass** ($n=1$); M2 **fail** ($n=2$); M3 **fail** ($n=3$) |
| **G4 Linear GW birefringence** | Fractional polarization split $\lvert \omega_+ - \omega_\times \rvert / \bar{\omega} \le \delta_{\text{biref}}$ along $[100]$ and $[110]$ | derived (generic) / assumed (if $r=1$) | M0 **pass** ($0$); M1 & M2 **fail** ($O(1)$ split for $r \neq 1$) |
| **G5 Pinch-point / Gauss-law signature** | Equal-time electric structure factor $S(\mathbf{q})$ satisfies the Gauss-law projector to machine precision ($< 10^{-12}$) and shows the predicted angular multipole around $\mathbf{q} = \mathbf{0}$ (2-fold for M0, 4-fold for M1, vector-transverse for M2) | derived | **pass** (M0, M1, M2) — tabletop diagnostic |
| **G6 Static stability** | All eigenvalues of the dynamical matrix are $\ge 0$ across the full $L^3$ Brillouin zone | derived | **pass** (M0, M1, M2) for all $u_a, j_a > 0$ |

**New empirical bound to register before implementation:**

- **`GW_LINEAR_BIREFRINGENCE`:** Upper bound on fractional velocity/phase birefringence $\lvert c_+ - c_\times \rvert / c$
  between the two tensor polarizations. Published GWTC-3 anisotropic/birefringent tests — Haegel et al. (2023),
  *Phys. Rev. D* 107, 064031 (`arXiv:2210.04481`) — bound dimension-5 CPT-odd SME operators $k^{(5)}_{(V)}$ to
  $\sim 10^{-15}\text{ m}$ (isotropic) and $\sim 10^{-13}\text{ m}$ (anisotropic), which constrain *circular* ($L/R$)
  $\propto k^3$ birefringence rather than a parity-even dimension-4 cubic-lattice $c_+ \neq c_\times$ speed split.
  Accordingly, we distinguish:
  1. **Order-unity lattice exclusion benchmark:** $10^{-15}$ (effective scale comparable to `GW170817_SPEED`, flagged
     explicitly as a benchmark rather than a direct Haegel et al. dimension-4 limit); and
  2. **Coherent phase-shift sensitivity note (reported, not scored as a published bound):** over a $D = 100\text{ Mpc}$
     ($3.26\times 10^8\text{ ly}$) baseline, an $8\%$ split separates $h_+$ and $h_\times$ by $\sim 2.6\times 10^7\text{ yr}$,
     and $\Delta\phi = 2\pi f (D/c)\,\Delta c/c \sim 1\text{ rad}$ at $100\text{ Hz}$ reaches $\Delta c/c \sim 1.5\times 10^{-19}$.
- **`GW_DISPERSION_INDEX`:** Broadband consistency with linear dispersion ($\omega \propto |\mathbf{q}|^n$,
  $n = 1.00 \pm 0.02$), grounded in LIGO–Virgo–KAGRA (2021), *Tests of General Relativity with GWTC-3*
  (`arXiv:2112.06861`), which constrains perturbations $E^2 = p^2 c^2 + A_\alpha p^\alpha c^\alpha$ for
  $\alpha \in [0, 4]$ ($\alpha \neq 2$, e.g. $m_g \le 1.27\times 10^{-23}\text{ eV}/c^2$ at 90% CL for $\alpha = 0$) and
  finds no frequency-dependent dispersion. Note explicitly that LVK's $\alpha$ indexes small *perturbations* around
  $E = pc$, whereas `M2` ($n = 2$) and `M3` ($n = 3$) replace the leading linear term altogether and are therefore
  excluded at order unity by GWTC-3 chirp phasing.

## 5. Experimental and Laboratory Confirmation Paths

Each gate maps onto either an astrophysical observation or a condensed-matter / quantum-simulator diagnostic:

- **G2 (`GW_EXTRA_POLARIZATIONS`):** Multi-detector LVK null streams and pulsar timing array angular correlations
  (Hellings–Downs vs non-tensor overlap reduction functions).
- **G3 (dispersion $n$):** Broadband GW chirp dephasing (LVK, future LISA); in the lab, dynamic structure factor
  $S(\mathbf{q}, \omega)$ via neutron scattering or quantum-simulator spectroscopy.
- **G4 (`GW_LINEAR_BIREFRINGENCE`):** Direction-dependent $h_+ / h_\times$ arrival-time or phase splitting in GW
  detector networks; in the lab, comparing $[100]$ $E_g$ and $T_{2g}$ mode velocities (direct analogue of the cubic
  crystal Zener anisotropy ratio $A = 2 c_{44} / (c_{11} - c_{12})$).
- **G5 (pinch-point structure factor):** Polarized neutron scattering in rank-2 $\mathrm{U}(1)$ spin-liquid candidates or
  snapshot imaging in programmable qubit/Rydberg/superconducting arrays — directly observing the Gauss-law constraint
  that `H07-B` lacked.

## 6. Interpretation Fixed in Advance

| Outcome | Conclusion |
| --- | --- |
| G1, G5, G6 pass; G2 fails in M1, passes in M2 | Emergent Gauss laws solve H07-B's protection and stability failures; **vector-charge traceless** symmetry is required to eliminate helicity $\pm 1$ |
| G3 fails for M2 ($n=2$) and M3 ($n=3$) | Standard quadratic vector-charge / L-type gauge models yield soft dispersion ($\omega \propto k^2$ or $k^3$) incompatible with linear GW propagation |
| G4 fails for generic $r \neq 1$ in M1 and M2 | Even with emergent rank-2 gauge protection, cubic lattices split $h_+ \in E_g$ and $h_\times \in T_{2g}$; avoiding $O(1)$ GW birefringence requires an extra mechanism restoring $\mathrm{SO}(3)$ isotropy |
| G1–G6 all pass with generic $r \neq 1$ | Unexpected; check for an accidental symmetry or error in the $E_g/T_{2g}$ stiffness matrix before accepting |

## 7. Changes After First Result

None (protocol not yet implemented).

## References

- Gu, Z.-C., & Wen, X.-G. (2012). Emergence of helicity $\pm 2$ modes (gravitons) from qubit models. *Nuclear Physics B*, 863, 90–129. arXiv:0907.1203.
- Haegel, L., O'Neal-Ault, K., Bailey, Q. G., Tasson, J. D., Bloom, M., & Shao, L. (2023). Search for anisotropic, birefringent spacetime-symmetry breaking in gravitational wave propagation from GWTC-3. *Physical Review D*, 107, 064031. arXiv:2210.04481.
- LIGO Scientific, Virgo, and KAGRA Collaborations (2021). Tests of General Relativity with GWTC-3. arXiv:2112.06861.
- Prem, A., Vijay, S., Chou, Y.-Z., Pretko, M., & Nandkishore, R. M. (2018). Pinch point singularities of tensor spin liquids. *Physical Review B*, 98, 165140.
- Rasmussen, A., You, Y.-Z., & Xu, C. (2016). Stable gapless Bose liquid phases without any symmetry. arXiv:1601.08235.
- Xu, C. (2006). Novel algebraic boson liquid phase with soft graviton excitations. *Physical Review B*, 74, 224433. arXiv:cond-mat/0602443.
