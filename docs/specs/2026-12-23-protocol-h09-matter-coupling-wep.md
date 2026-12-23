---
project: murmuration
status: active
date: 2026-12-23
---

# Research Protocol H09: Matter Coupling, Speed Universality, and the Equivalence Principle

The gates and expected outcomes below are fixed before any H09 code is written. A change after the first result must be
recorded in section 7 with its reason.

## 1. Question and Hypotheses

`H08` established that a traceless vector-charge rank-2 $\mathrm{U}(1)$ gauge theory (`M2`) produces exactly two gapless
spin-2 modes with no extra polarizations and no fine-tuning of a critical coupling. However, `H08` never coupled the
emergent spin-2 field to matter. `H09` tests the three minimum requirements any emergent graviton must satisfy once
coupled to Wall 1 matter (photons and fermions):

1. **Monopole $1/r$ attraction:** Static mass densities $T_{00}$ must attract via a $1/r$ Newtonian potential, not a
   confining fracton potential or a dipole-only force.
2. **Weak Equivalence Principle (WEP):** Free-fall acceleration must be independent of test-mass composition to within
   MICROSCOPE precision.
3. **Speed universality (`GW170817_SPEED`):** Tensor gravitational waves and photons must share a single limiting speed
   to within $\sim 10^{-15}$.

## 2. Models Tested

1. **M1-matter (scalar-charge rank-2 coupled to monopole charge $\rho = T_{00}$):**
   Gauss law $\partial_i \partial_j E_{ij} = \rho$ yields $\tilde{E}(\mathbf{k}) \propto 1/k^2$ and static interaction
   potential $V(r) \propto \int d^3k\, e^{i\mathbf{k}\cdot\mathbf{r}} / k^4$.
   - *Hypothesis:* Confining ($V(r) \propto +r$) or dipole-subdominant in 3D, failing Newtonian $1/r$ gravity.
2. **M2-matter (spatial vector-charge rank-2 coupled to momentum density $\rho_j = T_{0j}$):**
   Gauss law $\partial_i E_{ij} = \rho_j$ produces a $1/r$ potential between *currents/momenta*, not static rest masses
   ($T_{00} = m c^2 \delta(\mathbf{r})$, $T_{0j} = 0$).
   - *Hypothesis:* Zero static attraction between rest masses without an additional $h_{00}$ scalar sector.
3. **Linearized GR control (`h_00, h_0i, h_ij` with universal coupling $\kappa T_{\mu\nu}$):**
   Full Lorentz-covariant coupling yields $V(r) = -GM_1M_2/r$, $\gamma_{\text{PPN}} = 1$, exact $\eta = 0$, and
   $c_{\text{GW}} = c_\gamma$ (`reference` basis — Lorentz invariance and universal coupling are put in).
4. **Non-universal emergent matter coupling (`delta_c` / `delta_g`):**
   Separate UV lattice speeds or coupling constants $(g_1, g_2)$ between two species (e.g. photon vs matter, or two
   compositions matching MICROSCOPE's Ti/Pt test masses with baryon/lepton fraction differences), evolved from $E_{\text{Pl}}$
   to IR scales using `H02`'s weak-QED RG factor or direct bare splitting.

## 3. Empirical Bounds and Quantitative Gates

**New bound to register before implementation:**

- **`WEP_MICROSCOPE_ETA`:** Upper bound on the Eötvös parameter $\lvert\eta(\text{Ti, Pt})\rvert = 2\lvert a_{\text{Ti}} - a_{\text{Pt}}\rvert / (a_{\text{Ti}} + a_{\text{Pt}})$.
  Source: Touboul et al. (2022), *Phys. Rev. Lett.* 129, 121102 — final result
  $\eta(\text{Ti, Pt}) = [-1.5 \pm 2.3\,(\text{stat}) \pm 1.5\,(\text{syst})] \times 10^{-15}$. Combining statistical and
  systematic errors in quadrature ($\sigma_{\text{comb}} = 2.75\times 10^{-15}$) gives a conservative $2\sigma$ upper
  limit on $|\eta|$ of **$7.0 \times 10^{-15}$**.

| Gate | Criterion | Basis if scored | Expected |
| --- | --- | --- | --- |
| **M-G1 Potential scaling** | Static interaction between rest masses scales as $V(r) \propto r^{p}$ with $p = -1.00 \pm 0.05$ | derived | `M1` **fail** (confining fracton scaling); `M2` **fail** (no monopole $T_{00}$ charge); GR control **pass** |
| **M-G2 `GW170817_SPEED`** | $\lvert c_{\text{GW}} - c_\gamma \rvert / c \le 3.0\times 10^{-15}$ | derived (generic) / assumed (matched bare speeds) | Fails for generic mismatched bare speeds; passes only if universal speed is enforced |
| **M-G3 `WEP_MICROSCOPE_ETA`** | $\lvert\eta\rvert \le 7.0\times 10^{-15}$ | derived (with stated species fraction) | Fails unless coupling universality matches to $\sim 10^{-14}$–$10^{-15}$ |
| **M-G4 `CASSINI_PPN_GAMMA`** | $\lvert\gamma_{\text{PPN}} - 1\rvert \le 2.3\times 10^{-5}$ once $h_{00}$ is added | derived / reference | Passes only when $h_{00}$ and $h_{ij}$ couple to $T_{00}$ and $T_{ij}$ with exact GR weight |

## 4. Controls and Diagnostics (ADR 0002)

- **Exact invariant primary view:** $(p_{\text{pot}}, \gamma_{\text{PPN}})$ plane showing Newtonian $1/r$ vs confining
  $r$ vs Yukawa (`H04`) vs Nordström (`H03`).
- **Companion residual panel:** Log-log fractional residual $\lvert V_{\text{lattice}}(r) / V_{\text{analytic}}(r) - 1\rvert$
  across lattice sizes $L = 16, 24, 32, 48$ to distinguish finite-size artifacts from true scaling.

## 5. Interpretation Fixed in Advance

| Outcome | Conclusion |
| --- | --- |
| M-G1 fails for `M1` and `M2` | Pure spatial rank-2 gauge theories (`H08`) do not mediate Newtonian rest-mass gravity without an extra $h_{00}$ sector tied to $h_{ij}$ |
| M-G2 and M-G3 fail without tuned/universal couplings | Even if a spin-2 mode emerges, Wall 1's species-universality problem reappears inside gravity at the $10^{-15}$ level |
| M-G1–M-G4 all pass without assuming universal coupling | Unexpected; check for hidden symmetry or put-in covariance before accepting |

## 6. Relation to Prior Protocols

Directly closes the `open` `GW170817_SPEED` gap left by `H07-B` and ties Wall 2's spin-2 candidates back to Wall 1's
RG universality constraint (`H02`).

## 7. Changes After First Result

1. **Plot `12` layout vs Section 4:** Replaced the proposed $(p_{\text{pot}}, \gamma_{\text{PPN}})$ scatter plane with
   normalized static potential scaling curves (`GR` $1/r$, `M1` confining, `M2` zero rest-mass coupling), a spatial
   fractional residual profile vs $r/a$ at $L = 48$ (separating the $r = 2a$ UV lattice-core error from the $r = 12a$
   IR periodic-box image rise), and the `WEP_MICROSCOPE_ETA` threshold curve $|\eta(\delta_g)|$.
2. **QED running fix (post-review audit):** Changed `GW170817_SPEED` running from electron–photon `2*alpha/pi` down to
   `100 Hz` (`0.0649`) to the photon self-energy term `2*alpha/(3*pi)` frozen at $m_e = 0.511\text{ MeV}$ (`0.0923`),
   because gravitons are electrically neutral and electrons decouple below $m_e$. Also scored `M-G1` directly via
   `NEWTONIAN_POTENTIAL_INDEX`.

## References

- Abbott, B. P. et al. (2017). GW170817 and GRB 170817A. *ApJL*, 848, L13.
- Bertotti, B., Iess, L., & Tortora, P. (2003). Cassini Shapiro time delay. *Nature*, 425, 374–376.
- Pretko, M. (2017). Subdimensional particle structure of higher rank $U(1)$ spin liquids. *PRB*, 95, 115139.
- Touboul, P. et al. [MICROSCOPE Collaboration] (2022). Final results of the test of the equivalence principle. *PRL*, 129, 121102.
