---
project: murmuration
status: active
date: 2026-12-23
---

# Research Protocol H10: Non-Cubic, Icosahedral, and Disordered Rank-2 Gauge Geometries

The gates and expected outcomes below are fixed before any H10 code is written. A change after the first result must be
recorded in section 7 with its reason.

## 1. Question and Hypotheses

`H08` proved that a cubic lattice ($O_h$) splits a traceless spin-2 graviton into $E_g$ ($h_+$) and $T_{2g}$ ($h_\times$),
producing $O(1)$ linear birefringence ($34.3\%$ at $j_E/j_T = 2$) even when Gauss laws protect gaplessness and exact
polarization count. A natural objection is: **was that failure just an artifact of choosing a simple cubic lattice?**

Group theory predicts a sharper, non-obvious answer across 3D point groups (verified via exact Wigner-$D$ Reynolds
projection and $\mathrm{SO}(3)$ character branching before writing this spec):

| Point group | $|G|$ | Independent quadratic spin-2 stiffnesses | First anisotropic $\ell$ invariant | Consequence |
| --- | --- | --- | --- | --- |
| **Cubic $O$** (SC, FCC, BCC) | 24 | **2** ($E_g \oplus T_{2g}$) | $\ell = 4$ | Splits both stiffnesses and leading gradient terms |
| **Tetrahedral $T$** | 12 | **2** ($E \oplus T$) | $\ell = 4$ | Splits just like cubic |
| **Hexagonal $D_6$** | 12 | **3** ($A_1 \oplus E_1 \oplus E_2$) | $\ell = 2, 4$ | Splits even more strongly |
| **Icosahedral $I$** (quasicrystal / dodecahedral bonds) | 60 | **1** (irreducible $H_g$) | **$\ell = 6$** | **Forces exact isotropy through $\ell = 4$!** |

- **Hypothesis A (crystalline lattices):** Switching from simple cubic to FCC, BCC, tetrahedral, or hexagonal does
  *not* fix birefringence. Only **icosahedral symmetry ($I_h$)** keeps the 5D spin-2 representation irreducible and
  eliminates $\ell = 4$ invariants.
- **Hypothesis B (`M1` vs `M2` under icosahedral symmetry):** Because the first $I_h$ anisotropy appears at $\ell = 6$,
  a linear $k^2 h^2$ operator (`M1`-type) becomes **isotropic at leading order**, with birefringence suppressed by
  $(k a)^2$; whereas a 4-derivative $k^4 h^2$ operator (`M2`-type double curl) can feel $\ell = 6$ anisotropy at
  **leading order** $k^4$!
- **Hypothesis C (disordered / random 3D bond networks):** Randomizing bond orientations averages out mean $E_g - T_{2g}$
  splitting as $O(1/\sqrt{N_{\text{bonds}}})$, but trades coherent birefringence for **sample-to-sample variance and
  diffusive/Rayleigh scattering attenuation**.

## 2. Models and Test Design

1. **Exact point-group invariant audit:** Compute the Reynolds projector onto $\mathrm{Sym}^2(\mathbb{R}^5)$ and
   $\ell = 0, 2, 4, 6$ trivial-irrep multiplicities for $O$, $T$, $D_6$, $I$, and $\mathrm{SO}(3)$.
2. **Symmetric-bond rank-2 stiffness matrices:** Construct explicit bond-direction tensors
   $T_{ijkl} = \sum_{\hat{\mathbf{b}} \in \mathcal{B}} w_{\hat{\mathbf{b}}} \hat{b}_i \hat{b}_j \hat{b}_k \hat{b}_l$
   for SC, FCC, BCC, tetrahedral, hexagonal, **icosahedral** (12 vertices / 6 axes of a regular icosahedron), and
   **isotropic random** bond shells ($N_{\text{bonds}} \in \{12, 32, 128, 512, 2048\}$ across 64 seeds), and evaluate
   the resulting direction-dependent tensor speed splitting $\lvert c_+(\hat{\mathbf{k}}) - c_\times(\hat{\mathbf{k}})\rvert / \bar{c}$
   on a spherical Fibonacci grid over $S^2$.
3. **Higher-order $\ell = 6$ test:** Construct the explicit 6th-rank icosahedral bond tensor
   $T^{(6)}_{ijklmn} = \sum_{\hat{\mathbf{b}} \in I} \hat{b}_i\hat{b}_j\hat{b}_k\hat{b}_l\hat{b}_m\hat{b}_n$ to
   measure the exact leading $\ell = 6$ birefringence entering $k^4 h^2$ (`M2`) vs $(ka)^2$-suppressed `M1`.

## 3. Quantitative Gates

| Gate | Criterion | Basis if scored | Expected |
| --- | --- | --- | --- |
| **G10-1 Point-group stiffness count** | Number of independent quadratic spin-2 stiffnesses equals `1` (forced isotropic) | derived | SC/FCC/BCC/T **fail** (`2`); $D_6$ **fail** (`3`); **$I$ pass (`1`)** |
| **G10-2 `GW_LINEAR_BIREFRINGENCE` (leading $k^2$)** | Max $\lvert c_+ - c_\times \rvert / \bar{c}$ over $S^2$ $\le 10^{-15}$ | derived | SC/FCC/BCC/T/$D_6$ **fail** ($O(1)$); **$I$ pass** (zero to machine precision!) |
| **G10-3 Leading $k^4$ ($\ell = 6$) anisotropy** | Max fractional split over $S^2$ for 6th-rank bond tensor $\le 10^{-15}$ | derived | **$I$ fails** at $\ell = 6$ (shows even $I_h$ breaks isotropy at higher order) |
| **G10-4 Random-network convergence** | Ensemble mean split decays as $N_{\text{bonds}}^{-1/2}$, while residual scattering variance stays nonzero at finite $N$ | derived | **pass** (confirms statistical averaging is not exact $\mathrm{SO}(3)$ symmetry) |

## 4. Diagnostics (ADR 0002)

- **Primary exact invariant view:** Side-by-side **Mollweide sky maps** of $\lvert c_+(\hat{\mathbf{k}}) - c_\times(\hat{\mathbf{k}})\rvert / \bar{c}$ over $S^2$ for cubic ($O$), hexagonal ($D_6$), and icosahedral ($I$, $\ell = 6$!).
- **Companion SVD / residual panel:** Spherical-harmonic ($\ell = 0, 2, 4, 6$) power spectrum of the stiffness tensor
  for each geometry plus log-log decay of random-network residual vs $N_{\text{bonds}}$ (comparing directly against the
  $N^{-1/2}$ reference slope).

## 5. Interpretation Fixed in Advance

| Outcome | Conclusion |
| --- | --- |
| $O, T, D_6$ fail G10-1/G10-2; $I$ passes G10-2 and fails G10-3 | Birefringence is not merely a cubic artifact; all standard periodic crystals fail at $\ell \le 4$. Icosahedral quasicrystals push anisotropy out to $\ell = 6$ (suppressed by $(ka)^2$ in `M1`, leading order in `M2`) |
| Random networks satisfy G10-4 with finite-sample variance | Disorder removes coherent lattice axes statistically, not exactly — scattering/dephasing replaces clean birefringence |
| $I$ fails G10-2 at $\ell = 4$ | Unexpected; check bond-shell normalization and Wigner-$D$ generator accuracy before accepting |

## 6. Relation to Published Work

Icosahedral symmetry as the unique finite 3D point group protecting rank-4 elasticity isotropy is a classic result
(cf. icosahedral quasicrystals); `H10` tests it quantitatively against rank-2 emergent graviton birefringence (`H08`)
and maps out the $\ell = 6$ limit. Note that periodic 3D lattices cannot host exact global $I_h$ symmetry — only
quasicrystals or non-periodic bond networks can.

## 7. Changes After First Result

1. **Index-counting correction (post-review audit):** Hypothesis B originally stated that $\ell = 6$ anisotropy would be
   $(ka)^2$-suppressed in linear $k^2 h^2$ (`M1`) operators. That is false in general: a two-derivative gradient term
   $k_m k_n h_{ij} h_{kl}$ is a **6-index** tensor ($\mathrm{Sym}^2(\ell=2)\otimes\mathrm{Sym}^2(\ell=1)\supset
   (4\otimes 2)\ni \ell=6$), so an $I_h$-invariant bond-weighted $O(k^2 h^2)$ operator splits $c_+ \neq c_\times$ at
   **leading order** $O(k^2)$ (`max = 1.87`). Only the 4-index local stiffness tensor ($E_{ij}E_{kl}$ / $B_{ij}B_{kl}$)
   with a continuum-isotropic curl is forced isotropic by $I_h$ (`7.60e-16`).
2. **Single-shell note:** Nearest-neighbour zero modes inflate `SC`/`BCC`/`tet` max splits to `1.87–2.00` (with
   `BCC` = `tet` by inversion symmetry); `hexagonal` is exact degenerate along `[001]`.

## References

- Xu, C. (2006). Novel algebraic boson liquid phase with soft graviton excitations. *PRB*, 74, 224433.
- Gu, Z.-C., & Wen, X.-G. (2012). Emergence of helicity $\pm 2$ modes (gravitons) from qubit models. *Nucl. Phys. B*, 863, 90–129.
