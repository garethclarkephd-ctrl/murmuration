---
project: murmuration
status: active
date: 2026-12-15
---

# Research Protocol H06: Yukawa Mirror Fermions Versus Symmetric Mass Generation

## 1. Hypothesis Statement

In 3+1D lattice constructions without an extra dimension, removing doublers by giving mirror fermions mass via
electroweak Higgs Yukawa couplings adds $4$ chiral doublets per mirror generation, or $12$ for three generations, yielding $\Delta S = 12 / (6\pi)
\approx 0.6366$ (`H06-yukawa-mirror`). That violates the PDG 2024 free-$U$ oblique bound `EW_OBLIQUE_S`
($\Delta S \le 0.23$) and light-neutrino $Z$-pole bounds (`Z_POLE_N_NU`). By contrast, non-perturbative Symmetric Mass
Generation (SMG) above a
critical multi-fermion coupling $g > g_c$ gaps an anomaly-free $8$-Majorana / $16$-Weyl mirror multiplet without
electroweak symmetry breaking (`H06-smg-gap`), leaving $\Delta S = 0$ and $\Delta N_\nu = 0$.

## 2. Observables and Quantitative Gates

1. **Yukawa mirror oblique $S$ (`workbench/fermions.py::evaluate_yukawa_mirror_oblique_s`):** verify three
   mirror generations ($12$ doublets) give $\Delta S = 12 / (6\pi) \approx 0.6366 > 0.23$, and one ($4$ doublets) gives
   $4 / (6\pi) \approx 0.2122$ (marginally below $0.23$).
2. **SMG gap threshold (`workbench/fermions.py::smg_fidkowski_kitaev_gap`):** verify $\Delta_{\text{SMG}} = 0$ for
   $g \le g_c$ and $\Delta_{\text{SMG}} > 0$ with $\Delta S = 0$, $\Delta N_\nu = 0$ for $g > g_c$ and $N_f \equiv 0
   \pmod 8$.
3. **Electroweak scoring (`workbench/scoring.py::run_all_scores`):** score `H06-yukawa-mirror` and `H06-smg-gap` against
   `EW_OBLIQUE_S`, `Z_POLE_N_NU`, and `NET_CHIRAL_INDEX` in `research/falsification-matrix.md`.

## 3. Pass/Fail Interpretation

Falsifying `H06-yukawa-mirror` by $2.77\times$ on PDG 2024 free-$U$ `EW_OBLIQUE_S` rules out perturbative Higgs-coupled
mirror fermions. `H06-smg-gap` passes all three gates only on assumed values: the effective threshold model sets
$\Delta S$, $\Delta N_\nu$ and the chiral index by hand. SMG remains a candidate 3+1D mechanism until a
non-perturbative lattice calculation supplies them.
