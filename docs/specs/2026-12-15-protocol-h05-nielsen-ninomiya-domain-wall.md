---
project: murmuration
status: active
date: 2026-12-15
---

# Research Protocol H05: Nielsen-Ninomiya Doubling Versus Kaplan Domain-Wall Fermions

## 1. Hypothesis Statement

A local, Hermitian, translation-invariant 1D or 3+1D lattice Dirac Hamiltonian with exact chiral symmetry generates
$2^d$ zero-energy poles across the Brillouin zone with zero net chirality ($\sum \chi_i = 0$), failing to isolate a
single Weyl species (`H05-naive-lattice`). Embedding the fermions in one extra dimension with a topological domain-wall
mass kink $m(s) = \pm m_0$ ($0 < m_0 < 2 r$) isolates a single exponentially localized chiral zero mode on each wall
(`H05-domain-wall`) while preserving bulk-boundary anomaly inflow for an anomaly-free Standard Model generation.

## 2. Observables and Quantitative Gates

1. **Doubler counting and net chirality (`workbench/fermions.py::naive_dirac_dispersion`):** verify $2^d$ poles in $d$
   dimensions and net chirality `0` on the naive 1D lattice (`NET_CHIRAL_INDEX` requires $\ge 1.0$).
2. **Domain-wall zero-mode decoupling (`workbench/fermions.py::kaplan_domain_wall_spectrum`):** verify exponential
   suppression of wall-antiwall splitting below $10^{-4}$ by $N_5 = 36$ and spatial peak-to-bulk localization $> 5$.
3. **Chiral index (`workbench/fermions.py::domain_wall_chiral_index`):** verify that the zero-mode chirality on one wall
   equals the bulk Chern-number difference, with controls for no kink, a reversed kink and masses outside the window.
4. **Hypercharge anomaly cancellation (`workbench/fermions.py::check_u1y_cubic_anomaly`):** verify
   $|\operatorname{Tr}[Y^3]| \le 10^{-12}$ for one Standard Model left-handed Weyl generation.

## 3. Pass/Fail Interpretation

`H05-naive-lattice` fails `NET_CHIRAL_INDEX`, confirming the Nielsen-Ninomiya obstruction. `H05-domain-wall` passes both
`NET_CHIRAL_INDEX` and `CHIRAL_GAUGE_ANOMALY_U1Y3`, consistent with higher-dimensional anomaly inflow as a
route to low-energy chiral gauge fermions. The index is calculated in a
2+1D bulk with a 1+1D wall and free fermions, not in the full 4+1D construction.
