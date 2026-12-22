---
project: murmuration
status: active
date: 2026-12-09
---

# Research Protocol H03: Static Acoustic and Scalar Metrics Versus Cassini PPN Light Bending

## 1. Hypothesis Statement

A static inhomogeneous-speed acoustic metric $ds^2 = -c(r)^2 dt^2 + d\mathbf{x}^2$ (such as the Milestone 1 acoustic
lens) curves time ($g_{00}$) while leaving spatial slices flat ($\gamma_{\text{PPN}} = 0$). It therefore predicts
exactly half the general-relativistic light deflection at the solar limb ($0.8756\text{ arcsec}$ versus
$1.7512\text{ arcsec}$), while a conformal scalar metric $g_{\mu\nu} = \Omega(x)^2 \eta_{\mu\nu}$ (Nordström 1913;
$\gamma_{\text{PPN}} = -1$) predicts zero null-ray deflection.

Both scalar metric families are falsified by more than four orders of magnitude by the Cassini Shapiro time-delay bound
$|\gamma_{\text{PPN}} - 1| \le 2.3 \times 10^{-5}$ and VLBI solar deflection limits ($1.2 \times 10^{-4}$).

## 2. Observables and Quantitative Gates

1. **Analytical PPN deflection (`workbench/gravity.py::ppn_light_deflection_arcsec`):** verify $\gamma_{\text{PPN}} = 1$
   yields $1.7512\text{ arcsec}$ within $0.1\%$, $\gamma_{\text{PPN}} = 0$ yields exact half ($0.8756\text{ arcsec}$),
   and $\gamma_{\text{PPN}} = -1$ yields $0.0\text{ arcsec}$.
2. **Weak-field numerical ray tracing (`workbench/gravity.py::trace_weak_field_ray`):** integrate RK4 grazing rays
   through $n(r) = 1 + (1 + \gamma_{\text{PPN}}) r_g / r$ and verify numerical deflection agrees with analytical
   $\frac{1 + \gamma_{\text{PPN}}}{2} \frac{4 r_g}{b}$ within $1\%$ at $r_g / b = 0.002$ across $\gamma_{\text{PPN}}
   \in \{-1, 0, 1\}$.
3. **Solar-system scoring (`workbench/cli.py::run_all_scores`):** score `H03-static-acoustic`,
   `H03-nordstrom-scalar`, and `H03-einstein-gr` against `CASSINI_PPN_GAMMA` and `VLBI_SOLAR_DEFLECTION` in
   `research/falsification-matrix.md`.

## 3. Pass/Fail Interpretation

Falsifying static scalar acoustic metrics by $4.35 \times 10^4\times$ against Cassini establishes that reproducing
relativistic gravity from a medium requires both spatial and temporal metric curvature ($\gamma_{\text{PPN}} = 1$),
motivating Painlevé-Gullstrand flows and spin-2 dynamical tests in `H04`.
