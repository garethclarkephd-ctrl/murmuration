---
project: murmuration
status: active
date: 2026-12-09
---

# Research Protocol H02: Two-Species RG Velocity Unification Versus Vacuum Cherenkov Limits

## 1. Hypothesis Statement

In an emergent-medium model whose electron and photon collective modes start at the Planck scale $\Lambda = E_{\text{Pl}}$
with an $O(0.1)$ fractional limiting-speed mismatch $\delta_{\text{UV}} = (c_e - c_\gamma) / c$, weakly coupled QED
infrared renormalisation-group (RG) flow ($\gamma_{\text{QED}} = 8 \alpha_{\text{EM}} / (3\pi) \approx 6.19 \times
10^{-3}$) fails to unify the limiting speeds before LEP ($100\text{ GeV}$) and Crab Nebula ($1.4\text{ PeV}$) energies.

Surviving the LHAASO Crab Nebula vacuum Cherenkov bound ($\delta_{e\gamma} \le 6.66 \times 10^{-20}$) from an $O(0.1)$
UV split requires either a strongly coupled UV phase with effective anomalous dimension $\gamma \ge 1.405$ across
thirteen decades of energy or a microscopic symmetry that enforces $c_e = c_\gamma$ directly at $\Lambda$.

## 2. Observables and Quantitative Gates

1. **Vacuum Cherenkov kinematic threshold (`workbench/bounds.py::vacuum_cherenkov_bound`):** verify $(c_e - c_\gamma)/c
   \le m_e^2 c^4 / (2 E^2)$ yields $6.6612 \times 10^{-20}$ at $E = 1.4\text{ PeV}$ within $10^{-12}$ relative error.
2. **Weak QED RG suppression (`workbench/rg_flow.py::evolve_speed_split`):** verify $\delta_{\text{UV}} = 0.1$ drops by
   only $16.8\%$ (to $\approx 8.32 \times 10^{-2}$) between $E_{\text{Pl}}$ and $1.4\text{ PeV}$, failing
   `LEP_SYNCHROTRON` and `CRAB_CHERENKOV_1P4PEV`.
3. **Strong UV threshold (`workbench/rg_flow.py::required_anomalous_dimension`):** compute exact $\gamma_{\min} \approx
   1.4046$ required to hit `CRAB_CHERENKOV_1P4PEV` from $\delta_{\text{UV}} = 0.1$ and verify `H02-strong-uv-rg`
   ($\gamma = 1.5$) passes both bounds in `research/falsification-matrix.md`.

## 3. Pass/Fail Interpretation

Falsifying `H02-weak-qed-rg` by eighteen orders of magnitude rules out naive weakly coupled Chadha-Nielsen IR attraction
as a stand-alone explanation for species-universal $c$. Any viable emergent-vacuum proposal evaluated in Milestones 2
and 3 must explicitly specify either its strongly coupled UV fixed point ($\gamma \gtrsim 1.41$) or its microscopic
velocity-locking symmetry.
