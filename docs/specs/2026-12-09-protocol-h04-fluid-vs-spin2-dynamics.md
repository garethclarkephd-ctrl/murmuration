---
project: murmuration
status: active
date: 2026-12-09
---

# Research Protocol H04: Fluid Backreaction and Sonic Horizons Versus Spin-2 Gravitational Waves

## 1. Hypothesis Statement

A transonic flowing fluid with Painlevé-Gullstrand background velocity $v(x) = -c_s (1 - \alpha \tanh((x - x_h)/w))$
reproduces the kinematic trapping of a black-hole event horizon for upstream acoustic waves launched inside $x < x_h$,
while waves launched outside $x > x_h$ escape cleanly. The simulation advects the upstream characteristic only; it does not
solve the full acoustic wave equation or include the downstream mode.

Despite that kinematic equivalence, scalar fluid and Bose-Einstein condensate (BEC) models fail the dynamical tests of
general relativity: BEC density backreaction produces a short-range Yukawa potential screened beyond the healing length
$\xi$ (Finazzi, Liberati & Sindoni 2012), and scalar phonons supply zero transverse-traceless spin-2 tensor
polarizations, failing LIGO/Virgo polarization tests (`GW_TENSOR_POLARIZATIONS`) and leaving the GW170817 tensor speed
bound (`GW170817_SPEED`) unaddressed without an explicit spin-2 sector.

## 2. Observables and Quantitative Gates

1. **1D sonic-horizon trapping (`workbench/gravity.py::simulate_1d_sonic_horizon`):** verify advective Courant checks
   reject $(c_s + |v|_{\max})\Delta t / a > 0.5$, an upstream pulse launched at $x_0 > x_h$ escapes outward
   (`escaped is True`), and an upstream pulse launched at $x_0 < x_h$ is dragged inward (`escaped is False`).
2. **BEC Yukawa screening (`workbench/gravity.py::bec_yukawa_potential`):** verify $\Phi_{\text{Yukawa}} /
   \Phi_{\text{Newton}} = e^{-r/\xi}$ falls below $10^{-4}$ by $r = 10 \xi$.
3. **Gravitational-wave bound scoring (`workbench/cli.py::run_all_scores`):** score `H04-scalar-bec-backreaction` and
   `H04-spin2-gr` against `GW_TENSOR_POLARIZATIONS` and `GW170817_SPEED` in `research/falsification-matrix.md`.

## 3. Pass/Fail Interpretation

Demonstrating kinematic horizon trapping right beside spin-2 polarization failure and Yukawa screening isolates Wall 2
precisely: emergent gravity requires a microscopic mechanism (such as Sakharov's induced action on a fluctuating metric
or Jacobson's universal area-law horizon thermodynamics) that generates long-range massless spin-2 dynamics with
$c_{\text{GW}} = c_\gamma$ to within $3 \times 10^{-15}$.
