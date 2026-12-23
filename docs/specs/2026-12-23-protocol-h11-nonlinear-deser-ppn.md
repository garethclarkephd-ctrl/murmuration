---
project: murmuration
status: active
date: 2026-12-23
---

# Research Protocol H11: Nonlinear Self-Interaction, Deser Closure, and Post-Newtonian $\beta_{\text{PPN}}$

The gates and expected outcomes below are fixed before any H11 code is written. A change after the first result must be
recorded in section 7 with its reason.

## 1. Question and Hypotheses

`H08` (`M2`) is a strictly **linear, abelian** rank-2 $\mathrm{U}(1)$ gauge theory: its gravitons pass straight through
each other without interacting. Real general relativity is fundamentally **nonlinear** — gravitational binding energy
itself gravitates, producing Mercury's anomalous perihelion precession, binary-pulsar orbital decay, and black-hole
mergers.

`H11` quantifies the gap between linearized spin-2 models and nonlinear Einstein gravity using two exact, tractable
tests plus an honest placeholder for strong-field mergers:

1. **Weak-field nonlinearity ($\beta_{\text{PPN}}$):** Compare Mercury's perihelion precession under linearized spin-2
   (no $h^2$ self-coupling), conformal Nordström gravity, and full nonlinear GR against the MESSENGER spacecraft bound.
2. **Deser (1970) gauge-closure residual:** Test numerically whether coupling a linearized massless spin-2 field
   $h_{\mu\nu}$ to its own energy-momentum tensor $T_{\mu\nu}[h]$ preserves abelian linearized diffeomorphism symmetry
   $\delta h_{\mu\nu} = \partial_\mu \xi_\nu + \partial_\nu \xi_\mu$.
   - *Hypothesis:* Abelian invariance fails identically at order $O(\kappa h^2)$ ($\partial^\mu T_{\mu\nu}[h] \neq 0$ off
     shell, and the cubic Noether variation does not vanish), proving that any self-interacting spin-2 theory must
     deform its gauge symmetry into full non-abelian diffeomorphisms (Einstein–Hilbert) rather than staying a flat-space
     abelian $\mathrm{U}(1)$ rank-2 gauge theory.

## 2. Models and Test Design

1. **PPN perihelion precession:** Using the standard PPN formula
   $$\Delta\varpi = \left(\frac{2 + 2\gamma_{\text{PPN}} - \beta_{\text{PPN}}}{3}\right) \Delta\varpi_{\text{GR}}, \qquad \Delta\varpi_{\text{GR}} = \frac{6\pi G M}{a(1 - e^2) c^2},$$
   compare:
   - **Abelian linearized GR / Fierz–Pauli** ($\gamma_{\text{PPN}} = 1$, **$\beta_{\text{PPN}} = 0$** — zero nonlinear
     $\Phi^2$ term in $g_{00}$);
   - **Static acoustic metric** ($\gamma_{\text{PPN}} = 0$, $\beta_{\text{PPN}} = 0$);
   - **Conformal Nordström scalar gravity** ($\gamma_{\text{PPN}} = -1$, $\beta_{\text{PPN}} = 1/2$);
   - **Full nonlinear Einstein GR** ($\gamma_{\text{PPN}} = 1$, $\beta_{\text{PPN}} = 1$, `reference` basis).
2. **Deser (1970) Noether / gauge-closure check (explicit symbolic/numerical tensor check):**
   Evaluate the Fierz–Pauli equation $\mathcal{G}_{\mu\nu}[h] = \kappa T_{\mu\nu}[h]$ on random smooth field
   configurations $(h_{\mu\nu}, \xi_\mu)$ and compute:
   - the linearized Bianchi residual $\partial^\mu \mathcal{G}_{\mu\nu}[h]$ (must vanish to machine precision);
   - the self-stress divergence $\partial^\mu T_{\mu\nu}[h]$ (non-zero off shell — breaks abelian consistency!);
   - the order-$\kappa$ cubic-action gauge-invariance residual under abelian $\delta h_{\mu\nu} = \partial_\mu\xi_\nu + \partial_\nu\xi_\mu$
     vs the deformed non-abelian transformation $\delta h_{\mu\nu} = \partial_\mu\xi_\nu + \partial_\nu\xi_\mu + \kappa \mathcal{L}_\xi h_{\mu\nu}$.
3. **Strong-field merger & horizon test (`STRONG_FIELD_MERGER`):** Remains **`open`** for every flat-lattice model
   until a nonlinear, non-abelian lattice action produces a simulated inspiral/ringdown or horizon geometry.

## 3. Empirical Bounds and Quantitative Gates

**New bound to register before implementation:**

- **`MESSENGER_PPN_BETA`:** Upper bound on $\lvert\beta_{\text{PPN}} - 1\rvert$.
  Source: Park et al. (2017), *Precession of Mercury's Perihelion from Ranging to the MESSENGER Spacecraft*,
  $(\beta - 1) = (-2.7 \pm 3.9) \times 10^{-5}$ (combined with Cassini $\gamma$). Conservative $2\sigma$ upper limit:
  **$\lvert\beta_{\text{PPN}} - 1\rvert \le 1.05 \times 10^{-4}$**.

| Gate | Criterion | Basis if scored | Expected |
| --- | --- | --- | --- |
| **N-G1 `MESSENGER_PPN_BETA`** | $\lvert\beta_{\text{PPN}} - 1\rvert \le 1.05\times 10^{-4}$ | derived (model) / reference (GR) | Linearized FP **fail** (`1.0`); acoustic **fail** (`1.0`); Nordström **fail** (`0.5`); GR **pass** (`0.0`) |
| **N-G2 Abelian self-coupling closure** | $\max \lvert\partial^\mu T_{\mu\nu}[h]\rvert / \text{scale} < 10^{-12}$ off shell | derived | **fail** for abelian Fierz–Pauli / `H08` `M2` (confirms abelian symmetry cannot self-couple consistently) |
| **N-G3 `STRONG_FIELD_MERGER`** | Quantitative waveform/horizon prediction | open | **`open`** for all emergent candidates |

## 4. Diagnostics (ADR 0002)

- **Primary exact invariant view:** $(\gamma_{\text{PPN}}, \beta_{\text{PPN}})$ plane with Cassini and MESSENGER error
  crosshairs, showing linearized GR, static acoustic, Nordström, and full GR clearly separated.
- **Companion residual panel:** Scaling of the Deser gauge-variation residual vs coupling $\kappa$ (verifying $O(\kappa)$
  failure of abelian symmetry vs cancellation at $O(\kappa)$ once the non-abelian Lie derivative term is added).

## 5. Interpretation Fixed in Advance

| Outcome | Conclusion |
| --- | --- |
| N-G1 fails for linearized FP, N-G2 fails for abelian `M2` | Abelian emergent rank-2 gauge theories (`H08`) capture at most *free* spin-2 waves; recovering $\beta_{\text{PPN}} = 1$ requires non-abelian diffeomorphism closure |
| N-G2 passes for abelian coupling | Unexpected; check for missing quadratic stress-energy terms or accidental on-shell evaluation |

## 6. Relation to Prior Work

Follows Deser (1970, *Gen. Rel. Grav.* 1, 9) and Weinberg–Witten (1980). Note that `H11` explicitly separates weak-field
nonlinear consistency ($\beta_{\text{PPN}}$ and Deser closure) from full nonperturbative strong-field gravity
(`STRONG_FIELD_MERGER`, kept honestly `open`).

## 7. Changes After First Result

- **Exact analytic/complex-step evaluation in `workbench/nonlinear_deser.py`:** Replaced initial nested finite differences with holomorphic analytic derivatives up to third order plus complex-step directional differentiation so linearized Bianchi, covariant Bianchi, and non-abelian diffeomorphism closure evaluate to IEEE float64 precision (`~1e-18`–`1e-17`) without step-size tuning. No gates, bounds, or expected outcomes changed.
- **Registered consistency/placeholder bounds in `workbench/bounds.py`:** Added `ABELIAN_SELF_COUPLING_CLOSURE` (`1e-12`) and `STRONG_FIELD_MERGER` (`open`) directly matching pre-registered gates `N-G2` and `N-G3`.
- **On-shell TT-wave control & static-acoustic ansatz note (review polish):** Added a two-colliding-TT-wave control verifying $\partial^\mu G^{(2)}_{\mu\nu} = 0$ on shell (distinguishing off-shell self-stress divergence from the decisive $O(\kappa)$ off-shell abelian gauge-closure violation), lowered `k_exp` to `1e-5` so `linearized_bianchi_residual` reads `1.70e-11`, and noted explicitly that $\beta_{\text{PPN}} = 0$ holds for $g_{00} = -c(r)^2 = -(1-2U)$ (whereas linear $c(r) = 1-U$ gives $\beta_{\text{PPN}} = 0.5$).

## References

- Deser, S. (1970). Self-interaction and gauge invariance. *General Relativity and Gravitation*, 1, 9–18.
- Park, R. S. et al. (2017). Precession of Mercury's perihelion from ranging to the MESSENGER spacecraft. *The Astronomical Journal*, 153, 121.
- Will, C. M. (2014). The confrontation between general relativity and experiment. *Living Reviews in Relativity*, 17, 4.
