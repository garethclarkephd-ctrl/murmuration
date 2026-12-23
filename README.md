# murmuration

Computational physics and falsification workbench testing emergent collective-excitation accounts of particles and
spacetime against Standard Model quantum field theory (QFT), general relativity, and astrophysical bounds.

## Motivation

Condensed-matter and lattice models frequently exhibit emergent relativistic dispersion relations, acoustic event
horizons, and topological edge states at long wavelengths. `murmuration` isolates the three quantitative bottlenecks
any emergent-substrate proposal must clear to reproduce observed particle physics and gravity:

1. **Wall 1 — Lorentz invariance and species universality:** astrophysical gamma-ray burst time-of-flight limits
   (`GRB_LIV_N1`, `GRB_LIV_N2`), synchrotron bounds (`LEP_SYNCHROTRON`), and vacuum Cherenkov limits
   (`CRAB_CHERENKOV_1P4PEV`) constrain UV dispersion and Chadha-Nielsen renormalisation-group velocity running.
2. **Wall 2 — Emergent Einstein dynamics versus kinematic analogue gravity:** Parameterised Post-Newtonian (PPN)
   light-bending and perihelion-precession bounds (`CASSINI_PPN_GAMMA`, `VLBI_SOLAR_DEFLECTION`, `MESSENGER_PPN_BETA`),
   equivalence-principle limits (`WEP_MICROSCOPE_ETA`), gravitational-wave constraints (`GW170817_SPEED`,
   `GW_TENSOR_POLARIZATIONS`, `GW_EXTRA_POLARIZATIONS`, `GW_LINEAR_BIREFRINGENCE`, `GW_DISPERSION_INDEX`), and
   consistency checks (`INDUCED_G_SIGN`, `VACUUM_ENERGY`, `NEWTONIAN_POTENTIAL_INDEX`, `ABELIAN_SELF_COUPLING_CLOSURE`)
   separate kinematic analogue metrics and free rank-2 gauge theories from nonlinear spin-2 general relativity.
3. **Wall 3 — Chiral fermions and lattice doubling:** the Nielsen-Ninomiya no-go theorem, Kaplan 4+1D domain-wall
   anomaly inflow, and precision electroweak bounds (`EW_OBLIQUE_S`, `Z_POLE_N_NU`) constrain mirror-fermion decoupling
   and Symmetric Mass Generation (SMG).

## Current Status and Key Findings

All three walls, protocols `H01`–`H12`, and the **Wall 4 joint candidate scorecard (`H13`)** are implemented and scored
in [research/falsification-matrix.md](research/falsification-matrix.md):

- **Wall 1 (`H01`, `H02`):** Inversion-symmetric lattices suppress linear ($n=1$) Lorentz violation, while weak one-loop
  QED running ($\gamma_{\text{QED}} \approx 0.00465$) fails `CRAB_CHERENKOV_1P4PEV` by $18$ orders of magnitude unless a
  strongly coupled UV fixed point provides $\gamma \ge 1.4046$. Literature audit
  ([research/notes-h02-uv-gamma.md](research/notes-h02-uv-gamma.md)) confirms such exponents exist in CFTs (e.g. planar
  $\mathcal{N}=4$ SYM at $\lambda \gtrsim 29$) but finds no theory deriving it for the SM electron and photon, so
  `H02-strong-uv-rg` stays `assumed`.
- **Wall 2 (`H03`, `H04`, `H07`–`H12`):**
  - *Analogue & scalar metrics (`H03`, `H04`):* Static acoustic metrics ($\gamma_{\text{PPN}} = 0$) predict half of
    general-relativistic solar light deflection ($0.8756\text{ arcsec}$ vs $1.7512\text{ arcsec}$) and fail
    `CASSINI_PPN_GAMMA` by $4.35 \times 10^4\times$; BEC phonon backreaction lacks the two transverse-traceless spin-2
    modes required by LIGO/Virgo.
  - *Induced & composite spin-2 gravity (`H07`):* Sakharov one-loop induced gravity (`H07-induced-gravity`) generates
    $1/G > 0$ for cutoffs $\Lambda \approx 3.07\text{–}6.14\,E_{\text{Pl}}$ with gauge vectors
    ($0.85\text{–}0.88\,E_{\text{Pl}}$ without), but overshoots `VACUUM_ENERGY` by $6.76 \times 10^{121}\times$ to
    $2.46 \times 10^{125}\times$ without a counterterm and assumes the background metric. Adding a spin-2 attractive
    channel to metric-free 3D cubic lattice matter (`H07-lattice-spin2-shared`, `H07-lattice-spin2-tuned`) splits the
    $T_2$ and $E$ critical couplings ($g_T^c = 47.29$ vs $g_E^c = 157.61$ at $m a = 0.5$), fails $\pm 1\%$ coupling
    protection, brings gapless helicity-$0$ / $\pm 1$ modes (`GW_EXTRA_POLARIZATIONS`), and suffers a zone-boundary
    tachyon instability at $\mathbf{q} = (0, 0, \pi)$ before $\mathbf{q} = \mathbf{0}$ reaches criticality.
  - *Rank-2 emergent gauge theories (`H08`):* Gauss laws restore gapless stability and sharp pinch-point signatures,
    and traceless vector-charge `M2` eliminates all non-tensor modes (`2` tensor, `0` extra, `derived`). However, cubic
    $E_g \oplus T_{2g}$ symmetry splits $h_+$ and $h_\times$ by $34.3\%$ along $[100]$ (vanishing along $[111]$), and
    both `M2` ($n \approx 2$) and Gu–Wen's L-type model ($n = 3$) fail linear dispersion.
  - *Matter coupling & WEP (`H09`):* Scalar-charge `M1` yields a confining static potential (raw box $p = +0.84$,
    image-subtracted slope $A \to 1/(8\pi)$), while vector-charge `M2` has zero monopole coupling to static rest mass
    $T_{00}$. With a benchmark bare UV split of $0.1$, photon-only QED running to $m_e$ gives
    $|c_{\text{GW}} - c_\gamma|/c = 0.0923$ (failing `GW170817_SPEED`), and pure Ti/Pt gives
    $\eta = 5.98 \times 10^{-3}$ versus `WEP_MICROSCOPE_ETA` ($\le 7.00 \times 10^{-15}$), requiring bare
    neutron/proton coupling universality $|\delta_g| \le 1.17 \times 10^{-13}$.
  - *Non-cubic, icosahedral & disordered geometries (`H10`):* All standard periodic crystals (SC, FCC, BCC, tetrahedral:
    $2$ stiffnesses; hexagonal: $3$) fail at $\ell = 4$. Only icosahedral $I_h$ ($1$ irreducible 5D stiffness) forces
    4-index local stiffness tensors isotropic across $S^2$ ($7.60 \times 10^{-16}$), whereas 6-index
    $k_m k_n h_{ij} h_{kl}$ gradient operators retain $\ell = 6$ at leading order ($\max = 1.83$); random bond networks
    decay statistically as $N^{-0.52}$.
  - *Nonlinear self-interaction & Deser closure (`H11`):* Linearized Fierz–Pauli ($\gamma = 1$, $\beta = 0$: Mercury
    $57.31''$/cy), static acoustic ($0, 0$: $28.65''$/cy), and Nordström ($-1, 0.5$: $-7.16''$/cy) all fail
    `MESSENGER_PPN_BETA` ($|\beta - 1| \le 1.05 \times 10^{-4}$). Off-shell quadratic self-stress is non-conserved
    ($0.121$; on-shell colliding TT-wave control $9.71 \times 10^{-13}$), and abelian gauge variation fails as
    $O(\kappa)$ (slope $0.99$), whereas full non-abelian diffeomorphisms cancel the residual to machine precision
    ($2.88 \times 10^{-17}$; covariant Bianchi $1.30 \times 10^{-18}$). `STRONG_FIELD_MERGER` stays `open`.
  - *Gu–Wen (2012) strongly-interacting N-type model (`H12`, `arXiv:0907.1203`):* Primary LaTeX audit (3 published
    typos noted) confirms $[Q, \eta] = 0$, $V_g Q^T = 0$, and non-commuting $[H_U, H_g] \neq 0$, $[H_U, H_J] \neq 0$.
    In the uncontrolled quadratic expansion, exact trace invariants confirm 4 zero modes and 2 isotropic linear modes
    near $(\pi, \pi, \pi)$ at fine-tuned $j_T = j_E$ (with a permanent $-0.25$ unprojected conformal eigenvalue), while
    generic $j_T = 2 j_E$ splits $[100]$ modes by $34.3\%$ (`fail`, conditional) and activates a tachyonic $[111]$
    branch ($\omega^2/q_{\text{comp}}^2 = -0.998$). Minimal $L = 2, n_G = 2$ ED requires $2^{48}$ states ($4.50\text{ PB}$);
    periodic $L = 1$ ED checks only the algebra ($n_G = 3$: $\|[H_U, H_J]\| = 815.0$, gap $6.69$). All four full-model
    `H12` gates remain `open`.
- **Wall 3 (`H05`, `H06`):** Naive local Dirac lattices yield zero net chirality; three Yukawa-coupled mirror
  generations violate PDG 2024 free-$U$ `EW_OBLIQUE_S` ($\Delta S = 0.6366 > 0.23$; one alone gives $0.2122$). Kaplan's
  **4+1D domain wall / 3+1D Weyl boundary** (`workbench/domain_wall_4d.py`) carries boundary chiral index $+1$ matching
  the 4+1D bulk second-Chern difference $+1$ across all 8 3D TRIM with an isotropic Weyl cone (free fermions). Exact
  1+1D Fidkowski–Kitaev 8-Majorana ED (`workbench/smg_fk.py`) confirms bilinear-free gapping in 1+1D (gap $14.0$, all
  28 bilinear VEVs $0$); 3+1D `H06-smg-gap` passes remain `assumed` inputs.
- **Wall 4 joint scorecard (`H13`):** Strict no-laundering aggregation across Walls 1, 2, and 3
  (`workbench/wall4_scorecard.py`, `outputs/16-h13-wall4-joint-scorecard.png`) evaluates 13 rows (`C01`–`C12`, keeping
  full-model `C09` Gu–Wen N-type strictly `open` separately from conditional quadratic `C09b`): zero emergent candidates
  achieve `pass-derived`, bosonic gravity models stay `open` on Wall 3, `C11` clears only as `pass-assumed`, and only
  the `C12` SM + GR control achieves `pass-reference`.

The matrix labels every scored value `derived`, `assumed`, or `reference`, and leaves unconverged or untested gates
`open`. An `assumed` pass shows what a model would need, not that it achieves it.

## Quick Start

Requires Python 3.11+ with `numpy`, `scipy`, `matplotlib`, and `pytest` (declared in [pyproject.toml](pyproject.toml)):

```bash
python -m pip install -e ".[dev]"
python -m pytest
python -m workbench score --write-matrix
python -m workbench simulate
```

`score --write-matrix` regenerates [research/falsification-matrix.md](research/falsification-matrix.md); `simulate`
renders sixteen diagnostic figures (`01` through `16`) into `outputs/` (gitignored by default).

## Repository Layout

- `workbench/` — Deterministic physics, scoring, and plotting modules (`lattice.py`, `rg_flow.py`, `gravity.py`, `lattice_spin2.py`, `rank2_gauge.py`, `matter_coupling.py`, `noncubic_gauge.py`, `nonlinear_deser.py`, `gu_wen_n_type.py`, `fermions.py`, `domain_wall_4d.py`, `smg_fk.py`, `wall4_scorecard.py`, `bounds.py`, `scoring.py`, `plots.py`, `cli.py`).
- `tests/` — Unit, analytical-limit, and CLI integration tests (`pytest`).
- `research/` — Graduate-level literature syntheses (`01`–`04`, `notes-h02-uv-gamma.md`) and the generated `falsification-matrix.md`.
- `docs/specs/` — Standalone quantitative falsification protocols (`H01`–`H13`).

## Licence

Dual-licensed: code in `workbench/` and `tests/` is licensed under the MIT License, and research prose and protocol
specifications in `research/` and `docs/` are licensed under CC BY 4.0. See [LICENSE](LICENSE) (MIT) and [LICENSE-DOCS](LICENSE-DOCS) (CC BY 4.0).
