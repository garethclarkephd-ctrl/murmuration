# murmuration

A computational physics falsification workbench testing emergent collective-excitation accounts of particles and spacetime against Standard Model quantum field theory (QFT), general relativity (GR), and astrophysical bounds.

![Visual abstract](docs/figures/visual-abstract.svg)

**[Open interactive visual abstract →](https://garethclarkephd.github.io/garethclarkephd/visuals/murmuration/interactive.html)**

## Motivation

Condensed-matter and lattice models frequently produce emergent relativistic dispersion relations, acoustic event horizons, and topological edge states at long wavelengths. `murmuration` puts the three quantitative bottlenecks any emergent-substrate proposal must clear into one executable benchmark so a pass in one sector cannot hide a failure or unmodelled assumption in another:

1. **Wall 1 — Lorentz invariance and species universality:** gamma-ray burst time-of-flight limits (`GRB_LIV_N1`, `GRB_LIV_N2`), collider synchrotron bounds (`LEP_SYNCHROTRON`), and vacuum Cherenkov limits (`CRAB_CHERENKOV_1P4PEV`) constrain UV dispersion and Chadha–Nielsen renormalisation-group velocity running ([Chadha & Nielsen, 1983](https://doi.org/10.1016/0550-3213(83)90081-0)).
2. **Wall 2 — Emergent Einstein dynamics versus kinematic analogue gravity:** Parameterised Post-Newtonian (PPN) light-bending and perihelion-precession bounds (`CASSINI_PPN_GAMMA`, `VLBI_SOLAR_DEFLECTION`, `MESSENGER_PPN_BETA`), equivalence-principle limits (`WEP_MICROSCOPE_ETA`), gravitational-wave constraints (`GW170817_SPEED`, `GW_TENSOR_POLARIZATIONS`, `GW_EXTRA_POLARIZATIONS`, `GW_LINEAR_BIREFRINGENCE`, `GW_DISPERSION_INDEX`), and consistency checks (`INDUCED_G_SIGN`, `VACUUM_ENERGY`, `NEWTONIAN_POTENTIAL_INDEX`, `ABELIAN_SELF_COUPLING_CLOSURE`) separate analogue metrics and free rank-2 gauge theories from nonlinear spin-2 general relativity.
3. **Wall 3 — Chiral fermions and lattice doubling:** the Nielsen–Ninomiya no-go theorem ([Nielsen & Ninomiya, 1981](https://doi.org/10.1016/0550-3213(81)90361-8)), Kaplan 4+1D domain-wall anomaly inflow ([Kaplan, 1992](https://doi.org/10.1016/0370-2693(92)91112-M)), and precision electroweak bounds (`EW_OBLIQUE_S`, `Z_POLE_N_NU`; [PDG 2024](https://doi.org/10.1103/PhysRevD.110.030001)) constrain mirror-fermion decoupling and Symmetric Mass Generation (SMG).

## Current Status and Key Findings

All three walls, protocols `H01`–`H12`, and the **Wall 4 joint candidate scorecard (`H13`)** are implemented and scored in [research/falsification-matrix.md](research/falsification-matrix.md):

- **Wall 1 (`H01`, `H02`):** Inversion-symmetric lattices suppress linear ($n=1$) Lorentz violation, while weak one-loop QED running ($\gamma_{\text{QED}} \approx 0.00465$) fails `CRAB_CHERENKOV_1P4PEV` by 18 orders of magnitude unless a strongly coupled UV fixed point provides $\gamma \ge 1.4046$. Our audit ([research/notes-h02-uv-gamma.md](research/notes-h02-uv-gamma.md)) confirms such exponents exist in CFTs (e.g. planar $\mathcal{N}=4$ SYM at $\lambda \gtrsim 29$) but finds no theory deriving it for the SM electron and photon, so `H02-strong-uv-rg` stays `assumed`.
- **Wall 2 (`H03`, `H04`, `H07`–`H12`):**
  - *Analogue & scalar metrics (`H03`, `H04`):* Static acoustic metrics ($\gamma_{\text{PPN}} = 0$) predict half of GR solar light deflection ($0.8756''$ vs $1.7512''$) and fail `CASSINI_PPN_GAMMA` by $4.35 \times 10^4\times$; BEC phonon backreaction lacks the two transverse-traceless spin-2 modes required by LIGO/Virgo.
  - *Induced & composite spin-2 gravity (`H07`):* Sakharov one-loop induced gravity (`H07-induced-gravity`) generates $1/G > 0$ for cutoffs $\Lambda \approx 3.07\text{–}6.14\,E_{\text{Pl}}$ with gauge vectors ($0.85\text{–}0.88\,E_{\text{Pl}}$ without), but overshoots `VACUUM_ENERGY` by $6.76 \times 10^{121}\times$ to $2.46 \times 10^{125}\times$ without a counterterm and assumes the background metric. Adding a spin-2 attractive channel to metric-free 3D cubic lattice matter splits the $T_2$ and $E$ critical couplings ($g_T^c = 47.29$ vs $g_E^c = 157.61$ at $ma = 0.5$), fails $\pm 1\%$ coupling protection, introduces gapless helicity-$0/\pm 1$ modes, and triggers a zone-boundary tachyon at $\mathbf{q} = (0,0,\pi)$ before criticality.
  - *Rank-2 emergent gauge theories (`H08`):* Gauss laws restore gapless stability, and traceless vector-charge `M2` eliminates non-tensor modes (`2` tensor, `0` extra, `derived`). However, cubic symmetry splits $h_+$ and $h_\times$ by $34.3\%$ along $[100]$ (vanishing along $[111]$), and both `M2` ($n \approx 2$) and Gu–Wen's L-type model ($n = 3$) fail linear dispersion.
  - *Matter coupling & WEP (`H09`):* Scalar-charge `M1` yields a confining static potential (raw box $p = +0.84$), while vector-charge `M2` has zero monopole coupling to static rest mass $T_{00}$. With a benchmark bare UV split of $0.1$, photon-only QED running gives $|c_{\text{GW}} - c_\gamma|/c = 0.0923$ (failing `GW170817_SPEED`), and pure Ti/Pt gives $\eta = 5.98 \times 10^{-3}$ versus `WEP_MICROSCOPE_ETA` ($\le 7.00 \times 10^{-15}$), requiring bare universality $|\delta_g| \le 1.17 \times 10^{-13}$.
  - *Non-cubic, icosahedral & disordered geometries (`H10`):* All standard periodic crystals fail at $\ell = 4$. Only icosahedral $I_h$ forces 4-index local stiffness isotropic across $S^2$ ($7.60 \times 10^{-16}$), whereas 6-index gradient operators still break isotropy at leading order ($\max = 1.83$); random bond networks decay as $N^{-0.52}$.
  - *Nonlinear self-interaction & Deser closure (`H11`):* Linearised Fierz–Pauli ($\gamma = 1, \beta = 0$: Mercury $57.31''$/cy), static acoustic ($28.65''$/cy), and Nordström ($-7.16''$/cy) all fail `MESSENGER_PPN_BETA` ($|\beta - 1| \le 1.05 \times 10^{-4}$). Off-shell quadratic self-stress is non-conserved ($0.121$; on-shell colliding TT-wave control $9.71 \times 10^{-13}$), and abelian gauge variation fails as $O(\kappa)$ (slope $0.99$), whereas full non-abelian diffeomorphisms cancel the residual to machine precision ($2.88 \times 10^{-17}$; covariant Bianchi $1.30 \times 10^{-18}$). `STRONG_FIELD_MERGER` stays `open`.
  - *Gu–Wen (2012) strongly interacting N-type model (`H12`, [`arXiv:0907.1203`](https://arxiv.org/abs/0907.1203)):* Primary LaTeX audit (3 published typos noted) confirms non-commuting $[H_U, H_g] \neq 0$ and $[H_U, H_J] \neq 0$. In the uncontrolled quadratic expansion, generic $j_T = 2j_E$ splits $[100]$ modes by $34.3\%$ and activates a tachyonic $[111]$ branch ($\omega^2/q_{\text{comp}}^2 = -0.998$). Minimal $L=2, n_G=2$ ED requires $2^{48}$ states ($4.50\text{ PB}$); all four full-model `H12` gates remain `open`.
- **Wall 3 (`H05`, `H06`):** Naive local Dirac lattices yield zero net chirality; three Yukawa mirror generations violate PDG 2024 free-$U$ `EW_OBLIQUE_S` ($\Delta S = 0.6366 > 0.23$; one gives $0.2122$). Kaplan's 4+1D domain wall (`workbench/domain_wall_4d.py`) carries boundary chiral index $+1$ matching the bulk second-Chern difference $+1$ with an isotropic Weyl cone (free fermions). Exact 1+1D Fidkowski–Kitaev 8-Majorana ED (`workbench/smg_fk.py`) confirms bilinear-free gapping in 1+1D (gap $14.0$, all 28 bilinear VEVs $0$); 3+1D `H06-smg-gap` passes remain `assumed`.
- **Wall 4 joint scorecard (`H13`):** Strict no-laundering aggregation (`fail-derived > fail-assumed > open > pass-assumed > pass-derived > pass-reference`) across 13 rows (`C01`–`C12` plus `C09b`): **zero emergent candidates achieve `pass-derived`**, full-model `C09` remains `open`, `C11` clears only as `pass-assumed`, and only the `C12` SM + GR control achieves `pass-reference`.

Every scored value carries an explicit basis label (`derived`, `assumed`, or `reference`); unmodelled or intractable gates stay `open`. An `assumed` pass shows what a model would need, never that it derives it.

## Quick Start

Requires Python 3.11+ with `numpy`, `scipy`, `matplotlib`, and `pytest` ([pyproject.toml](pyproject.toml)):

```bash
python -m pip install -e ".[dev]"
python -m pytest
python -m workbench score --write-matrix
python -m workbench simulate
```

`score --write-matrix` regenerates [research/falsification-matrix.md](research/falsification-matrix.md); `simulate` writes diagnostic plots `01`–`16` into `outputs/` (gitignored).

## Repository Layout

- `workbench/` — Deterministic physics, scoring, and plotting modules.
- `tests/` — Unit, analytical-limit, and CLI integration tests (`pytest`).
- `research/` — Literature syntheses (`01`–`04`, `notes-h02-uv-gamma.md`) and generated `falsification-matrix.md`.
- `docs/specs/` — Standalone quantitative falsification protocols (`H01`–`H13`).
- `docs/figures/` — Static visual abstract (`visual-abstract.svg`).

## Key References

- Gu, Z.-C. & Wen, X.-G. (2009/2012). *Emergence of helicity ±2 modes (gravitons) from qubit models*. [`arXiv:0907.1203`](https://arxiv.org/abs/0907.1203)
- Chadha, S. & Nielsen, H. B. (1983). *Lorentz invariance as a low energy phenomenon*. *Nucl. Phys. B* 217(1):125–144. [`doi:10.1016/0550-3213(83)90081-0`](https://doi.org/10.1016/0550-3213(83)90081-0)
- Bertotti, B., Iess, L. & Tortora, P. (2003). *A test of general relativity using radio links with the Cassini spacecraft*. *Nature* 425:374–376. [`doi:10.1038/nature01997`](https://doi.org/10.1038/nature01997)
- Lambert, S. B. & Le Poncin-Lafitte, C. (2011). *Improved determination of γ by VLBI*. *A&A* 529, A70. [`doi:10.1051/0004-6361/201016370`](https://doi.org/10.1051/0004-6361/201016370)
- Park, R. S. et al. (2017). *Precession of Mercury's Perihelion from Ranging to the MESSENGER Spacecraft*. *Astron. J.* 153(3), 121. [`doi:10.3847/1538-3881/aa5be2`](https://doi.org/10.3847/1538-3881/aa5be2)
- Abbott, B. P. et al. (2017). *Gravitational Waves and Gamma-Rays from a Binary Neutron Star Merger: GW170817 and GRB 170817A*. *ApJL* 848, L13. [`doi:10.3847/2041-8213/aa920c`](https://doi.org/10.3847/2041-8213/aa920c)
- Touboul, P. et al. (2022). *MICROSCOPE Mission: Final Results of the Test of the Equivalence Principle*. *Phys. Rev. Lett.* 129, 121102. [`doi:10.1103/PhysRevLett.129.121102`](https://doi.org/10.1103/PhysRevLett.129.121102)
- Haegel, L. et al. (2023). *Constraints on Lorentz-violating birefringence from GWTC-3*. *Phys. Rev. D* 107, 064031. [`arXiv:2210.04481`](https://arxiv.org/abs/2210.04481)
- Sakharov, A. D. (1967/2000). *Vacuum quantum fluctuations in curved space and the theory of gravitation*. *Gen. Rel. Grav.* 32:365–367. [`doi:10.1023/A:1001947813563`](https://doi.org/10.1023/A:1001947813563)
- Deser, S. (1970). *Self-interaction and gauge invariance*. *Gen. Rel. Grav.* 1:9–18. [`gr-qc/0411023`](https://arxiv.org/abs/gr-qc/0411023)
- Xu, C. (2006). *Gapless bosonic excitation without symmetry breaking*. *Phys. Rev. B* 74, 224433. [`cond-mat/0602443`](https://arxiv.org/abs/cond-mat/0602443)
- Nielsen, H. B. & Ninomiya, M. (1981). *Absence of neutrinos on a lattice (I)*. *Nucl. Phys. B* 185(1):20–40. [`doi:10.1016/0550-3213(81)90361-8`](https://doi.org/10.1016/0550-3213(81)90361-8)
- Kaplan, D. B. (1992). *A method for simulating chiral fermions on the lattice*. *Phys. Lett. B* 288(3–4):342–347. [`doi:10.1016/0370-2693(92)91112-M`](https://doi.org/10.1016/0370-2693(92)91112-M)
- Fidkowski, L. & Kitaev, A. (2010). *Effects of interactions on the topological classification of free fermion systems*. *Phys. Rev. B* 81, 134509. [`doi:10.1103/PhysRevB.81.134509`](https://doi.org/10.1103/PhysRevB.81.134509)
- Navas, S. et al. / Particle Data Group (2024). *Review of Particle Physics*. *Phys. Rev. D* 110, 030001. [`doi:10.1103/PhysRevD.110.030001`](https://doi.org/10.1103/PhysRevD.110.030001)

Full experimental-bound provenance lives in [`workbench/bounds.py`](workbench/bounds.py).

## Licence

Dual-licensed: code in `workbench/` and `tests/` is licensed under the [MIT License](LICENSE); research prose and protocol specifications in `research/` and `docs/` are licensed under [CC BY 4.0](LICENSE-DOCS).
