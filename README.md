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
   light-bending bounds (`CASSINI_PPN_GAMMA`, `VLBI_SOLAR_DEFLECTION`) and gravitational-wave limits (`GW170817_SPEED`,
   `GW_TENSOR_POLARIZATIONS`) separate static acoustic metrics from spin-2 general relativity.
3. **Wall 3 — Chiral fermions and lattice doubling:** the Nielsen-Ninomiya no-go theorem, Kaplan 4+1D domain-wall
   anomaly inflow, and precision electroweak bounds (`EW_OBLIQUE_S`, `Z_POLE_N_NU`) constrain mirror-fermion decoupling
   and Symmetric Mass Generation (SMG).

## Current Status and Key Findings

All three walls (`H01`–`H06`) are implemented, tested (`38/38` `pytest` checks), and scored in
[research/falsification-matrix.md](research/falsification-matrix.md):

- **Wall 1 (`H01`, `H02`):** Inversion-symmetric lattices suppress linear ($n=1$) Lorentz violation, while weak one-loop
  QED running ($\gamma_{\text{QED}} \approx 0.00619$) fails `CRAB_CHERENKOV_1P4PEV` by $18$ orders of magnitude unless a
  strongly coupled UV fixed point provides $\gamma \ge 1.4046$.
- **Wall 2 (`H03`, `H04`):** Static acoustic metrics ($\gamma_{\text{PPN}} = 0$) predict half of general-relativistic
  solar light deflection ($0.8756\text{ arcsec}$ vs $1.7512\text{ arcsec}$) and fail `CASSINI_PPN_GAMMA` by
  $4.35 \times 10^4\times$; BEC phonon backreaction lacks the two transverse-traceless spin-2 modes required by LIGO/Virgo.
- **Wall 3 (`H05`, `H06`):** Naive local Dirac lattices yield zero net chirality; three Yukawa-coupled mirror
  generations violate `EW_OBLIQUE_S` ($\Delta S = 0.6366 > 0.18$; one alone gives $0.2122$). A domain wall carries one net
  chiral mode, calculated from both its zero modes and the bulk topology in a 2+1D analogue of Kaplan's 4+1D
  construction. The passes for above-threshold SMG ($g > g_c$) are assumed inputs, not calculated results.

The matrix labels every scored value `derived`, `assumed` or `reference`. An `assumed` pass shows what a model would
need, not that it achieves it.

## Quick Start

Requires Python 3.11+ with `numpy`, `matplotlib`, and `pytest` (declared in [pyproject.toml](pyproject.toml)):

```bash
python -m pip install -e ".[dev]"
python -m pytest
python -m workbench score --write-matrix
python -m workbench simulate
```

`score --write-matrix` regenerates [research/falsification-matrix.md](research/falsification-matrix.md); `simulate`
renders eight diagnostic figures (`01` through `08`) into `outputs/` (gitignored by default).

## Repository Layout

- `workbench/` — Deterministic physics modules (`lattice.py`, `rg_flow.py`, `gravity.py`, `fermions.py`, `bounds.py`, `cli.py`).
- `tests/` — Unit, analytical-limit, and CLI integration tests (`pytest`).
- `research/` — Graduate-level literature syntheses (`01`–`04`) and the generated `falsification-matrix.md`.
- `docs/specs/` — Standalone quantitative falsification protocols (`H01`–`H06`).

## Licence

Dual-licensed: code in `workbench/` and `tests/` is licensed under the MIT License, and research prose and protocol
specifications in `research/` and `docs/` are licensed under CC BY 4.0. See [LICENSE](LICENSE) (MIT) and [LICENSE-DOCS](LICENSE-DOCS) (CC BY 4.0).
