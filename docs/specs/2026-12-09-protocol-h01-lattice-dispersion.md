---
project: murmuration
status: active
date: 2026-12-09
---

# Research Protocol H01: Symmetric Lattice Dispersion and Photon LIV Bounds

## 1. Hypothesis Statement

An inversion-symmetric discrete harmonic lattice with spacing $a = \ell_{\text{Pl}}$ produces an emergent massless
wave cone $\omega \approx c_s |k|$ at long wavelengths ($k a \ll 1$) while suppressing linear ($n = 1$) photon
Lorentz-invariance violation identically, leaving only a quadratic ($n = 2$) dispersion scale $E_{\text{QG},2} =
\sqrt{12}\, E_{\text{Pl}} \approx 4.23 \times 10^{19}\text{ GeV}$ (defined by $E^2 = p^2 c^2 [1 - (E / E_{\text{QG},2})^2]$) that survives current GRB 221009A time-of-flight
limits.

By contrast, any parity-broken microscopic lattice with an $O(1)$ linear correction at or below the grand-unified scale
($E_{\text{QG},1} \le 10^{16}\text{ GeV}$) fails GRB 221009A linear bounds.

## 2. Observables and Quantitative Gates

1. **Exact dispersion expansion (`workbench/lattice.py::analytic_dispersion`):** verify $\omega(k) = (2 c_s / a)
   |\sin(k a / 2)|$ matches $c_s |k| (1 - (k a)^2 / 24)$ with zero linear term in $k a$.
2. **Numerical group-velocity lag (`tests/test_lattice.py`):** verify 1D symplectic wavepacket centroid speed matches
   $v_g(k) = c_s \cos(k a / 2)$ within $1\%$ at both $k_0 a = 0.1$ (emergent light cone) and $k_0 a = 1.2$ (visible
   Lorentz-symmetry breakdown).
3. **2D continuum interference and anisotropy check (`tests/test_lattice.py`):** verify 2D double-slit fringe spacing
   matches $\Delta y = \lambda L / d$ within $5\%$ in the long-wavelength regime ($k_0 a \approx 0.48$) while documenting
   the $O((k a)^2 \cos 4\theta)$ square-lattice rotational anisotropy that grows at shorter wavelengths ($k_0 a \approx
   0.84$).
4. **Astrophysical bound scoring (`workbench/cli.py::run_all_scores`):** score `H01-symmetric-planck` and
   `H01-asymmetric-gut` against `GRB_LIV_N1`, `GRB_LIV_N1_CONSERVATIVE`, and `GRB_LIV_N2` in
   `research/falsification-matrix.md`.

## 3. Pass/Fail Interpretation

Passing `GRB_LIV_N1` and `GRB_LIV_N2` establishes that photon time-of-flight dispersion alone does not rule out a
parity-symmetric Planck-scale substrate. That verdict narrows Wall 1 directly onto species universality (`H02`) and
rotational anisotropy on non-isotropic crystal geometries.
