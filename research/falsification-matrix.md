---
project: murmuration
status: generated
---

# Wall 1, Wall 2, and Wall 3 Falsification Matrix

Generated automatically by `python -m workbench score --write-matrix`. Do not edit by hand.

**Basis** says where each value comes from. `derived`: follows from the model's stated equations and inputs, by code or a textbook analytic result. `assumed`: set by hand, or fixed by an input chosen rather than calculated, so a pass shows what the model would need, not that it achieves it. `reference`: general relativity, included as a control.

| Model | Bound | Predicted | Limit | Status | Basis | Summary |
| --- | --- | --- | --- | --- | --- | --- |
| `H01-symmetric-planck` | `GRB_LIV_N1` | `inf` | `1.221e+20` | pass | derived | inf >= 1.221e+20 (infx limit) |
| `H01-symmetric-planck` | `GRB_LIV_N1_CONSERVATIVE` | `inf` | `1.500e+15` | pass | derived | inf >= 1.500e+15 (infx limit) |
| `H01-symmetric-planck` | `GRB_LIV_N2` | `4.229e+19` | `7.325e+11` | pass | derived | 4.229e+19 >= 7.325e+11 (5.77e+07x limit) |
| `H01-asymmetric-gut` | `GRB_LIV_N1` | `1.000e+16` | `1.221e+20` | fail | assumed | 1.000e+16 < 1.221e+20 (8.19e-05x limit) |
| `H01-asymmetric-gut` | `GRB_LIV_N1_CONSERVATIVE` | `1.000e+16` | `1.500e+15` | pass | assumed | 1.000e+16 >= 1.500e+15 (6.67e+00x limit) |
| `H02-weak-qed-rg` | `LEP_SYNCHROTRON` | `8.330e-02` | `5.000e-15` | fail | derived | 8.330e-02 > 5.000e-15 (1.67e+13x limit) |
| `H02-weak-qed-rg` | `CRAB_CHERENKOV_1P4PEV` | `8.707e-02` | `6.661e-20` | fail | derived | 8.707e-02 > 6.661e-20 (1.31e+18x limit) |
| `H02-strong-uv-rg` | `LEP_SYNCHROTRON` | `2.344e-27` | `5.000e-15` | pass | assumed | 2.344e-27 <= 5.000e-15 (4.69e-13x limit) |
| `H02-strong-uv-rg` | `CRAB_CHERENKOV_1P4PEV` | `3.883e-21` | `6.661e-20` | pass | assumed | 3.883e-21 <= 6.661e-20 (5.83e-02x limit) |
| `H03-static-acoustic` | `CASSINI_PPN_GAMMA` | `1.000e+00` | `2.300e-05` | fail | derived | 1.000e+00 > 2.300e-05 (4.35e+04x limit) |
| `H03-static-acoustic` | `VLBI_SOLAR_DEFLECTION` | `1.000e+00` | `1.200e-04` | fail | derived | 1.000e+00 > 1.200e-04 (8.33e+03x limit) |
| `H03-nordstrom-scalar` | `CASSINI_PPN_GAMMA` | `2.000e+00` | `2.300e-05` | fail | derived | 2.000e+00 > 2.300e-05 (8.70e+04x limit) |
| `H03-nordstrom-scalar` | `VLBI_SOLAR_DEFLECTION` | `2.000e+00` | `1.200e-04` | fail | derived | 2.000e+00 > 1.200e-04 (1.67e+04x limit) |
| `H03-einstein-gr` | `CASSINI_PPN_GAMMA` | `0.000e+00` | `2.300e-05` | pass | reference | 0.000e+00 <= 2.300e-05 (0.00e+00x limit) |
| `H03-einstein-gr` | `VLBI_SOLAR_DEFLECTION` | `0.000e+00` | `1.200e-04` | pass | reference | 0.000e+00 <= 1.200e-04 (0.00e+00x limit) |
| `H04-scalar-bec-backreaction` | `GW_TENSOR_POLARIZATIONS` | `0.000e+00` | `2.000e+00` | fail | derived | 0.000e+00 < 2.000e+00 (0.00e+00x limit) |
| `H04-scalar-bec-backreaction` | `GW170817_SPEED` | `open` | `3.000e-15` | open | n/a | H04-scalar-bec-backreaction makes no quantitative prediction for GW170817_SPEED. |
| `H04-spin2-gr` | `GW_TENSOR_POLARIZATIONS` | `2.000e+00` | `2.000e+00` | pass | reference | 2.000e+00 >= 2.000e+00 (1.00e+00x limit) |
| `H04-spin2-gr` | `GW170817_SPEED` | `0.000e+00` | `3.000e-15` | pass | reference | 0.000e+00 <= 3.000e-15 (0.00e+00x limit) |
| `H05-naive-lattice` | `NET_CHIRAL_INDEX` | `0.000e+00` | `1.000e+00` | fail | derived | 0.000e+00 < 1.000e+00 (0.00e+00x limit) |
| `H05-naive-lattice` | `CHIRAL_GAUGE_ANOMALY_U1Y3` | `2.220e-16` | `1.000e-12` | pass | derived | 2.220e-16 <= 1.000e-12 (2.22e-04x limit) |
| `H05-domain-wall` | `NET_CHIRAL_INDEX` | `1.000e+00` | `1.000e+00` | pass | derived | 1.000e+00 >= 1.000e+00 (1.00e+00x limit) |
| `H05-domain-wall` | `CHIRAL_GAUGE_ANOMALY_U1Y3` | `2.220e-16` | `1.000e-12` | pass | derived | 2.220e-16 <= 1.000e-12 (2.22e-04x limit) |
| `H06-yukawa-mirror` | `EW_OBLIQUE_S` | `6.366e-01` | `1.800e-01` | fail | derived | 6.366e-01 > 1.800e-01 (3.54e+00x limit) |
| `H06-yukawa-mirror` | `Z_POLE_N_NU` | `3.000e+00` | `3.240e-02` | fail | assumed | 3.000e+00 > 3.240e-02 (9.26e+01x limit) |
| `H06-smg-gap` | `EW_OBLIQUE_S` | `0.000e+00` | `1.800e-01` | pass | assumed | 0.000e+00 <= 1.800e-01 (0.00e+00x limit) |
| `H06-smg-gap` | `Z_POLE_N_NU` | `0.000e+00` | `3.240e-02` | pass | assumed | 0.000e+00 <= 3.240e-02 (0.00e+00x limit) |
| `H06-smg-gap` | `NET_CHIRAL_INDEX` | `1.000e+00` | `1.000e+00` | pass | assumed | 1.000e+00 >= 1.000e+00 (1.00e+00x limit) |

Assumed values:

- `H01-asymmetric-gut` / `GRB_LIV_N1`: the linear dispersion scale is set equal to the chosen 1e16 GeV cutoff.
- `H01-asymmetric-gut` / `GRB_LIV_N1_CONSERVATIVE`: the linear dispersion scale is set equal to the chosen 1e16 GeV cutoff.
- `H02-strong-uv-rg` / `LEP_SYNCHROTRON`: gamma = 1.5 is chosen above the required threshold; no fixed point is calculated.
- `H02-strong-uv-rg` / `CRAB_CHERENKOV_1P4PEV`: gamma = 1.5 is chosen above the required threshold; no fixed point is calculated.
- `H06-yukawa-mirror` / `Z_POLE_N_NU`: one light mirror neutrino is assumed for each of three mirror generations.
- `H06-smg-gap` / `EW_OBLIQUE_S`: zero is set by hand; the threshold model does not calculate Delta S.
- `H06-smg-gap` / `Z_POLE_N_NU`: zero is set by hand; the threshold model does not calculate Delta N_nu.
- `H06-smg-gap` / `NET_CHIRAL_INDEX`: the index of 1 is set by hand.

Limits on derived values:

- `H05-domain-wall` / `NET_CHIRAL_INDEX`: calculated for a 2+1D bulk with a 1+1D wall, free fermions; Kaplan's 4+1D case is not calculated.

Minimum anomalous dimension to suppress $\delta_{\text{UV}} = 0.1$ below `CRAB_CHERENKOV_1P4PEV` ($6.66 \times 10^{-20}$) from $E_{\text{Pl}}$ to $1.4\text{ PeV}$: $\gamma \ge 1.4046$ (compared against weak one-loop QED $\gamma_{\text{QED}} = 0.00465$).

Solar-limb light deflection: general relativity ($\gamma_{\text{PPN}} = 1$) gives $1.7512\text{ arcsec}$, a static acoustic metric ($\gamma_{\text{PPN}} = 0$) gives $0.8756\text{ arcsec}$, and conformal Nordström gravity ($\gamma_{\text{PPN}} = -1$) gives $0.0000\text{ arcsec}$.

Wall 3 mirror-fermion decoupling: three Yukawa mirror generations (12 doublets) give $\Delta S = 0.6366$ (versus `EW_OBLIQUE_S` $\le 0.18$); one generation alone gives $0.2122$ and also fails. The SMG threshold model opens a mirror gap at $g = 1.8\,g_c$ and assumes $\Delta S = 0$.
