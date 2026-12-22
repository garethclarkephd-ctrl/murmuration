---
project: murmuration
status: generated
---

# Wall 1, Wall 2, and Wall 3 Falsification Matrix

Generated automatically by `py -m workbench score --write-matrix`. Do not edit by hand.

| Model | Bound | Predicted | Limit | Status | Summary |
| --- | --- | --- | --- | --- | --- |
| `H01-symmetric-planck` | `GRB_LIV_N1` | `inf` | `1.220e+19` | pass | inf >= 1.220e+19 (infx limit) |
| `H01-symmetric-planck` | `GRB_LIV_N1_CONSERVATIVE` | `inf` | `1.500e+15` | pass | inf >= 1.500e+15 (infx limit) |
| `H01-symmetric-planck` | `GRB_LIV_N2` | `5.981e+19` | `1.000e+10` | pass | 5.981e+19 >= 1.000e+10 (5.98e+09x limit) |
| `H01-asymmetric-gut` | `GRB_LIV_N1` | `1.000e+16` | `1.220e+19` | fail | 1.000e+16 < 1.220e+19 (8.20e-04x limit) |
| `H01-asymmetric-gut` | `GRB_LIV_N1_CONSERVATIVE` | `1.000e+16` | `1.500e+15` | pass | 1.000e+16 >= 1.500e+15 (6.67e+00x limit) |
| `H02-weak-qed-rg` | `LEP_SYNCHROTRON` | `7.837e-02` | `2.000e-15` | fail | 7.837e-02 > 2.000e-15 (3.92e+13x limit) |
| `H02-weak-qed-rg` | `CRAB_CHERENKOV_1P4PEV` | `8.315e-02` | `6.661e-20` | fail | 8.315e-02 > 6.661e-20 (1.25e+18x limit) |
| `H02-strong-uv-rg` | `LEP_SYNCHROTRON` | `2.344e-27` | `2.000e-15` | pass | 2.344e-27 <= 2.000e-15 (1.17e-12x limit) |
| `H02-strong-uv-rg` | `CRAB_CHERENKOV_1P4PEV` | `3.883e-21` | `6.661e-20` | pass | 3.883e-21 <= 6.661e-20 (5.83e-02x limit) |
| `H03-static-acoustic` | `CASSINI_PPN_GAMMA` | `1.000e+00` | `2.300e-05` | fail | 1.000e+00 > 2.300e-05 (4.35e+04x limit) |
| `H03-static-acoustic` | `VLBI_SOLAR_DEFLECTION` | `1.000e+00` | `1.200e-04` | fail | 1.000e+00 > 1.200e-04 (8.33e+03x limit) |
| `H03-nordstrom-scalar` | `CASSINI_PPN_GAMMA` | `2.000e+00` | `2.300e-05` | fail | 2.000e+00 > 2.300e-05 (8.70e+04x limit) |
| `H03-nordstrom-scalar` | `VLBI_SOLAR_DEFLECTION` | `2.000e+00` | `1.200e-04` | fail | 2.000e+00 > 1.200e-04 (1.67e+04x limit) |
| `H03-einstein-gr` | `CASSINI_PPN_GAMMA` | `0.000e+00` | `2.300e-05` | pass | 0.000e+00 <= 2.300e-05 (0.00e+00x limit) |
| `H03-einstein-gr` | `VLBI_SOLAR_DEFLECTION` | `0.000e+00` | `1.200e-04` | pass | 0.000e+00 <= 1.200e-04 (0.00e+00x limit) |
| `H04-scalar-bec-backreaction` | `GW_TENSOR_POLARIZATIONS` | `0.000e+00` | `2.000e+00` | fail | 0.000e+00 < 2.000e+00 (0.00e+00x limit) |
| `H04-scalar-bec-backreaction` | `GW170817_SPEED` | `open` | `3.000e-15` | open | H04-scalar-bec-backreaction makes no quantitative prediction for GW170817_SPEED. |
| `H04-spin2-gr` | `GW_TENSOR_POLARIZATIONS` | `2.000e+00` | `2.000e+00` | pass | 2.000e+00 >= 2.000e+00 (1.00e+00x limit) |
| `H04-spin2-gr` | `GW170817_SPEED` | `0.000e+00` | `3.000e-15` | pass | 0.000e+00 <= 3.000e-15 (0.00e+00x limit) |
| `H05-naive-lattice` | `NET_CHIRAL_INDEX` | `0.000e+00` | `1.000e+00` | fail | 0.000e+00 < 1.000e+00 (0.00e+00x limit) |
| `H05-naive-lattice` | `CHIRAL_GAUGE_ANOMALY_U1Y3` | `2.220e-16` | `1.000e-12` | pass | 2.220e-16 <= 1.000e-12 (2.22e-04x limit) |
| `H05-domain-wall` | `NET_CHIRAL_INDEX` | `1.000e+00` | `1.000e+00` | pass | 1.000e+00 >= 1.000e+00 (1.00e+00x limit) |
| `H05-domain-wall` | `CHIRAL_GAUGE_ANOMALY_U1Y3` | `2.220e-16` | `1.000e-12` | pass | 2.220e-16 <= 1.000e-12 (2.22e-04x limit) |
| `H06-yukawa-mirror` | `EW_OBLIQUE_S` | `6.366e-01` | `1.800e-01` | fail | 6.366e-01 > 1.800e-01 (3.54e+00x limit) |
| `H06-yukawa-mirror` | `Z_POLE_N_NU` | `3.000e+00` | `2.500e-02` | fail | 3.000e+00 > 2.500e-02 (1.20e+02x limit) |
| `H06-smg-gap` | `EW_OBLIQUE_S` | `0.000e+00` | `1.800e-01` | pass | 0.000e+00 <= 1.800e-01 (0.00e+00x limit) |
| `H06-smg-gap` | `Z_POLE_N_NU` | `0.000e+00` | `2.500e-02` | pass | 0.000e+00 <= 2.500e-02 (0.00e+00x limit) |
| `H06-smg-gap` | `NET_CHIRAL_INDEX` | `1.000e+00` | `1.000e+00` | pass | 1.000e+00 >= 1.000e+00 (1.00e+00x limit) |

Minimum anomalous dimension to suppress $\delta_{\text{UV}} = 0.1$ below `CRAB_CHERENKOV_1P4PEV` ($6.66 \times 10^{-20}$) from $E_{\text{Pl}}$ to $1.4\text{ PeV}$: $\gamma \ge 1.4046$ (compared against weak one-loop QED $\gamma_{\text{QED}} = 0.00619$).

Solar-limb light deflection: general relativity ($\gamma_{\text{PPN}} = 1$) gives $1.7512\text{ arcsec}$, a static acoustic metric ($\gamma_{\text{PPN}} = 0$) gives $0.8756\text{ arcsec}$, and conformal Nordström gravity ($\gamma_{\text{PPN}} = -1$) gives $0.0000\text{ arcsec}$.

Wall 3 mirror-fermion decoupling: one Yukawa mirror generation gives $\Delta S = 0.6366$ (versus `EW_OBLIQUE_S` $\le 0.18$), whereas strong-coupling SMG ($g = 1.8\,g_c$) opens a mirror gap without electroweak breaking ($\Delta S = 0.0$).
