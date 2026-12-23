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
| `H01-symmetric-planck` | `GRB_LIV_N1_CONSERVATIVE` | `inf` | `1.465e+19` | pass | derived | inf >= 1.465e+19 (infx limit) |
| `H01-symmetric-planck` | `GRB_LIV_N2` | `4.229e+19` | `7.325e+11` | pass | derived | 4.229e+19 >= 7.325e+11 (5.77e+07x limit) |
| `H01-asymmetric-gut` | `GRB_LIV_N1` | `1.000e+16` | `1.221e+20` | fail | assumed | 1.000e+16 < 1.221e+20 (8.19e-05x limit) |
| `H01-asymmetric-gut` | `GRB_LIV_N1_CONSERVATIVE` | `1.000e+16` | `1.465e+19` | fail | assumed | 1.000e+16 < 1.465e+19 (6.83e-04x limit) |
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
| `H06-yukawa-mirror` | `EW_OBLIQUE_S` | `6.366e-01` | `2.300e-01` | fail | derived | 6.366e-01 > 2.300e-01 (2.77e+00x limit) |
| `H06-yukawa-mirror` | `Z_POLE_N_NU` | `3.000e+00` | `1.110e-02` | fail | assumed | 3.000e+00 > 1.110e-02 (2.70e+02x limit) |
| `H06-smg-gap` | `EW_OBLIQUE_S` | `0.000e+00` | `2.300e-01` | pass | assumed | 0.000e+00 <= 2.300e-01 (0.00e+00x limit) |
| `H06-smg-gap` | `Z_POLE_N_NU` | `0.000e+00` | `1.110e-02` | pass | assumed | 0.000e+00 <= 1.110e-02 (0.00e+00x limit) |
| `H06-smg-gap` | `NET_CHIRAL_INDEX` | `1.000e+00` | `1.000e+00` | pass | assumed | 1.000e+00 >= 1.000e+00 (1.00e+00x limit) |
| `H07-induced-gravity` | `INDUCED_G_SIGN` | `1.000e+00` | `1.000e+00` | pass | derived | 1.000e+00 >= 1.000e+00 (1.00e+00x limit) |
| `H07-induced-gravity` | `VACUUM_ENERGY` | `3.099e+78` | `2.515e-47` | fail | derived | 3.099e+78 > 2.515e-47 (1.23e+125x limit) |
| `H07-induced-gravity` | `GW_TENSOR_POLARIZATIONS` | `2.000e+00` | `2.000e+00` | pass | assumed | 2.000e+00 >= 2.000e+00 (1.00e+00x limit) |
| `H07-lattice-spin2-shared` | `GW_TENSOR_POLARIZATIONS` | `1.000e+00` | `2.000e+00` | fail | derived | 1.000e+00 < 2.000e+00 (5.00e-01x limit) |
| `H07-lattice-spin2-shared` | `GW_EXTRA_POLARIZATIONS` | `2.000e+00` | `0.000e+00` | fail | derived | 2.000e+00 > 0.000e+00 (infx limit) |
| `H07-lattice-spin2-shared` | `GW170817_SPEED` | `open` | `3.000e-15` | open | n/a | H07-lattice-spin2-shared makes no quantitative prediction for GW170817_SPEED. |
| `H07-lattice-spin2-tuned` | `GW_TENSOR_POLARIZATIONS` | `2.000e+00` | `2.000e+00` | pass | assumed | 2.000e+00 >= 2.000e+00 (1.00e+00x limit) |
| `H07-lattice-spin2-tuned` | `GW_EXTRA_POLARIZATIONS` | `3.000e+00` | `0.000e+00` | fail | derived | 3.000e+00 > 0.000e+00 (infx limit) |
| `H07-lattice-spin2-tuned` | `GW170817_SPEED` | `open` | `3.000e-15` | open | n/a | H07-lattice-spin2-tuned makes no quantitative prediction for GW170817_SPEED. |
| `H08-spin1-photon-control` | `GW_LINEAR_BIREFRINGENCE` | `0.000e+00` | `1.000e-15` | pass | reference | 0.000e+00 <= 1.000e-15 (0.00e+00x limit) |
| `H08-spin1-photon-control` | `GW_DISPERSION_INDEX` | `0.000e+00` | `2.000e-02` | pass | reference | 0.000e+00 <= 2.000e-02 (0.00e+00x limit) |
| `H08-rank2-scalar-cubic` | `GW_TENSOR_POLARIZATIONS` | `2.000e+00` | `2.000e+00` | pass | derived | 2.000e+00 >= 2.000e+00 (1.00e+00x limit) |
| `H08-rank2-scalar-cubic` | `GW_EXTRA_POLARIZATIONS` | `2.000e+00` | `0.000e+00` | fail | derived | 2.000e+00 > 0.000e+00 (infx limit) |
| `H08-rank2-scalar-cubic` | `GW_LINEAR_BIREFRINGENCE` | `3.431e-01` | `1.000e-15` | fail | derived | 3.431e-01 > 1.000e-15 (3.43e+14x limit) |
| `H08-rank2-scalar-cubic` | `GW_DISPERSION_INDEX` | `1.110e-16` | `2.000e-02` | pass | derived | 1.110e-16 <= 2.000e-02 (5.55e-15x limit) |
| `H08-rank2-vector-cubic` | `GW_TENSOR_POLARIZATIONS` | `2.000e+00` | `2.000e+00` | pass | derived | 2.000e+00 >= 2.000e+00 (1.00e+00x limit) |
| `H08-rank2-vector-cubic` | `GW_EXTRA_POLARIZATIONS` | `0.000e+00` | `0.000e+00` | pass | derived | 0.000e+00 <= 0.000e+00 (0.00e+00x limit) |
| `H08-rank2-vector-cubic` | `GW_LINEAR_BIREFRINGENCE` | `3.431e-01` | `1.000e-15` | fail | derived | 3.431e-01 > 1.000e-15 (3.43e+14x limit) |
| `H08-rank2-vector-cubic` | `GW_DISPERSION_INDEX` | `1.000e+00` | `2.000e-02` | fail | derived | 1.000e+00 > 2.000e-02 (5.00e+01x limit) |
| `H08-rank2-vector-isotropic` | `GW_LINEAR_BIREFRINGENCE` | `3.611e-16` | `1.000e-15` | pass | assumed | 3.611e-16 <= 1.000e-15 (3.61e-01x limit) |
| `H08-rank2-vector-isotropic` | `GW_DISPERSION_INDEX` | `1.000e+00` | `2.000e-02` | fail | derived | 1.000e+00 > 2.000e-02 (5.00e+01x limit) |
| `H08-gu-wen-l-type` | `GW_DISPERSION_INDEX` | `2.000e+00` | `2.000e-02` | fail | derived | 2.000e+00 > 2.000e-02 (1.00e+02x limit) |
| `H09-rank2-scalar-matter` | `NEWTONIAN_POTENTIAL_INDEX` | `1.820e+00` | `5.000e-02` | fail | derived | 1.820e+00 > 5.000e-02 (3.64e+01x limit) |
| `H09-rank2-scalar-matter` | `GW170817_SPEED` | `9.233e-02` | `3.000e-15` | fail | derived | 9.233e-02 > 3.000e-15 (3.08e+13x limit) |
| `H09-rank2-scalar-matter` | `WEP_MICROSCOPE_ETA` | `5.978e-03` | `7.000e-15` | fail | derived | 5.978e-03 > 7.000e-15 (8.54e+11x limit) |
| `H09-rank2-scalar-matter` | `CASSINI_PPN_GAMMA` | `open` | `2.300e-05` | open | n/a | H09-rank2-scalar-matter makes no quantitative prediction for CASSINI_PPN_GAMMA. |
| `H09-rank2-vector-matter` | `NEWTONIAN_POTENTIAL_INDEX` | `open` | `5.000e-02` | open | n/a | H09-rank2-vector-matter makes no quantitative prediction for NEWTONIAN_POTENTIAL_INDEX. |
| `H09-rank2-vector-matter` | `GW170817_SPEED` | `9.233e-02` | `3.000e-15` | fail | derived | 9.233e-02 > 3.000e-15 (3.08e+13x limit) |
| `H09-rank2-vector-matter` | `WEP_MICROSCOPE_ETA` | `5.978e-03` | `7.000e-15` | fail | derived | 5.978e-03 > 7.000e-15 (8.54e+11x limit) |
| `H09-rank2-vector-matter` | `CASSINI_PPN_GAMMA` | `open` | `2.300e-05` | open | n/a | H09-rank2-vector-matter makes no quantitative prediction for CASSINI_PPN_GAMMA. |
| `H09-rank2-universal-assumed` | `GW170817_SPEED` | `0.000e+00` | `3.000e-15` | pass | assumed | 0.000e+00 <= 3.000e-15 (0.00e+00x limit) |
| `H09-rank2-universal-assumed` | `WEP_MICROSCOPE_ETA` | `0.000e+00` | `7.000e-15` | pass | assumed | 0.000e+00 <= 7.000e-15 (0.00e+00x limit) |
| `H09-linearized-gr-control` | `NEWTONIAN_POTENTIAL_INDEX` | `2.686e-02` | `5.000e-02` | pass | reference | 2.686e-02 <= 5.000e-02 (5.37e-01x limit) |
| `H09-linearized-gr-control` | `GW170817_SPEED` | `0.000e+00` | `3.000e-15` | pass | reference | 0.000e+00 <= 3.000e-15 (0.00e+00x limit) |
| `H09-linearized-gr-control` | `WEP_MICROSCOPE_ETA` | `0.000e+00` | `7.000e-15` | pass | reference | 0.000e+00 <= 7.000e-15 (0.00e+00x limit) |
| `H09-linearized-gr-control` | `CASSINI_PPN_GAMMA` | `0.000e+00` | `2.300e-05` | pass | reference | 0.000e+00 <= 2.300e-05 (0.00e+00x limit) |
| `H10-fcc-rank4` | `GW_LINEAR_BIREFRINGENCE` | `3.426e-01` | `1.000e-15` | fail | derived | 3.426e-01 > 1.000e-15 (3.43e+14x limit) |
| `H10-hexagonal-rank4` | `GW_LINEAR_BIREFRINGENCE` | `1.987e+00` | `1.000e-15` | fail | derived | 1.987e+00 > 1.000e-15 (1.99e+15x limit) |
| `H10-icosahedral-rank4` | `GW_LINEAR_BIREFRINGENCE` | `7.601e-16` | `1.000e-15` | pass | derived | 7.601e-16 <= 1.000e-15 (7.60e-01x limit) |
| `H10-icosahedral-rank6` | `GW_LINEAR_BIREFRINGENCE` | `1.828e+00` | `1.000e-15` | fail | derived | 1.828e+00 > 1.000e-15 (1.83e+15x limit) |
| `H11-linearized-fp` | `MESSENGER_PPN_BETA` | `1.000e+00` | `1.050e-04` | fail | derived | 1.000e+00 > 1.050e-04 (9.52e+03x limit) |
| `H11-linearized-fp` | `ABELIAN_SELF_COUPLING_CLOSURE` | `1.211e-01` | `1.000e-12` | fail | derived | 1.211e-01 > 1.000e-12 (1.21e+11x limit) |
| `H11-linearized-fp` | `STRONG_FIELD_MERGER` | `open` | `0.000e+00` | open | n/a | H11-linearized-fp makes no quantitative prediction for STRONG_FIELD_MERGER. |
| `H11-static-acoustic` | `MESSENGER_PPN_BETA` | `1.000e+00` | `1.050e-04` | fail | derived | 1.000e+00 > 1.050e-04 (9.52e+03x limit) |
| `H11-nordstrom-scalar` | `MESSENGER_PPN_BETA` | `5.000e-01` | `1.050e-04` | fail | derived | 5.000e-01 > 1.050e-04 (4.76e+03x limit) |
| `H11-einstein-gr-control` | `MESSENGER_PPN_BETA` | `0.000e+00` | `1.050e-04` | pass | reference | 0.000e+00 <= 1.050e-04 (0.00e+00x limit) |
| `H11-einstein-gr-control` | `ABELIAN_SELF_COUPLING_CLOSURE` | `1.301e-18` | `1.000e-12` | pass | reference | 1.301e-18 <= 1.000e-12 (1.30e-06x limit) |
| `H12-gu-wen-n-type` | `GW_DISPERSION_INDEX` | `open` | `2.000e-02` | open | n/a | H12-gu-wen-n-type makes no quantitative prediction for GW_DISPERSION_INDEX. |
| `H12-gu-wen-n-type` | `GW_TENSOR_POLARIZATIONS` | `open` | `2.000e+00` | open | n/a | H12-gu-wen-n-type makes no quantitative prediction for GW_TENSOR_POLARIZATIONS. |
| `H12-gu-wen-n-type` | `GW_EXTRA_POLARIZATIONS` | `open` | `0.000e+00` | open | n/a | H12-gu-wen-n-type makes no quantitative prediction for GW_EXTRA_POLARIZATIONS. |
| `H12-gu-wen-n-type` | `GW_LINEAR_BIREFRINGENCE` | `open` | `1.000e-15` | open | n/a | H12-gu-wen-n-type makes no quantitative prediction for GW_LINEAR_BIREFRINGENCE. |
| `H12-gu-wen-n-type-quadratic-aniso` | `GW_LINEAR_BIREFRINGENCE` | `3.431e-01` | `1.000e-15` | fail | derived | 3.431e-01 > 1.000e-15 (3.43e+14x limit) |

Assumed values:

- `H01-asymmetric-gut` / `GRB_LIV_N1`: the linear dispersion scale is set equal to the chosen 1e16 GeV cutoff.
- `H01-asymmetric-gut` / `GRB_LIV_N1_CONSERVATIVE`: the linear dispersion scale is set equal to the chosen 1e16 GeV cutoff.
- `H02-strong-uv-rg` / `LEP_SYNCHROTRON`: gamma = 1.5 is assumed; exponents of this size occur in some strongly coupled CFTs (planar N=4 SYM at lambda >= 29 with SU(4)_R preserved), but no theory containing the electron and photon is known to produce it (see research/notes-h02-uv-gamma.md).
- `H02-strong-uv-rg` / `CRAB_CHERENKOV_1P4PEV`: gamma = 1.5 is assumed; exponents of this size occur in some strongly coupled CFTs (planar N=4 SYM at lambda >= 29 with SU(4)_R preserved), but no theory containing the electron and photon is known to produce it (see research/notes-h02-uv-gamma.md).
- `H06-yukawa-mirror` / `Z_POLE_N_NU`: one light mirror neutrino is assumed for each of three mirror generations.
- `H06-smg-gap` / `EW_OBLIQUE_S`: zero is set by hand; 1+1D Fidkowski-Kitaev ED (workbench/smg_fk.py) demonstrates bilinear-free gapping in 1+1D but does not calculate 3+1D Delta S.
- `H06-smg-gap` / `Z_POLE_N_NU`: zero is set by hand; 1+1D Fidkowski-Kitaev ED does not calculate 3+1D Delta N_nu.
- `H06-smg-gap` / `NET_CHIRAL_INDEX`: the 3+1D index of 1 is set by hand; exact 8-Majorana gapping is verified only in 1+1D.
- `H07-induced-gravity` / `GW_TENSOR_POLARIZATIONS`: the Lorentzian background metric is an input; one-loop matter induces 1/G, not the spin-2 field.
- `H07-lattice-spin2-tuned` / `GW_TENSOR_POLARIZATIONS`: two separate couplings (g_E = 157.61, g_T = 47.29) are tuned by hand to criticality (failing B2 +-1% protection), splitting [100] tensor speeds (0.728 vs 0.787), while the uniform vacuum is already unstable at q = (0, 0, pi) (B5 min eig -4.00).
- `H08-rank2-vector-isotropic` / `GW_LINEAR_BIREFRINGENCE`: u_E = u_T and j_E = j_T are set by hand; cubic O_h symmetry does not force E_g = T_2g.
- `H09-rank2-universal-assumed` / `GW170817_SPEED`: exact speed universality c_GW = c_gamma is set by hand at the UV cutoff.
- `H09-rank2-universal-assumed` / `WEP_MICROSCOPE_ETA`: exact coupling universality delta_g = 0 is set by hand (no protecting equivalence principle).

Limits on derived values:

- `H05-domain-wall` / `NET_CHIRAL_INDEX`: calculated for a 4+1D bulk with a 3+1D Weyl wall (matching 2nd Chern difference = +1 across all 8 3D TRIM), free fermions without dynamical gauge fields.
- `H07-induced-gravity` / `INDUCED_G_SIGN`: positive across all tested minimal-coupling field contents, though minimal SM passes by near-cancellation (N = 4 + 45 - 48 = 1) and non-minimal scalar couplings can flip the sign.
- `H07-induced-gravity` / `VACUUM_ENERGY`: evaluated for minimal SM with hard proper-time cutoff; across all tested field contents and cutoff shapes |rho_vac| spans 1.70e+75 to 6.20e+78 GeV^4, with EW and QCD condensates omitted.
- `H07-lattice-spin2-shared` / `GW_TENSOR_POLARIZATIONS`: at g = g_T^c = 47.29 (ma = 0.5, L = 32, converged at L = 48), T_2 goes gapless before E (g_E^c = 157.61), giving only one helicity-2 mode along [100]; fails +-1% protection (B2) and uniform-vacuum stability (B5 min eig -0.50 at q = (0, 0, pi)).
- `H07-lattice-spin2-shared` / `GW_EXTRA_POLARIZATIONS`: idealised theoretical zero bound (LIGO/Virgo disfavours pure non-tensor signals rather than excluding every mixture); T_2 criticality brings two gapless helicity-+-1 vector modes along [100].
- `H07-lattice-spin2-tuned` / `GW_EXTRA_POLARIZATIONS`: idealised theoretical zero bound (not a strict mixed-signal experimental exclusion); tuning both E and T_2 brings one helicity-0 scalar and two helicity-+-1 vector modes along [100].
- `H08-rank2-scalar-cubic` / `GW_TENSOR_POLARIZATIONS`: traceless scalar-charge rank-2 U(1) at u_E/u_T = 1, j_E/j_T = 2 (symmetrized curl B_(ij)).
- `H08-rank2-scalar-cubic` / `GW_EXTRA_POLARIZATIONS`: idealised zero bound; single scalar-charge Gauss law leaves two helicity-+-1 vector modes.
- `H08-rank2-scalar-cubic` / `GW_LINEAR_BIREFRINGENCE`: order-unity benchmark (cf. Haegel et al. 2023 dimension-5 circular bounds); first curl swaps E_g <-> T_2g so c_+/c_x = sqrt(u_E j_T / u_T j_E).
- `H08-rank2-vector-cubic` / `GW_TENSOR_POLARIZATIONS`: traceless vector-charge rank-2 U(1) (Xu 2006 core) at u_E/u_T = 1, j_E/j_T = 2.
- `H08-rank2-vector-cubic` / `GW_EXTRA_POLARIZATIONS`: idealised zero bound; vector-charge Gauss law d_i E_ij = 0 plus Tr(E) = 0 kills helicities 0, +-1.
- `H08-rank2-vector-cubic` / `GW_LINEAR_BIREFRINGENCE`: double curl preserves E_g and T_2g separately (h_+ in E_g, h_x in T_2g along [001]), giving omega_+/omega_x = sqrt(u_E j_E / u_T j_T).
- `H08-rank2-vector-cubic` / `GW_DISPERSION_INDEX`: quadratic soft-graviton dispersion omega ~ k^2 replaces the leading linear term excluded by GWTC-3.
- `H08-rank2-vector-isotropic` / `GW_DISPERSION_INDEX`: even with exact isotropy assumed, quadratic vector-charge dynamics still yields omega ~ k^2.
- `H08-gu-wen-l-type` / `GW_DISPERSION_INDEX`: analytic dispersion omega ~ |k|^3 from Gu & Wen (2012, arXiv:0907.1203) L-type qubit model.
- `H09-rank2-scalar-matter` / `NEWTONIAN_POTENTIAL_INDEX`: raw periodic-box slope p = +0.82 (image-subtracted continuum slope A -> 1/(8*pi), linearly confining -G_4(r) = const + r/(8*pi) rather than -1/(4*pi*r)).
- `H09-rank2-scalar-matter` / `GW170817_SPEED`: benchmark bare UV split 0.1 (chosen input, not derived from M1) evolved to m_e under photon-only QED self-energy gamma = 2*alpha/(3*pi).
- `H09-rank2-scalar-matter` / `WEP_MICROSCOPE_ETA`: pure Ti/Pt neutron-fraction difference (0.0598) times benchmark bare coupling split 0.1 (chosen input; derived threshold is |delta_g| <= 1.17e-13).
- `H09-rank2-vector-matter` / `GW170817_SPEED`: benchmark bare UV split 0.1 evolved to m_e under photon-only QED gamma = 2*alpha/(3*pi); vector-charge Gauss law d_i E_ij = T_0j has zero monopole coupling to static rest mass T_00.
- `H09-rank2-vector-matter` / `WEP_MICROSCOPE_ETA`: pure Ti/Pt neutron-fraction difference (0.0598) times benchmark bare coupling split 0.1 (chosen input; derived threshold is |delta_g| <= 1.17e-13).
- `H10-fcc-rank4` / `GW_LINEAR_BIREFRINGENCE`: cubic FCC still has point group O_h (2 spin-2 stiffnesses, l=4 invariant); fails over S^2.
- `H10-hexagonal-rank4` / `GW_LINEAR_BIREFRINGENCE`: hexagonal D_6h has 3 independent spin-2 stiffnesses; strongly birefringent over S^2.
- `H10-icosahedral-rank4` / `GW_LINEAR_BIREFRINGENCE`: exact I_h symmetry (1 irreducible 5D spin-2 stiffness, zero l=4 invariant) forces the 4-index local stiffness tensor E_ij E_kl / B_ij B_kl isotropic across S^2 (requires isotropic curl; does NOT protect 6-index k_m k_n h_ij h_kl gradient operators; cannot exist as a periodic 3D crystal).
- `H10-icosahedral-rank6` / `GW_LINEAR_BIREFRINGENCE`: 6-index k_m k_n h_ij h_kl gradient operators contain l=6 in Sym^2(l=2) x Sym^2(l=1), giving O(1) leading birefringence even under exact I_h symmetry (e.g. (b.k)^2 (b_i b_j h_ij)^2 gives 1.87).
- `H11-linearized-fp` / `MESSENGER_PPN_BETA`: linearized spin-2 Fierz-Pauli omits the h^2 self-coupling (beta_PPN = 0, Mercury precession 57.31 arcsec/century vs GR 42.98).
- `H11-linearized-fp` / `ABELIAN_SELF_COUPLING_CLOSURE`: off-shell self-stress divergence d^mu G^(2)_{mu nu}[h] = 0.121 (|h| ~ 0.35, |k| ~ 0.5; on-shell TT-wave control gives 9.71e-13, so the decisive obstruction is off-shell abelian variation failing as O(kappa), slope 0.99).
- `H11-static-acoustic` / `MESSENGER_PPN_BETA`: static acoustic metric with g_00 = -c(r)^2 = -(1 - 2U) gives gamma_PPN = 0, beta_PPN = 0 (Mercury 28.65 arcsec/century; linear c(r) = 1 - U instead gives beta_PPN = 0.5, 21.49 arcsec/century).
- `H11-nordstrom-scalar` / `MESSENGER_PPN_BETA`: conformal Nordstrom scalar gravity gives gamma_PPN = -1, beta_PPN = 0.5 (retrograde Mercury precession -7.16 arcsec/century).
- `H12-gu-wen-n-type-quadratic-aniso` / `GW_LINEAR_BIREFRINGENCE`: conditional on the uncontrolled quadratic spin-wave expansion with generic cubic O_h coupling j_T = 2 j_E (splits h_+ in E_g and h_x in T_2g along [100]; also breaks eta^T A_J eta = 0 and activates a tachyonic [111] mode with w^2/q_comp^2 = -0.998 and 20/4096 negative momenta on a 16^3 grid).

Minimum anomalous dimension to suppress $\delta_{\text{UV}} = 0.1$ below `CRAB_CHERENKOV_1P4PEV` ($6.66 \times 10^{-20}$) from $E_{\text{Pl}}$ to $1.4\text{ PeV}$: $\gamma \ge 1.4046$ (compared against weak one-loop QED $\gamma_{\text{QED}} = 0.00465$).

Solar-limb light deflection: general relativity ($\gamma_{\text{PPN}} = 1$) gives $1.7512\text{ arcsec}$, a static acoustic metric ($\gamma_{\text{PPN}} = 0$) gives $0.8756\text{ arcsec}$, and conformal Nordström gravity ($\gamma_{\text{PPN}} = -1$) gives $0.0000\text{ arcsec}$.

Wall 2 Sakharov induced gravity (`H07-A`, $\Lambda$ fitted to $G$ and not scored): matching $G$ requires $\Lambda / E_{\text{Pl}} \in [3.07, 6.14]$ with gauge vectors and $[0.85, 0.88]$ without, while $|\rho_{\text{vac}}|$ exceeds `VACUUM_ENERGY` ($2.52 \times 10^{-47}\text{ GeV}^4$) by $6.76 \times 10^{121}\times$ to $2.46 \times 10^{125}\times$.

Wall 2 interacting lattice spin-2 channel (`H07-B`, large-$N_f$ RPA at $m a = 0.5$, converged across $L = 32, 48$): cubic symmetry splits the critical couplings ($g_T^c = 47.29$, $g_E^c = 157.61$), a $\pm 1\%$ detuning either opens an $O(0.7\,m)$ gap or drives $\mathbf{q} = \mathbf{0}$ tachyonic (`B2` fails), gapless non-tensor modes ($2$ in Run 1, $3$ in Run 2) accompany the tensor poles (`B3` fails), and zone-boundary modes at $\mathbf{q} = (0, 0, \pi)$ go tachyonic first ($\lambda_{\min} = -0.50$ and $-4.00$, `B5` fails).

Wall 2 rank-2 emergent gauge theories (`H08`, $u_E/u_T = 1$, $j_E/j_T = 2$, $L = 32$): Gauss laws restore gapless stability (`G1`, `G6` pass) and sharp pinch-point signatures (`G5` residual $< 10^{-12}$), and vector-charge traceless `M2` eliminates all non-tensor modes (`G2` passes). However, cubic anisotropy splits $h_+ \in E_g$ and $h_\times \in T_{2g}$ by $34.3\%$ (`M1`) and $34.3\%$ (`M2`) along $[100]$ (while vanishing identically along $[111]$), and both `M2` ($n \approx 2$) and Gu-Wen L-type ($n = 3$) fail linear dispersion.

Wall 2 matter coupling & WEP (`H09`, $L = 48$): scalar-charge `M1` yields a confining static potential (raw box $p = +0.84$, image-subtracted slope $A \to 1/8\pi$), while vector-charge `M2` has zero monopole coupling to static rest mass $T_{00}$. With a benchmark bare UV split of $0.1$, photon-only QED running to $m_e$ gives $|c_{\text{GW}} - c_\gamma|/c = 0.0923$ (failing `GW170817_SPEED`), and pure Ti/Pt gives $\eta = 5.98 \times 10^{-3}$ versus $7.00 \times 10^{-15}$ (`WEP_MICROSCOPE_ETA`), requiring bare neutron/proton coupling universality $|\delta_g| \le 1.17 \times 10^{-13}$.

Wall 2 non-cubic & icosahedral geometries (`H10`): all standard periodic crystals (SC, FCC, BCC, tetrahedral: $2$ stiffnesses; hexagonal: $3$) fail at $\ell = 4$ (note single-shell zero modes inflate SC/BCC/tet splits to $1.87\text{--}2.00$, with BCC = tet by inversion symmetry). Only icosahedral $I_h$ ($1$ irreducible 5D stiffness) forces 4-index local stiffness tensors isotropic across $S^2$ ($\max \Delta c / \bar{c} = 7.60 \times 10^{-16}$), whereas 6-index $k_m k_n h_{ij} h_{kl}$ gradient operators still contain $\ell = 6$ at leading order ($\max = 1.83$). Random bond networks decay as $N^{-0.52}$ with nonzero finite-sample variance.

Wall 2 nonlinear self-interaction & Deser closure (`H11`): linearized Fierz-Pauli ($\gamma = 1$, $\beta = 0$: Mercury $57.31''$/century), static acoustic ($0, 0$ for $g_{00} = -(1-2U)$: $28.65''$/century; linear $c = 1-U$ gives $\beta = 0.5$, $21.49''$/century), and Nordström ($-1, 0.5$: $-7.16''$/century) all fail `MESSENGER_PPN_BETA` ($|\beta - 1| \le 1.05 \times 10^{-4}$). On generic off-shell 4D perturbations, linearized Bianchi holds up to $O(\kappa_{\text{exp}}^2)$ truncation ($\max |\partial^\mu G^{(1)}_{\mu\nu}| = 1.70e-11$), off-shell quadratic self-stress is non-conserved ($\max |\partial^\mu G^{(2)}_{\mu\nu}| = 0.121$; on-shell colliding TT-wave control gives $9.71e-13$), and abelian gauge variation fails linearly as $O(\kappa)$ (log-log slope $0.99$), whereas full non-abelian diffeomorphisms cancel the residual to machine precision ($2.88e-17$; covariant Bianchi $1.30e-18$). `STRONG_FIELD_MERGER` remains `open`.

Wall 2 Gu-Wen (2012) N-type model (`H12`, primary LaTeX audit of `arXiv:0907.1203`): at generic momentum `(0.7, 1.3, 2.1)`, `[Q, eta]` vanishes (`9.16e-16`), `V_g Q^T = 0` (`3.26e-16`), while `[Q, rho]` (`4.63`) and `[eta, A_J]` (`4.46`) confirm `[H_U, H_g] != 0` and `[H_U, H_J] != 0`. In the uncontrolled quadratic spin-wave expansion with fine-tuned `j_T = j_E`, exact trace invariants confirm 4 zero modes (char-poly tail `1.08e-09` over `12^3` momenta) and 2 isotropic linear modes near `(pi, pi, pi)` (`c = 1.0000`, `n = 1.0000`), though unprojected `A` retains a permanent conformal-factor negative eigenvalue `-0.25` (`V_g` min `-5.00`). Generic cubic coupling `j_T = 2 j_E` splits `[100]` modes by `34.3%` (failing `GW_LINEAR_BIREFRINGENCE`) and breaks `eta^T A_J eta = 0`, activating a tachyonic `[111]` branch (`w^2/q_comp^2 = -0.998`). Full `L >= 2` ED is classically intractable (`n_G = 2`: `2^48` states, `4.50` PB; `n_G = 3`: `10^{22.9}` states); periodic `L = 1` ED tests only the algebra (accidentally commuting at `n_G = 2`, strongly non-commuting at `n_G = 3`: `||[H_U, H_J]|| = 815.0`, `||[H_U, H_g]|| = 164.3`, gap `6.69`). All four full-model `H12` gates remain `open`.

Wall 3 mirror-fermion decoupling: three Yukawa mirror generations (12 doublets) give $\Delta S = 0.6366$ (versus PDG 2024 free-$U$ `EW_OBLIQUE_S` $\le 0.23$, failing by $2.77\times$); one generation alone gives $0.2122$ (marginally below $0.23$). In 4+1D free-fermion Kaplan domain-wall calculations (`workbench/domain_wall_4d.py`), the $s = 0$ wall carries boundary Weyl index `1` matching the 4+1D bulk 2nd-Chern difference `1` with isotropic 3+1D Weyl speed $v = 1.000000$ (max anisotropy $4.44e-07$). Exact 1+1D Fidkowski-Kitaev 8-Majorana ED (`workbench/smg_fk.py`) confirms a unique gapped symmetric singlet at $w = 1$ (ground energy `-14.0`, gap `14.0`, max bilinear VEV `0.0e+00`), while 3+1D `H06-smg-gap` passes remain `assumed` inputs.

## Wall 4 Joint Candidate Scorecard (Protocol H13)

Strict no-laundering aggregation across Walls 1, 2, and 3: `fail-derived > fail-assumed > open > pass-assumed > pass-derived > pass-reference`. An `assumed` pass never overrides a `derived` failure, and unmodeled sectors score `open`.

| Candidate | Wall 1 | Wall 2 | Wall 3 | Joint | Worst margin | Binding check |
| --- | --- | --- | --- | --- | --- | --- |
| `C01-asymmetric-lattice` | fail-assumed | fail-derived | fail-derived | **fail-derived** | `10^4.6x` | `H03-static-acoustic/CASSINI_PPN_GAMMA` |
| `C02-symmetric-lattice-weak-qed` | fail-derived | fail-derived | fail-derived | **fail-derived** | `10^18.1x` | `H02-weak-qed-rg/CRAB_CHERENKOV_1P4PEV` |
| `C03-acoustic-bec-superfluid` | fail-derived | fail-derived | fail-derived | **fail-derived** | `10^18.1x` | `H02-weak-qed-rg/CRAB_CHERENKOV_1P4PEV` |
| `C04-sakharov-induced-gravity` | fail-derived | fail-derived | pass-derived | **fail-derived** | `10^125.1x` | `H07-induced-gravity/VACUUM_ENERGY` |
| `C05-lattice-spin2-rpa` | pass-derived | fail-derived | fail-derived | **fail-derived** | `10^0.3x` | `H07-lattice-spin2-shared/GW_TENSOR_POLARIZATIONS` |
| `C06-rank2-vector-cubic` | fail-derived | fail-derived | open | **fail-derived** | `10^18.1x` | `H02-weak-qed-rg/CRAB_CHERENKOV_1P4PEV` |
| `C07-rank2-icosahedral` | fail-derived | fail-derived | open | **fail-derived** | `10^18.1x` | `H02-weak-qed-rg/CRAB_CHERENKOV_1P4PEV` |
| `C08-gu-wen-l-type` | open | fail-derived | open | **fail-derived** | `10^2.0x` | `H08-gu-wen-l-type/GW_DISPERSION_INDEX` |
| `C09-gu-wen-n-type` | open | open | open | **open** | `n/a` | `unmodeled` |
| `C09b-gu-wen-n-type-quad` | open | fail-derived | open | **fail-derived** | `10^14.5x` | `H12-gu-wen-n-type-quadratic-aniso/GW_LINEAR_BIREFRINGENCE` |
| `C10-domain-wall-yukawa` | pass-derived | open | fail-derived | **fail-derived** | `10^0.4x` | `H06-yukawa-mirror/EW_OBLIQUE_S` |
| `C11-smg-strong-uv-ideal` | pass-assumed | pass-assumed | pass-assumed | **pass-assumed** | `n/a` | `H02-strong-uv-rg/LEP_SYNCHROTRON` |
| `C12-sm-plus-gr-control` | pass-reference | pass-reference | pass-reference | **pass-reference** | `n/a` | `H04-spin2-gr/GW170817_SPEED` |
