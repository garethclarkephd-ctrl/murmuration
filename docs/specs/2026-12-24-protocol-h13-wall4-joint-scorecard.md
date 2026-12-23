---
project: murmuration
status: active
date: 2026-12-24
---

# Research Protocol H13: Wall 4 Joint Candidate Scorecard

The scoring rules, candidate set, and expected outcomes below are fixed before any `H13` code is written. Any change
after the first run must be recorded in Section 7 with its reason.

## 1. Question and Motivation

Protocols `H01`–`H12` test emergent-substrate proposals against **Wall 1** (Lorentz invariance & species universality),
**Wall 2** (emergent spin-2 Einstein dynamics vs analogue gravity), and **Wall 3** (chiral fermions & mirror decoupling)
separately. Because no single model is evaluated across all three walls in the same row of
`research/falsification-matrix.md`, a reader can easily overestimate partial successes (e.g. a rank-2 gauge theory that
solves polarization count in Wall 2 while leaving Wall 1 species universality and Wall 3 chiral fermions unaddressed).

`H13` introduces a deterministic **Wall 4 joint candidate scorecard** that evaluates every major emergent-substrate
archetype simultaneously across all three walls — strictly reusing existing `derived`, `assumed`, `reference`, and
`open` verdicts without double-counting, hand-waving, or upgrading an `assumed` / `open` gate to `pass`.

## 2. Candidate Archetypes

| Candidate ID | Short description | Primary Wall 1 source | Primary Wall 2 source | Primary Wall 3 source |
| --- | --- | --- | --- | --- |
| `C01-asymmetric-lattice` | Parity-broken lattice, generic UV scale $10^{16}$ GeV | `H01-asymmetric-gut` | `H03-static-acoustic` (not addressed) | `H05-naive-lattice` |
| `C02-symmetric-lattice-weak-qed` | Inversion-symmetric Planck lattice, weak QED running | `H01-symmetric-planck` + `H02-weak-qed-rg` | `H03-static-acoustic` | `H05-naive-lattice` |
| `C03-acoustic-bec-superfluid` | Phononic superfluid / BEC analogue gravity | `H01-symmetric-planck` + `H02-weak-qed-rg` | `H03-static-acoustic` + `H04-scalar-bec-backreaction` | `H05-naive-lattice` |
| `C04-sakharov-induced-gravity` | One-loop SM matter on assumed background metric | `H02-weak-qed-rg` (unprotected) | `H07-induced-gravity` | `H05-domain-wall` (if extra dim.) / `open` |
| `C05-lattice-spin2-rpa` | Metric-free 3D cubic matter with attractive spin-2 channel | `H01-symmetric-planck` | `H07-lattice-spin2-shared` | `H05-naive-lattice` |
| `C06-rank2-vector-cubic` | Traceless vector-charge rank-2 $\mathrm{U}(1)$ (`M2`) on cubic lattice | `H02-weak-qed-rg` | `H08-rank2-vector-cubic` + `H09-rank2-vector-matter` + `H11-linearized-fp` | `open` (bosonic model) |
| `C07-rank2-icosahedral` | Traceless rank-2 $\mathrm{U}(1)$ on $I_h$ quasicrystal/cluster | `H02-weak-qed-rg` | `H10-icosahedral-rank4` + `H10-icosahedral-rank6` + `H09-rank2-vector-matter` | `open` (bosonic model) |
| `C08-gu-wen-l-type` | Gu & Wen (2012) L-type qubit model ($\omega \propto \lvert k\rvert^3$) | `open` | `H08-gu-wen-l-type` | `open` (bosonic model) |
| `C09-gu-wen-n-type` | Gu & Wen (2012) strongly-interacting N-type qubit model | `open` | `H12-gu-wen-n-type` + `H12-gu-wen-n-type-quadratic-aniso` | `open` (bosonic model) |
| `C10-domain-wall-yukawa` | 4+1D domain wall / 3+1D Yukawa mirror sector (fermions only) | `H01-symmetric-planck` | `open` (no gravity sector) | `H05-domain-wall` + `H06-yukawa-mirror` |
| `C11-smg-strong-uv-ideal` | Best-case composite: symmetric lattice + strong UV + SMG + isotropic GR | `H01-symmetric-planck` + `H02-strong-uv-rg` (`assumed`) | `H08-rank2-vector-isotropic` (`assumed`) + `H09-rank2-universal-assumed` (`assumed`) | `H06-smg-gap` (`assumed` / 1+1D only) |
| `C12-sm-plus-gr-control` | Standard Model + nonlinear General Relativity (control) | Exact Lorentz invariance (`reference`) | `H03-einstein-gr` + `H04-spin2-gr` + `H09-linearized-gr-control` + `H11-einstein-gr-control` | Chiral SM (`reference`) |

## 3. Joint Aggregation Rules (Strict No-Laundering Rule)

Each candidate is evaluated on a fixed set of **wall-level predicates** derived purely from `workbench.scoring.run_all_scores()`:

1. **Per-wall status** for $W \in \{\text{Wall 1}, \text{Wall 2}, \text{Wall 3}\}$ is determined by the **worst** constituent check:
   - `fail-derived` if **any** constituent check is `fail` with `basis == "derived"` (cannot be overridden by `assumed` or `pass` elsewhere in the same wall).
   - `fail-assumed` if no `fail-derived`, and at least one `fail` with `basis == "assumed"`.
   - `open` if no `fail`, and at least one constituent check is `open` (or the archetype provides no model for that wall).
   - `pass-assumed` if no `fail`/`open`, and at least one `pass` with `basis == "assumed"`.
   - `pass-derived` if every constituent check is `pass` with `basis == "derived"`.
   - `pass-reference` if every constituent check is `pass` with `basis == "reference"`.
2. **Overall joint verdict** across Walls 1, 2, and 3 uses the exact same worst-of lattice:
   - Any `fail-derived` on any wall $\implies$ candidate overall verdict is **`fail-derived`**.
   - **Rule against hiding missing sectors:** a bosonic gravity model (`C06`–`C09`) with no fermion sector scores `open` on Wall 3 — never `pass` — and even a candidate that clears every derived wall test still gets `pass-assumed` if any required mechanism is `assumed` (`C11`).
3. **Failure-count metrics** (for quantitative ranking without hiding `open` walls):
   - `(n_pass_derived, n_pass_assumed, n_fail_derived, n_open)` per candidate.
   - `worst_margin_log10`: $\max \log_{10}(\text{predicted} / \text{limit})$ across upper-bound failures (or $-\log_{10}$ for lower-bound failures), reported separately from `open` counts so unmeasured/unmodeled walls never silently contribute `0`.

## 4. Expected Outcomes (Fixed Before Implementation)

- **Zero emergent candidates (`C01`–`C10`) achieve `pass-derived` across all three walls.**
- **Every model with a quantitative Wall 2 dynamics calculation (`C03`–`C07`, `C09` conditional) hits at least one `fail-derived` obstruction** (spatial curvature, extra modes, vacuum energy, cubic/rank-6 birefringence, confining/missing rest-mass force, WEP, or nonlinear self-coupling/PPN $\beta$).
- **`C11` (the best-case composite) clears the matrix only via `assumed` inputs**, explicitly isolating the exact minimal list of unproven assumptions required for an emergent theory of everything to survive all three walls simultaneously (updated once Tracks A, B, and C report!).
- **Only `C12` (`SM + GR` control)** achieves `pass-reference` across all three walls.

## 5. Diagnostics (ADR 0002)

- **Primary exact invariant view (`16-h13-wall4-joint-scorecard.png`):**
  A structured **candidate $\times$ wall matrix heatmap** with distinct discrete encodings for `pass-reference`, `pass-derived`, `pass-assumed`, `open`, `fail-assumed`, and `fail-derived`, annotated directly with the binding constraint ID and worst failure multiple (e.g. `1.3e18x`, `1.2e125x`, `34.3%`, `4.5 PB`).
- **Companion residual / assumption-burden panel:**
  Side-by-side stacked bar chart counting `(derived passes, assumed passes, open gates, derived fails)` per candidate, making immediately visible why `C11` is not a derived pass and why `C06`–`C09` remain incomplete across walls.

## 6. Integration Points (Single Sequential Pass)

After Tracks A (`H06-SMG` 1+1D ED), B (`H05` 4+1D domain wall), and C (`H02` strong-UV $\gamma$ audit) complete:

1. Create `workbench/wall4_scorecard.py` and `tests/test_wall4_scorecard.py` implementing the exact aggregation rules above over `run_all_scores()`.
2. Wire `H13` summary table into `workbench/scoring.py` (appended after the existing matrix without altering `H01`–`H12` rows, keeping `H13` purely an exact aggregation over scored checks).
3. Add `_plot_h13_wall4_joint_scorecard` -> `outputs/16-h13-wall4-joint-scorecard.png` in `workbench/plots.py`.
4. Update `README.md`, `research/falsification-matrix.md`, `tests/test_cli.py`, and `scratch/docs/roadmap.md`.

## 7. Changes After First Result

- **Tracks A, B, and C integrated alongside `H13`:**
  - *Track A (`workbench/smg_fk.py`, commit `c042d5c`):* exact 1+1D Fidkowski–Kitaev 8-Majorana ED verifies bilinear-free gapping at $w = 1$ (gap $14.0$, unique singlet, all 28 bilinears $0$), with no finite $W_c$ in the 2- and 4-site chains; does not compute 3+1D `EW_OBLIQUE_S` or `Z_POLE_N_NU`, so `H06-smg-gap` and `C11` remain `assumed`.
  - *Track B (`workbench/domain_wall_4d.py`, commit `d520c90`):* upgrades `H05-domain-wall` / `NET_CHIRAL_INDEX` from the 2+1D analogue to the full **4+1D bulk / 3+1D Weyl boundary** calculation (boundary index $+1$ matching 2nd-Chern difference $+1$ across all 8 3D TRIM; free fermions without dynamical gauge fields).
  - *Track C (`research/notes-h02-uv-gamma.md`):* confirms $\gamma \ge 1.4046$ is allowed by unitarity (e.g. planar $\mathcal{N}=4$ SYM Konishi at $\lambda \gtrsim 29$ with $SU(4)_R$ preserved) but not derived for the SM electron and photon, so `H02-strong-uv-rg` and `C11` remain `assumed`.
- **Post-review fixes (`fix(h13)`):**
  - Scoped `worst_margin_log10` to the binding status class in both `_aggregate_wall` and `evaluate_wall4_scorecard` (fixing `C10-domain-wall-yukawa`, which previously paired `fail-assumed` `Z_POLE_N_NU`'s $10^{2.4}\times$ margin with `fail-derived` `EW_OBLIQUE_S`'s label instead of $10^{0.4}\times$).
  - Split `C09-gu-wen-n-type` (full model, strictly **`open`** across all three walls) from `C09b-gu-wen-n-type-quad` (conditional on the uncontrolled quadratic spin-wave expansion, `fail-derived` $10^{14.5}\times$), so the heatmap never presents the full N-type model as unconditionally falsified.
  - Replaced `C12-sm-plus-gr-control`'s Wall 1 selector with `H04-spin2-gr/GW170817_SPEED` rather than reusing the Wall 3 $\operatorname{Tr}[Y^3] = 0$ anomaly check on Wall 1.
- No aggregation lattice rules changed from Section 3.

## References

- All underlying empirical limits and theoretical models are documented in Protocols `H01`–`H12` and `research/01`–`04`.
