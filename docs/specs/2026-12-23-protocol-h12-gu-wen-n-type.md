---
project: murmuration
status: active
date: 2026-12-23
---

# Research Protocol H12: Gu–Wen (2012) Strongly-Interacting N-Type Qubit Model

The gates and expected outcomes below are fixed before any H12 code is written. A change after the first result must be
recorded in section 7 with its reason.

## 1. Question and Hypotheses

In `H08`, Gu & Wen's (2012, `arXiv:0907.1203`) **L-type** qubit model was scored analytically as failing linear
dispersion ($\omega \propto |k|^3$). Their **N-type** model — designed specifically to yield **linear** dispersion
($\omega \propto k$) for emergent helicity-$\pm 2$ gravitons using a strongly-interacting quantum rotor/qubit
construction — has remained **`open`** because the authors explicitly noted that no simple semiclassical expansion
controls its low-energy dynamics.

`H12` sets a strict, honest verification bar before claiming *either* a pass or a refutation of the N-type model:

- **Hypothesis:** Under a controlled non-quadratic numerical approximation (starting with the exact microscopic
  N-type Hamiltonian parsed from `arXiv:0907.1203`), we will test whether small-system exact diagonalization (ED) and
  large-rotor/Gaussian variational approximations **converge** to a gapless, pure helicity-$\pm 2$, linear-dispersion
  ($n = 1.00 \pm 0.02$) phase — or remain finite-size / approximation-limited and therefore **`open`**.

## 2. Staged Methodology (No Uncontrolled Approximations)

1. **Stage 1 — Source equation audit (prerequisite before coding):**
   Parse and verify the exact microscopic N-type lattice Hamiltonian $H_N$ directly from `arXiv:0907.1203` (not from
   secondary summaries), recording exact Hilbert-space dimension per link/vertex, symmetry group, and the spin-wave /
   quantum-freeze approximation the authors apply.
2. **Stage 2 — Small-cluster exact check (benchmark against approximation):**
   Construct $H_N$ explicitly on the smallest periodic cubic cluster (or 1-plaquette / 2-site reduced cell if full
   $L=2$ exceeds ED memory), verifying Hermiticity, symmetries, and conserved charges (Gauss-law operators).
   Compare ED low-lying excitation gaps and dispersion against Gu & Wen's spin-wave / quantum-freeze approximation.
3. **Stage 3 — Effective low-energy dispersion & polarization test:**
   If Stage 2 validates the spin-wave / variational ansatz (relative error on low-lying gaps decreasing with rotor
   cutoff $S$ or cluster size), extract:
   - gaplessness $\omega(\mathbf{0})$,
   - dispersion exponent $n$ along $[100]$, $[110]$, $[111]$,
   - helicity-$\pm 2$ vs extra $(0, \pm 1)$ mode counts,
   - cubic birefringence $\lvert c_+ - c_\times \rvert / \bar{c}$ (testing whether N-type suffers the same $E_g \oplus T_{2g}$ split as `H08`!).

## 3. Quantitative Gates (Strict Convergence Rule)

**Honesty rule:** A gate is scored `pass` or `fail` **only** if two consecutive approximation levels (e.g. rotor
truncation $S$ vs $S+1$, or cluster sizes) agree on the outcome within tolerance. Otherwise the gate **stays `open`**
with the explicit convergence gap recorded.

| Gate | Criterion | Basis if scored | Expected |
| --- | --- | --- | --- |
| **GW-N1 Source audit** | Exact $H_N$ terms and Gauss-law commutators verified against `arXiv:0907.1203` | derived | prerequisite |
| **GW-N2 Gapless & stable** | $\omega(\mathbf{0}) \to 0$ with no negative eigenvalues across tested momenta | derived / open | likely `open` unless ED + variational converge |
| **GW-N3 Polarization count** | Exactly 2 helicity-$\pm 2$ modes, 0 extra modes | derived / open | `open` pending Stage 2–3 |
| **GW-N4 `GW_DISPERSION_INDEX`** | $\lvert n - 1\rvert \le 0.02$ along $[100]$, $[110]$, $[111]$ | derived / open | `open` (key claim of N-type) |
| **GW-N5 `GW_LINEAR_BIREFRINGENCE`** | $\lvert c_+ - c_\times \rvert / \bar{c}$ under generic cubic perturbation | derived / open | **expected fail** (even if linear, cubic $E_g \oplus T_{2g}$ symmetry remains!) |

## 4. Diagnostics (ADR 0002)

- **Primary exact invariant view:** Low-lying excitation energies resolved by exact momentum $\mathbf{q}$ and cubic
  irrep ($E_g$, $T_{2g}$, $A_1$, $T_1$) on the cluster/ansatz, plus helicity simplex weights $(w_0, w_{\pm 1}, w_{\pm 2})$.
- **Companion SVD / residual panel:** Error residual between ED and Gu & Wen's spin-wave/quantum-freeze spectrum vs
  truncation cutoff $S$ and cluster size — exposing immediately if the approximation diverges or misses a gap.

## 5. Interpretation Fixed in Advance

| Outcome | Conclusion |
| --- | --- |
| ED and variational agree: `GW-N2`, `N3`, `N4` pass; `N5` fails | N-type genuinely produces linear helicity-$\pm 2$ modes, yet still hits the cubic $E_g \oplus T_{2g}$ birefringence wall (`H08`/`H10`) |
| ED and variational disagree / finite-size gaps stay open | Leave `H12` **`open`** in the falsification matrix — honest non-confirmation is preferable to an uncontrolled claim |
| ED shows a finite gap or wrong dispersion ($n \neq 1$) converging with $S$ | Refutes the N-type linear-graviton claim within the tested parameter window |

## 6. Explicit Scope Warning

Full 3D strongly-interacting lattice qubit models can have Hilbert spaces scaling as $d^{3 L^3}$, far beyond laptop ED.
`H12` is therefore designed to **fail safe to `open`** if tractable ED/variational checks cannot achieve controlled
convergence, documenting the exact compute requirement needed (e.g. tensor-network / QMC study) for a future follow-on.

## 7. Changes After First Result

Stage 1 source audit (`arXiv:0907.1203`, `lqgrv.tex` lines 1633–1739 and 2281–2555) and implementation
(`workbench/gu_wen_n_type.py`, `tests/test_gu_wen_n_type.py`, `outputs/15-h12-gu-wen-n-type.png`) recorded the
following verified findings and deviations:

1. **Three typos in published `lqgrv.tex`:**
   - Line 2345 (`H_J'`): writes $-\frac{1}{2}\sum_a (L^{aa})^2$ instead of $-\frac{1}{2}(\sum_a L^{aa})^2$ (lines 2354
     and 2461 use the correct trace-squared form).
   - Line 2504 (quadratic $\mathcal{L}$): writes $+\theta^T\{\tilde g M_g + 8\tilde U_1 M_{U1}\}\theta$ instead of $-$.
   - Lines 2475 vs 2530 (`M_{U1}` vs `M_{U2}`): swaps $U_1$ and $U_2$ relative to Eq. `HUC` (line 1732), where $U_1$
     penalises $Q(L)$ and $U_2$ penalises $\eta(\theta)$.
   Operators in `workbench/gu_wen_n_type.py` are derived directly from the real-space definitions of $Q$, $\eta$,
   $\rho^a_b$, $H_J$, and $H_g$ (matching the published $M_g$ matrix to `0.0`).
2. **Exact trace-invariant roots vs Jordan-block rounding:** Naive `eigvals(4 A V)` on the rank-2 isotropic matrix
   returns $O(10^{-6})$ complex/negative noise from $\epsilon_{\text{mach}}^{1/3}$ splitting of the four-fold zero
   eigenvalue. Using trace invariants verifies $4$ exact zero modes (`max_charpoly_zero_tail < 1e-9` across $16^3$
   momenta) and $0 \le \omega^2 \le 12$ at $j_T = j_E$, while the unprojected 6D kinetic matrix retains a permanent
   negative eigenvalue $-0.25$ at $(\pi, \pi, \pi)$ for any $U_1$ (and $V_g$ drops to $-5.0$ at $\mathbf{k} = \mathbf{0}$).
3. **Generic cubic coupling ($j_T \neq j_E$):** Added conditional row `H12-gu-wen-n-type-quadratic-aniso` scoring
   `GW_LINEAR_BIREFRINGENCE = 0.3431` (`fail`, `derived`) under the uncontrolled quadratic expansion at $j_T = 2 j_E$.
   Breaking $j_T = j_E$ also breaks the exact null identity $\eta^T A_J \eta = 16(j_T/j_E - 1)(c_{xy}^2 + c_{yz}^2 +
   c_{zx}^2) = 0$, waking up a tachyonic third mode along $[111]$ ($\omega^2/q_{\text{comp}}^2 = -0.998$ at
   $q_{\text{comp}} = 0.02$; $20/4096$ negative momenta on a $16^3$ grid; at $j_T = 0.5 j_E$, $4030/4096$ negative
   momenta with $\min \omega^2 = -46.0$).
4. **Classical ED memory wall and `L = 1` benchmark:** Full periodic $L = 2$ requires $n_G^{48}$ states ($4.50\text{ PB}$
   at $n_G = 2$ for one `complex128` vector; $10^{22.9}$ states at $n_G = 3$). Compactified $L = 1$ ED checks only
   the algebra (not finite-$\mathbf{k}$ dispersion), revealing accidental commutativity at $n_G = 2$ ($W_L^2 = W_\theta^2
   = I$) and strong non-commutativity with a finite gap at $n_G = 3$ ($\|[H_U, H_J]\| = 815.0$, $\|[H_U, H_g]\| = 164.3$,
   gap $6.69$). All four full-model `H12-gu-wen-n-type` gates remain honestly `open`.

## References

- Gu, Z.-C., & Wen, X.-G. (2012). Emergence of helicity $\pm 2$ modes (gravitons) from qubit models. *Nuclear Physics B*, 863, 90–129. arXiv:0907.1203.
