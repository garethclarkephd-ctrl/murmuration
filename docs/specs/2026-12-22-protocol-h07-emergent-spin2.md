---
project: murmuration
status: active
date: 2026-12-22
---

# Research Protocol H07: Does Spin-2 Gravity Emerge, or Is It Put In?

The gates and expected outcomes below are fixed before any code is written. A change after the first result must be
recorded in section 7 with its reason.

## 1. Question and Hypotheses

Wall 2 of the falsification matrix has no emergent candidate that supplies gravity: only general relativity, the
control, passes. H07 scores two routes and records what each one assumes.

- **H07-A, induced gravity (Sakharov 1967; Visser 2002).** One-loop matter on a background metric generates an
  Einstein-Hilbert term. Hypothesis: a cutoff near $E_{\text{Pl}}$ can reproduce the measured $G$, but the same cutoff
  gives a vacuum energy far above the observed value, and the metric is an input.
- **H07-B, interacting lattice matter.** Lattice matter with no metric is given an attractive interaction in the spin-2
  channel. Hypothesis: a massless spin-2 mode appears only when the coupling is tuned to a critical value, and it brings
  extra polarizations with it.

## 2. Part A: Induced Gravity

**Model.** For a proper-time cutoff $\Lambda$, minimal coupling and flat-space field counts $N_0$ (real scalars),
$N_{1/2}$ (Weyl fermions) and $N_1$ (gauge vectors):

$$\frac{1}{G} = \frac{\Lambda^2}{12\pi} N, \qquad N = N_0 + N_{1/2} - 4 N_1, \qquad
|\rho_{\text{vac}}| = \frac{c\, |n_B - n_F|}{32\pi^2} \Lambda^4 .$$

Here $n_B$ and $n_F$ count bosonic and fermionic degrees of freedom, and $c$ depends on the cutoff shape ($1/2$ for a
hard cutoff, $1$ for $e^{-1/(s\Lambda^2)}$). The weights $1, 1, -4$ must be derived in the tests from the heat-kernel
traces, not typed in. The vector weight includes a contact term whose physical meaning is disputed, so
results are also reported without vectors ($N = 49$ and $52$ for the two Standard Model cases).

Both cutoff shapes give the same $1/G$ coefficient, so they change only $\rho_{\text{vac}}$. Its overall sign depends on the
regulator: a covariant proper-time cutoff and a three-dimensional zero-point sum give opposite signs. Gate A3 therefore
uses $\lvert\rho_{\text{vac}}\rvert$. Electroweak and QCD condensate contributions are left out.

**Inputs.** Three field contents: one real scalar; the Standard Model without right-handed neutrinos
($N = 4 + 45 - 48 = 1$); and with three ($N = 4$). Two cutoff shapes. $\Lambda$ is fitted to $G$, so matching $G$ is
never scored as a pass.

| Gate | Criterion | Basis if scored | Expected |
| --- | --- | --- | --- |
| A1 | $\Lambda$ needed for the measured $G$, reported as a range over all inputs | not scored | $3.1$ to $6.1\,E_{\text{Pl}}$ with vectors; $0.85$ to $0.88\,E_{\text{Pl}}$ without |
| A2 | sign of $1/G$ is positive for every field content | derived | passes, but by near-cancellation in the Standard Model |
| A3 | $\lvert\rho_{\text{vac}}\rvert \le \rho_{\text{obs}} \approx 2.6 \times 10^{-47}\text{ GeV}^4$ without a counterterm | derived | fails by about $10^{121}$ to $10^{126}$ |
| A4 | two tensor polarizations | assumed | the metric is an input, so this cannot count as emergence |

## 3. Part B: Spin-2 Mode in Lattice Matter

**Model.** A massive real scalar in continuous time on a periodic 3D cubic spatial lattice ($a = 1$, size $L^3$), with
free dispersion $\omega_{\mathbf{k}}^2 = m^2 + \sum_{i=1}^3 4 \sin^2(k_i / 2)$, $N_f$ flavours, and the interaction
$-\frac{1}{2 N_f} \sum_x (g_E\, O_E \cdot O_E + g_T\, O_T \cdot O_T)$. Here
$O_{ij}(x) = (\partial_i \phi)(\partial_j \phi) - \frac{1}{3} \delta_{ij} \sum_l (\partial_l \phi)^2$ is projected onto
five Frobenius-orthonormal symmetric traceless basis matrices $e^a$ ($\operatorname{Tr}(e^a e^b) = \delta_{ab}$):

- $O_E$ ($a = 1, 2$): $e^1 = \frac{1}{\sqrt{2}}\operatorname{diag}(1, -1, 0)$ and
  $e^2 = \frac{1}{\sqrt{6}}\operatorname{diag}(1, 1, -2)$;
- $O_T$ ($a = 3, 4, 5$): $e^a = \frac{1}{\sqrt{2}}(\hat{\imath}\hat{\jmath} + \hat{\jmath}\hat{\imath})$ for
  $(i, j) \in \{(1, 2), (1, 3), (2, 3)\}$,

with $O_a(x) = \operatorname{Tr}[e^a O(x)]$, so $\sum_{a=1}^5 O_a^2 = \sum_{i,j} O_{ij} O_{ij}$ and $g_E = g_T = g$
matches $-\frac{g}{2 N_f} \sum_x O_{ij} O_{ij}$ without off-diagonal weight distortion.

**Discretization and mass.** The primary spatial derivative is the site-centred symmetric difference
$\partial_i \phi(x) = \frac{1}{2}[\phi(x + \hat{\imath}) - \phi(x - \hat{\imath})]$, which transforms in $O_h$ around a
single lattice site. To check that conclusions are not artefacts of central-difference doubling, the static stability
gate B5 is also evaluated with the forward difference $\Delta_i^+ \phi(x) = \phi(x + \hat{\imath}) - \phi(x)$ at
$L = 24$. The primary bare mass is $m a = 0.5$ ($m L \ge 8$ across $L \ge 16$), with a mass-sensitivity check at
$m a = 0.25$, $L = 32$.

At leading order in $1/N_f$ the collective modes solve $\det[1 - \mathbf{g}\,\Pi(\omega, \mathbf{q})] = 0$, where $\Pi$
is the $5 \times 5$ response matrix of the free theory and $\mathbf{g} = \operatorname{diag}(g_E, g_E, g_T, g_T, g_T)$.

**Couplings tested.** The two sets generally reach $\mathbf{q} = \mathbf{0}$ criticality at different couplings,
$g_E^c = 1 / \Pi_E(0, \mathbf{0})$ and $g_T^c = 1 / \Pi_T(0, \mathbf{0})$.

- **Run 1, one coupling:** $g_E = g_T = g$, raised to $\min(g_E^c, g_T^c)$.
- **Run 2, two couplings:** $g_E = g_E^c$ and $g_T = g_T^c$, the only case where all five $\mathbf{q} = \mathbf{0}$
  components become gapless together.

Needing two separate tunings counts against emergence and is reported with gate B2. Because $m > 0$, the two-particle
continuum at $\mathbf{q} = \mathbf{0}$ starts at $\omega = 2m$ and a massless bound mode cannot be confused with its
edge.

**Control.** At $g = 0$ there must be no mode below the continuum. This is guaranteed for free matter, so it checks the
code and is not scored as a result.

| Gate | Criterion | Expected |
| --- | --- | --- |
| B1 Existence | at the critical coupling of the run, a mode has gap $\omega(0) < 10^{-3}\, m$ | passes, by tuning |
| B2 Protection | the mode stays below that gap when each tuned coupling moves by $\pm 1\%$, one at a time | fails |
| B3 Polarization count | exactly two gapless modes at small $\mathbf{q}$, both helicity $\pm 2$ | fails: helicity $0$ and $\pm 1$ also present |
| B4 Dispersion | $\omega \propto \lvert\mathbf{q}\rvert^{n}$ with $n = 1.00 \pm 0.02$ | open |
| B5 Stability | at the critical coupling, no eigenvalue of $1 - \mathbf{g}\,\Pi(0, \mathbf{q})$ is below $-10^{-6}$ at any lattice $\mathbf{q}$ | open |

**Rules for a valid result.**

1. Lattice sizes $L = 16, 24, 32, 48$. A gate counts only if its outcome is the same for the two largest.
2. Fits use $\mathbf{q}$ along $[100]$, $[110]$ and $[111]$, reported separately. Helicity is an exact label only
   along $[001]$-type axes up to the cubic symmetry, so B3 is judged on $[100]$ and checked on the other two.
3. B1 alone is not emergent gravity. A route counts as an emergent spin-2 candidate only if B1, B2, B3 and B5 pass and
   $n = 1$, within the same run.
   For B5, a negative static eigenvalue means a perturbation at that $\mathbf{q}$ grows, i.e. $\omega^2 < 0$.
4. `GW170817_SPEED` stays `open` unless B4 passes and the matter and spin-2 speeds are both calculated.

## 4. Scoring

- The `GW_TENSOR_POLARIZATIONS` bound only requires at least two modes, so extra modes would pass it. Add
  `GW_EXTRA_POLARIZATIONS` (upper bound $0$ massless non-tensor modes) before scoring Part B. This is an idealised
  theoretical criterion, not a measured limit: LIGO/Virgo tests mainly disfavour purely non-tensor signals and do not
  exclude every mixture. The row must say so.
- Add `VACUUM_ENERGY` for gate A3.
- Every new row carries a `derived`, `assumed` or `reference` label and a note on its limits.

## 5. Interpretation Fixed in Advance

| Outcome | Conclusion |
| --- | --- |
| A3 fails, A4 assumed | induced gravity explains the size of $G$, not the origin of the metric |
| B5 fails at the $\mathbf{q} = \mathbf{0}$ critical coupling | a finite-$\mathbf{q}$ (staggered / zone-boundary) mode condenses at smaller coupling and breaks the uniform vacuum before a massless spin-2 mode can form |
| B1 and B5 pass, B2 or B3 fails in both runs | this interaction gives a tuned critical point, not gravity; a protecting gauge symmetry is needed |
| B1 fails | no spin-2 mode in this model; nothing follows for other interactions |
| B1, B2, B3 and B5 pass with $n = 1$ | unexpected; treat as a probable error until reproduced independently, then test coupling to matter |

Part B covers one interaction at leading order in $1/N_f$. No outcome rules out emergent gravity in general.

## 6. Relation to Published Work

This protocol does not claim a new mechanism.

- **Carone, Erlich & Vaman (2016)** report a composite massless spin-2 pole in a large-$N$ scalar theory with no
  independent metric. It relies on a diffeomorphism-invariant action, dimensional regularization and a tuned potential.
  Part B asks what happens without that symmetry.
- **Gu & Wen (2012)** build qubit models with gapless helicity $\pm 2$ modes. The version they call reliable has
  $\omega \propto k^3$, which would conflict with `GW170817_SPEED`. For the linear version they say more reliable
  numerical calculations are needed. They do not claim nonlinear Einstein gravity.
- **Weinberg & Witten (1980)** exclude massless spin-2 composites in theories with a Lorentz-covariant conserved stress
  tensor. A lattice breaks that assumption, so the theorem neither forbids nor supports a mode here.

If B2 or B3 fails as expected, the natural follow-on is H08: score the Gu-Wen models, whose emergent gauge symmetry is
meant to supply the missing protection.

## 7. Changes After First Result

None.

## References

- Carone, C. D., Erlich, J., & Vaman, D. (2016). Emergent gravity from vanishing energy-momentum tensor. arXiv:1610.08521.
- Gu, Z.-C., & Wen, X.-G. (2012). Emergence of helicity ±2 modes (gravitons) from qubit models. *Nuclear Physics B*. arXiv:0907.1203.
- Sakharov, A. D. (1967). Vacuum quantum fluctuations in curved space and the theory of gravitation. *Soviet Physics Doklady*, 12, 1040-1041.
- Visser, M. (2002). Sakharov's induced gravity: A modern perspective. *Modern Physics Letters A*, 17, 977-991.
- Weinberg, S., & Witten, E. (1980). Limits on massless particles. *Physics Letters B*, 96, 59-62.
