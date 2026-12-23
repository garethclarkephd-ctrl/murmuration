---
project: murmuration
status: active
date: 2026-12-23
---

# Track C: Does Any Known UV Theory Deliver $\gamma \ge 1.4046$ for $\delta_{e\gamma}$?

## 0. Verdict

1. **Large exponents exist.** Strongly coupled 4D conformal field theories (CFTs) can give a non-conserved spin-2
   operator $\gamma \ge 1.4046$. Planar $\mathcal N=4$ SYM does so for 't Hooft coupling $\lambda \gtrsim 29$, provided
   $SU(4)_R$ and suitable discrete symmetries restrict the Lorentz-violating (LV) perturbation (Section 4).
2. **None is derived for the electron and photon.** I found no theory containing the Standard Model (SM) $e$ and
   $\gamma$ in which $\gamma \ge 1.4046$ for $\delta_{e\gamma}$ is calculated. An elementary photon coupled to a CFT
   through a conserved current keeps only logarithmic suppression (Bednik et al. 2013).
3. **`H02-strong-uv-rg` stays `assumed`.** This audit is a literature search, not a proof that no such model exists.

### Verification markers

| Marker | Meaning |
| --- | --- |
| **[F]** | arXiv PDF fetched on 2026-12-23; the cited passage, abstract or table was read from extracted text. |
| **[D]** | Arithmetic or one-line derivation done here from **[F]** or **[R]** inputs. |
| **[R]** | Recalled from the literature, **not** checked against the source in this audit. |

**[F]** does not mean the whole paper was read or its calculation reproduced.

## 1. Conventions and the Operator

Repo conventions (`workbench/rg_flow.py`): $\delta = (c_e - c_\gamma)/c$,
$\delta(\mu) = \delta(\Lambda)\,(\mu/\Lambda)^{\gamma}$, $\Lambda = E_{\text{Pl}}$, $\delta_{\text{UV}} = 0.1$, bound
$6.661 \times 10^{-20}$ at $\mu = 1.4\text{ PeV}$.

### 1.1 Which spin-2 operator runs

With preferred-frame vector $u^\mu$, an isotropic LV speed perturbation is $\kappa\, u_\mu u_\nu O^{\mu\nu}$ with
$O^{\mu\nu}$ symmetric, traceless, spin 2 and $\dim O = \Delta = 4 + \gamma$, so $\kappa$ runs as $\mu^{\gamma}$.

- **Total stress tensor** $T^{\mu\nu} = T_e + T_\gamma + T_{\text{int}}$: conserved, $\Delta = 4$ exactly, $\gamma = 0$.
  It is harmless, because it is absorbed by rescaling time, which shifts all speeds together
  (Sundrum 2011, §9.2 **[F]**; Bednik et al. 2013, §1 **[F]**).
- **Relative combination** (schematically $T_e - T_\gamma$, up to admixture of $T$): not conserved once the sectors
  interact, so it can have $\gamma > 0$. This is the operator behind $\delta_{e\gamma}$
  (Sundrum 2011, §9.3 **[F]**).
- A second spin-2 operator with $\Delta = 4$ would itself be conserved, an independent stress tensor, which means two
  decoupled sectors (Bednik et al. 2013, footnote 2 **[F]**).

### 1.2 Other LV operators that must also be controlled

$\delta_{e\gamma}$ is not the only dangerous coefficient. Vector operators with $3 \le \Delta \le 4$ are relevant or
marginal LV perturbations (Bednik et al. 2013, §1 **[F]**). A conserved current ($\Delta = 3$) gives a chemical
potential, and needs charge conjugation or a similar symmetry to forbid it (Sundrum 2011, §9.4 **[F]**).

## 2. Unitarity Bounds in 4D CFT

A symmetric traceless primary of spin $\ell \ge 1$ in a unitary 4D CFT obeys $\Delta \ge \ell + 2$, saturated only by
conserved operators (Mack 1977 **[R]**; the form $\dim O \ge d - 2 + \ell$ is quoted in Bednik et al. **[F]**).

- For $\ell = 2$: $\Delta \ge 4$, so $\gamma \ge 0$.
- Unitarity gives **no upper bound** on $\gamma$. $\Delta \ge 5.4046$ is allowed. In planar $\mathcal N=4$ SYM the
  Konishi-multiplet spin-2 dimension grows as $\sim 2\lambda^{1/4}$ (Gromov, Kazakov and Vieira 2009 **[F]**).
- Numerical bootstrap bounds on the next spin-2 operator depend on the correlator and assumed spectrum **[R]**.
  I know of no theory-independent ceiling that excludes $\gamma = 1.405$.
- Nothing in unitarity or crossing **forces** $\gamma$ to be large. It is a property of the particular theory.

## 3. Weakly Coupled and Perturbative Theories

### 3.1 QED

Linearising Anber and Donoghue (2011), Eq. 33 **[F]** gives $\gamma = 4\alpha/3\pi + 2\alpha/3\pi = 2\alpha/\pi$ for one
Dirac fermion, $\approx 0.004646$, matching `GAMMA_QED`. Running then leaves
$(\mu/\Lambda)^{\gamma} = 0.871$ **[D]**. Chadha and Nielsen (1983) is the original statement of IR attraction **[R]**.

### 3.2 Gauge theory with $n_f$ Dirac flavours

From the second Mellin moments of the one-loop splitting functions **[R]**, the non-zero eigenvalue of the singlet
(matter, gauge) mixing matrix is **[D]**

$$\gamma_{\text{rel}} = \frac{\alpha_s}{\pi}\left(\frac{4}{3} C_F + \frac{2}{3}\, n_f T_F\right),
\qquad
\gamma_{\text{non-singlet}} = \frac{4 C_F}{3} \frac{\alpha_s}{\pi}.$$

The other singlet eigenvalue is zero (the stress tensor).

- QED with $N$ unit-charge fermions ($C_F = T_F = 1$): $\gamma_{\text{rel}} = (2\alpha/3\pi)(N + 2)$. At $N = 1$ this
  reproduces $2\alpha/\pi$, a check on the normalisation.
- QCD ($C_F = 4/3$, $T_F = 1/2$): $\gamma_{\text{rel}} = \alpha_s (16 + 3 n_f)/(9\pi)$; quark-quark differences run with
  $16\alpha_s/(9\pi)$. The shortcut $8\alpha_s/(3\pi)$ ($= 2 C_F \alpha_s/\pi$) is **not** either eigenvalue for general
  $n_f$.

### 3.3 Large-$N$ QED in 4D: a one-loop no-go

4D QED has no non-trivial fixed point at large $N$ **[R]**. With $\mu\, d\alpha/d\mu = 2 N \alpha^2/3\pi$, integrating
$\gamma_{\text{rel}}$ gives **[D]**

$$\frac{\delta_{\text{IR}}}{\delta_{\text{UV}}} =
\left(\frac{\alpha_{\text{IR}}}{\alpha_{\text{UV}}}\right)^{(N+2)/N}.$$

Adding flavours buys at most roughly one power of a coupling ratio. Reaching $6.7 \times 10^{-19}$ would need
$\alpha_{\text{UV}}/\alpha_{\text{IR}}$ of order $10^{6}$ to $10^{18}$ (large to small $N$), not available with a
perturbative coupling.

Anber and Donoghue §8 **[F]** do obtain power-law running without a CFT, using power-law-growing towers of hidden
species. Their successful example needs about $10^9$ hidden $U(1)$ sectors in the UV, chosen by hand.

### 3.4 Caswell-Banks-Zaks fixed points, $SU(3)$

The couplings $\alpha_*$ are from Ryttov and Shrock (2011), $\overline{\text{MS}}$, 2/3/4-loop **[F]**. The exponents
apply the **one-loop** formula of Section 3.2 to them **[D]**, so they are order-of-magnitude estimates only.

| $n_f$ | $\alpha_*$ (2 / 3 / 4 loop) | $\gamma_{\text{rel}}$ | $\gamma_{\text{non-singlet}}$ |
| --- | --- | --- | --- |
| 10 | 2.21 / 0.764 / 0.815 | 3.60 / 1.24 / 1.33 | 1.25 / 0.43 / 0.46 |
| 12 | 0.754 / 0.435 / 0.470 | 1.39 / 0.80 / 0.86 | 0.43 / 0.25 / 0.27 |
| 13 | 0.468 / 0.317 / 0.337 | 0.91 / 0.62 / 0.66 | 0.27 / 0.18 / 0.19 |
| 14 | 0.278 / 0.215 / 0.224 | 0.57 / 0.44 / 0.46 | 0.16 / 0.12 / 0.13 |
| 16 | 0.0416 / 0.0397 / 0.0398 | 0.09 / 0.09 / 0.09 | 0.02 / 0.02 / 0.02 |

Where perturbation theory is credible, $\gamma < 1.405$. Near the lower edge of the conformal window the estimate is
uncontrolled, and whether $n_f = 10$ is conformal is itself debated **[R]**. This neither derives nor excludes the
threshold.

## 4. Strong Coupling

### 4.1 Coupled weak sectors stay near $\gamma = 0$

For two CFTs joined by a marginal double-trace coupling $h$, the relative stress tensor's anomalous dimension is
$\propto h^2 (1/c_1 + 1/c_2)$ (Aharony, Clark and Karch 2006, Eq. 2.14 **[F]**), small at large central charge. A large
$\gamma$ needs strong coupling **between** the species, or both species inside one strongly coupled sector.

### 4.2 Planar $\mathcal N=4$ SYM

The SUSY Konishi multiplet contains a non-conserved spin-2 operator with $\Delta = 4 + \gamma_K$ **[R]**. One loop:
$\gamma_K = 3\lambda/4\pi^2$. Table I of Gromov, Kazakov and Vieira **[F]** lists this dimension against
$g = \sqrt\lambda/4\pi$: $\Delta = 5.2710$ at $g = 0.40$ and $5.4934$ at $g = 0.45$.

- **[D]** $\Delta = 5.4046$ at $g \approx 0.430$, i.e. $\lambda \approx 29$ (linear interpolation).
- A singlet double-trace of the $\mathbf{20'}$ scalar sits at $\Delta = 6 + O(1/N^2)$ **[R]**. The lowest
  non-conserved $SU(4)$-singlet spin-2 exponent is therefore $\min(\gamma_K, 2)$, **not** $\lambda^{1/4}$, at very
  strong coupling **[D]**. $\gamma_K$ reaches 2 near $\lambda \approx 51$.
- **If the UV perturbation breaks $SU(4)_R$, the result fails.** The first Kaluza-Klein spin-2 mode on $S^5$ is a
  protected $\mathbf 6$ with $\Delta = 5$, $\gamma = 1$ (Kim, Romans and van Nieuwenhuizen 1985 **[R]**).
- **Vector channel** **[D], inference.** The Konishi multiplet also has a singlet vector with $\Delta = 3 + \gamma_K$
  **[R]**. If a discrete symmetry forbids it at first order, its second-order effect scales as
  $(\mu/\Lambda)^{2(\gamma_K - 1)}$, which needs $\gamma_K \ge 1.70$, $\lambda \approx 39$. I did not survey the full
  vector spectrum or check which discrete symmetry applies.

Sundrum (2011) §9.3 **[F]** cites Strassler (2003) as the proposal to use AdS/CFT to infer the IR irrelevance of LV in
strongly coupled $\mathcal N=4$ SYM. Sundrum's wording for the relative operator is that $\gamma$ "will generically"
be substantial and "can be positive": an expectation, not a calculation for any particular two-sector model.

### 4.3 Holographic emergent-Lorentz models

| Source | Result | Status for $\gamma \ge 1.405$ |
| --- | --- | --- |
| Bednik, Pujolàs, Sibiryakov (2013), Randall-Sundrum model **[F]** | Composite states get power-law suppression; best case is two powers of $\Lambda_{\text{IR}}/M$ | Reachable by parameter choice; scalar toy model |
| Same, marginal coupling / elementary gauge field **[F]** | Only logarithmic suppression; "a serious obstruction" | **Fails** |
| Same, Lifshitz-to-AdS flows **[F]** | Exponent $\alpha \lesssim 0.35$ (enters as $2\alpha$) | Fails |
| Kharuk, Sibiryakov (2015) **[F, abstract]** | Extends the construction to emergent chiral fermions | No $\gamma$ extracted here |
| Baggioli, Pujolàs, Wu (2024) **[F]** | With quartic vector self-couplings of order 10 to 20, irrelevance of order 1 to 2 | Reachable in a bottom-up model; no UV completion, no SM fields |

So holography shows the exponent can be **tuned into** the required range. It does not predict it.

Sundrum (2007), "Gravitational Lorentz Violation and Superluminality via AdS/CFT Duality" **[F, abstract]**, concerns
bulk gravitational superluminality, not $\delta_{e\gamma}$ running.

### 4.4 Lower-dimensional and condensed-matter analogues

| System | Result | Relevance |
| --- | --- | --- |
| 3D Ising CFT | $T'$ (spin 2, $\mathbb Z_2$-even) has $\Delta = 5.50915(44)$ (Simmons-Duffin 2017 **[F]**), so $\gamma = \Delta - 3 = 2.51$ **[D]** | Large spin-2 exponents occur in a real unitary CFT; 3D, one sector |
| QED$_3$, large $N_f$ | Velocity anisotropy irrelevant, $\gamma = 64/(5\pi^2 N_f)$ (Hermele, Senthil, Fisher 2005; Vafek et al. 2002 **[F]**), $\approx 0.32$ at $N_f = 4$ **[D]** | Below threshold at this order |
| Gross-Neveu-Yukawa with gauge field | 2+1D flows to a common velocity; 3+1D only logarithmically (Roy, Juričić, Herbut 2015 **[F]**) | 3+1D weak coupling does not help |

### 4.5 Gravity and asymptotic safety

I found no asymptotic-safety computation that yields $\gamma \ge 1.405$ for $\delta_{e\gamma}$.

- Knorr (2018) **[F, abstract]**: in a foliated truncation, Lorentz breaking is **relevant** and grows by a factor of
  order one towards the IR.
- Eichhorn, Platania, Schiffer (2019) **[F, abstract]**: LV gravitational couplings induce LV gauge-field couplings;
  matter cannot be shielded from LV in the gravity sector.

## 5. What a Strong-UV Model Must Pay

### 5.1 The window

The CFT must run from $\Lambda$ down to an exit scale $M_*$, below which running is effectively frozen (weak QED adds
almost nothing). For composite states the relevant IR scale is the confinement scale, not the particle energy
(Bednik et al., §4 **[F]**). The repo's $\mu = 1.4\text{ PeV}$ therefore amounts to assuming $M_* \le 1.4\text{ PeV}$.

$$\gamma_{\min}(M_*) = \frac{\ln(6.661 \times 10^{-20} / 0.1)}{\ln(M_* / E_{\text{Pl}})} \quad \textbf{[D]}$$

| $M_*$ | $10\text{ TeV}$ | $1.4\text{ PeV}$ | $10^{8}\text{ GeV}$ | $10^{10}\text{ GeV}$ | $10^{14}\text{ GeV}$ |
| --- | --- | --- | --- | --- | --- |
| $\gamma_{\min}$ | 1.205 | 1.405 | 1.640 | 2.000 | 3.573 |

At $1.4\text{ PeV}$: $\delta_{\text{UV}} = 0.01$ needs $\gamma \ge 1.327$, and $\delta_{\text{UV}} = 1$ needs
$\gamma \ge 1.482$. The repo's $\gamma = 1.5$ gives $\delta = 3.88 \times 10^{-21}$ and tolerates
$M_* \lesssim 9.3\text{ PeV}$.

### 5.2 The structural price

1. **Compositeness.** $e$ and $\gamma$ must be composites of, or very strongly coupled to, the CFT. Weinberg-Witten
   does not forbid a composite photon **[R]**, but I found no construction of a composite SM photon and light chiral
   electron with this property.
2. **Thirteen decades of near-conformality.** Coupling held strong and nearly constant from $E_{\text{Pl}}$ to $M_*$,
   then an exit that yields the SM. $\mathcal N=4$ SYM is non-chiral, supersymmetric and never confines.
3. **Extra symmetry.** No LV relevant or marginal operators (Section 1.2); for $\mathcal N=4$, $SU(4)_R$ preserved.
4. **Extra sector.** A large-$N$ CFT with its resonances near $M_*$. Its effect on the Planck scale and on collider
   bounds is not analysed here.
5. **Gravity.** An elementary graviton is not protected. LV in gravity must be separately small or suppressed
   (Pospelov and Shang 2012 **[F, abstract]** give a scale-separation route).

### 5.3 Naturalness

Collins et al. (2004) **[F]**: with a Planck-scale preferred frame, ordinary loops generate speed differences of
$0.1\%$ to $10\%$ unless bare parameters are fine-tuned. A small bare $\delta_{\text{UV}}$ is therefore not a solution.
The strong-UV route answers this only if every SM field is inside the Lorentz-restoring dynamics above $M_*$. One
elementary field with a marginal coupling brings the logarithmic problem back.

Symmetry alternatives that avoid large $\gamma$: non-relativistic supersymmetry removes LV operators below dimension 5
(Groot Nibbelink and Pospelov 2005 **[F, abstract]**). Iengo, Russo and Serone (2009) **[F]** find that in simple
Lifshitz-type scalar models the speed difference runs logarithmically and is too slow to remove an order-one split.
Giudice, Raidal and Strumia (2010) **[F, abstract]** find strong (colour) coupling equalises the speeds of coloured
particles, which does not address $e$ versus $\gamma$.

## 6. Recommendation for H02 and H13

Keep `basis = assumed` for `H02-strong-uv-rg`, and so `pass-assumed` at best for `C11-smg-strong-uv-ideal`. No change
to the numbers is needed.

Suggested matrix note (replaces "no fixed point is calculated"):

> $\gamma = 1.5$ is assumed. Exponents of this size occur in some strongly coupled CFTs (planar $\mathcal N=4$ SYM at
> $\lambda \gtrsim 30$, with $SU(4)_R$ preserved), but no theory containing the electron and photon is known to produce
> it.

Suggested `C11` assumption list for the `H02` input, all unproven:

1. $e$ and $\gamma$ are composite in (or very strongly coupled to) one Lorentz-restoring sector.
2. That sector stays near a fixed point from $E_{\text{Pl}}$ down to $M_* \le$ a few PeV.
3. Its lowest LV operator has $\gamma \ge 1.405$, and no relevant or marginal LV operator is allowed.
4. Its exit reproduces the SM, and gravity does not re-inject LV.

Do not describe the strong-UV route as "derived in $\mathcal N=4$": what is derived there is an operator dimension in a
different theory. Also, a symmetric lattice (`H01`) and a continuum CFT sector are two separate postulates in `C11`;
no construction combines them.

## 7. Attribution Corrections and Gaps

- "Kharbediya-Sibiryakov": no such paper found; the match is **Kharuk** and Sibiryakov (2015).
- "Giudice-Sibiryakov-Strumia (2010)": the paper found is by Giudice, **Raidal** and Strumia.
- "Gravitational Lorentz Violation and Superluminality via AdS/CFT" is Sundrum **2007**. The 2011 paper is "From Fixed
  Points to the Fifth Dimension", whose §9 carries the relevant argument. No 2003 Sundrum paper on this was located.
- "Bednyakov-Pikelner": not checked.
- Not searched in depth: lattice measurements of spin-2 dimensions near the conformal window, the full $\mathcal N=4$
  vector spectrum, finite-$N$ corrections, and 2025 to 2026 literature.

## References

**Fetched [F]**

- Aharony, O., Clark, A. B., & Karch, A. (2006). The CFT/AdS correspondence, massive gravitons and a connectivity index conjecture. [arXiv:hep-th/0608089](https://arxiv.org/abs/hep-th/0608089).
- Anber, M. M., & Donoghue, J. F. (2011). The emergence of a universal limiting speed. *Phys. Rev. D* 83, 105027. [arXiv:1102.0789](https://arxiv.org/abs/1102.0789).
- Baggioli, M., Pujolàs, O., & Wu, X.-M. (2024). Holographic Lifshitz flows. [arXiv:2407.11552](https://arxiv.org/abs/2407.11552).
- Bednik, G., Pujolàs, O., & Sibiryakov, S. (2013). Emergent Lorentz invariance from strong dynamics: holographic examples. *JHEP* 11, 064. [arXiv:1305.0011](https://arxiv.org/abs/1305.0011).
- Collins, J., Perez, A., Sudarsky, D., Urrutia, L., & Vucetich, H. (2004). Lorentz invariance and quantum gravity: an additional fine-tuning problem? *Phys. Rev. Lett.* 93, 191301. [arXiv:gr-qc/0403053](https://arxiv.org/abs/gr-qc/0403053).
- Eichhorn, A., Platania, A., & Schiffer, M. (2019). Lorentz invariance violations in the interplay of quantum gravity with matter. [arXiv:1911.10066](https://arxiv.org/abs/1911.10066).
- Giudice, G. F., Raidal, M., & Strumia, A. (2010). Lorentz violation from the Higgs portal. [arXiv:1003.2364](https://arxiv.org/abs/1003.2364).
- Gromov, N., Kazakov, V., & Vieira, P. (2009). Exact AdS/CFT spectrum: Konishi dimension at any coupling. [arXiv:0906.4240](https://arxiv.org/abs/0906.4240).
- Groot Nibbelink, S., & Pospelov, M. (2005). Lorentz violation in supersymmetric field theories. [arXiv:hep-ph/0404271](https://arxiv.org/abs/hep-ph/0404271).
- Hermele, M., Senthil, T., & Fisher, M. P. A. (2005). Algebraic spin liquid as the mother of many competing orders. [arXiv:cond-mat/0502215](https://arxiv.org/abs/cond-mat/0502215).
- Iengo, R., Russo, J. G., & Serone, M. (2009). Renormalization group in Lifshitz-type theories. [arXiv:0906.3477](https://arxiv.org/abs/0906.3477).
- Kharuk, I., & Sibiryakov, S. (2015). Emergent Lorentz invariance with chiral fermions. [arXiv:1505.04130](https://arxiv.org/abs/1505.04130).
- Knorr, B. (2018). Lorentz symmetry is relevant. [arXiv:1810.07971](https://arxiv.org/abs/1810.07971).
- Pospelov, M., & Shang, Y. (2012). On Lorentz violation in Hořava-Lifshitz type theories. [arXiv:1010.5249](https://arxiv.org/abs/1010.5249).
- Roy, B., Juričić, V., & Herbut, I. F. (2015). Emergent Lorentz symmetry near fermionic quantum critical points in two and three dimensions. [arXiv:1510.07650](https://arxiv.org/abs/1510.07650).
- Ryttov, T. A., & Shrock, R. (2011). Higher-loop corrections to the infrared evolution of a gauge theory with fermions. [arXiv:1011.4542](https://arxiv.org/abs/1011.4542).
- Simmons-Duffin, D. (2017). The lightcone bootstrap and the spectrum of the 3d Ising CFT. [arXiv:1612.08471](https://arxiv.org/abs/1612.08471).
- Strassler, M. J. (2003). Non-supersymmetric theories with light scalar fields and large hierarchies. [arXiv:hep-th/0309122](https://arxiv.org/abs/hep-th/0309122). Abstract and lattice passage only; the LV use of it is Sundrum's attribution.
- Sundrum, R. (2007). Gravitational Lorentz violation and superluminality via AdS/CFT duality. [arXiv:0708.1871](https://arxiv.org/abs/0708.1871).
- Sundrum, R. (2011). From fixed points to the fifth dimension. [arXiv:1106.4501](https://arxiv.org/abs/1106.4501).
- Vafek, O., Tešanović, Z., & Franz, M. (2002). Relativity restored: Dirac anisotropy in QED3. [arXiv:cond-mat/0203047](https://arxiv.org/abs/cond-mat/0203047).

**Recalled, not checked [R]**

- Chadha, S., & Nielsen, H. B. (1983). Lorentz invariance as a low energy phenomenon. *Nucl. Phys. B* 217, 125.
- Kim, H. J., Romans, L. J., & van Nieuwenhuizen, P. (1985). Mass spectrum of chiral ten-dimensional $N=2$ supergravity on $S^5$. *Phys. Rev. D* 32, 389.
- Mack, G. (1977). All unitary ray representations of the conformal group SU(2,2) with positive energy. *Commun. Math. Phys.* 55, 1.
