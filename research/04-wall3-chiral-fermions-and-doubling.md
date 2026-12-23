---
project: murmuration
status: active
date: 2026-12-15
---

# Wall 3: Chiral Fermions, Lattice Doubling, and Mirror Decoupling

## 1. The Chiral Obstruction in Emergent Substrates

In the Standard Model, left-handed fermion doublets couple to $SU(2)_L \times U(1)_Y$ gauge fields while right-handed
singlets do not. Any emergent-substrate model that derives fermions from a local, Hermitian, translation-invariant
lattice Hamiltonian faces the Nielsen-Ninomiya theorem (1981): under mild continuity and chiral-symmetry assumptions,
the net chiral index $\sum_i \chi_i = n_L - n_R$ across the compact Brillouin zone vanishes identically.

In `workbench/fermions.py::naive_dirac_dispersion`, the 1D naive lattice dispersion $E(k) = \pm \sqrt{(\sin(k a) / a)^2 + m^2}$
crosses zero at both $k = 0$ (chirality $+1$) and $k = \pm \pi / a$ (chirality $-1$), yielding $2^d$ Dirac poles in $d$
spatial dimensions and net chirality zero (`H05-naive-lattice` fails `NET_CHIRAL_INDEX`). Adding a momentum-dependent
Wilson mass $M(k) = m + (r / a)(1 - \cos(k a))$ lifts the zone-edge doublers to the cutoff scale $2 r / a$
(`outputs/07-nielsen-ninomiya-doublers.png`), at the cost of explicitly breaking chiral symmetry.

## 2. Anomaly Inflow and Kaplan Domain-Wall Fermions

Kaplan (1992) bypassed the four-dimensional no-go obstruction by embedding fermions in $4+1$ dimensions with a
spatially varying mass $m(s)$ that changes sign across a four-dimensional defect. On a periodic fifth dimension of
size $N_5$ with kink profile $m(s) = \pm m_0$ inside the topological window $0 < m_0 < 2 r$,
`workbench/fermions.py::kaplan_domain_wall_spectrum` shows that a zero mode localizes exponentially
on the wall at $s = 0$ while its partner localizes on the anti-wall at $s = N_5 / 2$
(`outputs/08-domain-wall-and-smg.png`).

The residual overlap splitting between the two walls decays exponentially with $N_5$ (falling below $10^{-4}$ by
$N_5 = 36$ for $m_0 = 0.8$, $r = 1.0$). Bulk gauge invariance requires the bulk Chern-Simons anomaly inflow to match
the boundary chiral gauge anomaly, so exact cancellation of $|\operatorname{Tr}[Y^3]| = 0$ across a Standard Model
generation (`workbench/fermions.py::check_u1y_cubic_anomaly`) remains mandatory (`H05-domain-wall` passes
`CHIRAL_GAUGE_ANOMALY_U1Y3`).

`workbench/fermions.py::domain_wall_chiral_index` calculates the 2+1D analogue (`NET_CHIRAL_INDEX = +1` from both wall
zero modes and bulk first-Chern difference). `workbench/domain_wall_4d.py::domain_wall_4d_chiral_index` now extends
this directly to Kaplan's full **4+1D bulk / 3+1D Weyl boundary** construction: across all 8 3D TRIM points it yields
wall index $+1$ matching the 4+1D bulk second-Chern difference $+1$ (and $-1$ on the anti-wall, preserving zero net
chirality in the closed system), with an isotropic 3+1D Weyl cone ($v = 1.0000$, max anisotropy $4.4 \times 10^{-7}$ at
$N_5 = 20, m_0 = 0.8$). The calculation still uses free fermions without dynamical gauge fields.

## 3. Mirror Fermions Versus Symmetric Mass Generation

In $3+1$ dimensions without an extra spatial dimension, separating a chiral sector from its lattice doublers requires
gapping the mirror sector at the ultraviolet cutoff without breaking electroweak gauge symmetry. If mirror doublets
acquire mass through standard Yukawa couplings to the Higgs condensate, each degenerate chiral doublet contributes
$\Delta S \approx 1 / (6\pi)$ to the Peskin-Takeuchi oblique parameter. One mirror generation has $4$ doublets (three
quark colours plus one lepton doublet), so mirroring all three Standard Model generations ($12$ doublets) yields
$\Delta S = 12 / (6\pi) \approx 0.6366$, violating the PDG 2024 free-$U$ $2\sigma$ bound `EW_OBLIQUE_S` ($\Delta S \le 0.23$)
by a factor of $2.77$. A single mirror generation gives $4 / (6\pi) \approx 0.2122$ (marginally below $0.23$).
`H06-yukawa-mirror` also fails `Z_POLE_N_NU` ($\le 0.0111$, PDG 2024 / Janot & Jadach 2020) if each mirror generation is
assumed to contain a light neutrino.

Symmetric Mass Generation (SMG), introduced by Fidkowski and Kitaev (2010) for $N_f = 8$ Majorana modes and extended
to $16$-Weyl anomaly-free Standard Model generations by Wang and You (2022), uses strong multi-fermion interactions
above a critical coupling $g > g_c$ to gap the mirror sector without bilinear condensates. In the effective threshold
model `workbench/fermions.py::smg_fidkowski_kitaev_gap`, $g > g_c$ opens $\Delta_{\text{SMG}} > 0$. Exact
diagonalization of the 1+1D Fidkowski-Kitaev 8-Majorana Hamiltonian (`workbench/smg_fk.py`) confirms that the
$\mathrm{Spin}(7)$-invariant quartic term $W$ uniquely gaps one site at $w > 0$ (ground energy $-14$, gap $14$, all 28
bilinear VEVs identically $0$) and smoothly connects the two free dimerised phases in 2- and 4-site chains without a
finite $W_c$. However, it computes nothing in $3+1$D: the `H06-smg-gap` passes for $\Delta S = 0$, $\Delta N_\nu = 0$,
and 3+1D chiral index remain `assumed` inputs showing what SMG must deliver, not a verified electroweak result.

## 4. Wall 3 Summary

Naive local lattice models are ruled out by `NET_CHIRAL_INDEX`, and perturbative Yukawa mirror sectors are ruled out
by `EW_OBLIQUE_S` and `Z_POLE_N_NU`. Any viable emergent-fermion substrate must either realise a higher-dimensional
domain-wall / Ginsparg-Wilson boundary mode or enter a non-perturbative SMG phase above $g_c$ for an anomaly-free
multiplet.

## References

- Nielsen, H. B., & Ninomiya, M. (1981). Absence of neutrinos on a lattice. *Nuclear Physics B*, 185, 20-40.
- Ginsparg, P. H., & Wilson, K. G. (1982). A remnant of chiral symmetry on the lattice. *Physical Review D*, 25, 2649.
- Kaplan, D. B. (1992). A method for simulating chiral fermions on the lattice. *Physics Letters B*, 288, 342-347.
- Fidkowski, L., & Kitaev, A. (2010). Effects of interactions on the topological classification of free fermion systems. *Physical Review B*, 81, 134509.
- Wang, J., & You, Y.-Z. (2022). Symmetric Mass Generation. *Symmetry*, 14(7), 1475.
- ALEPH, DELPHI, L3, OPAL, & SLD Collaborations (2006). Precision electroweak measurements on the Z resonance. *Physics Reports*, 427, 257-454.
