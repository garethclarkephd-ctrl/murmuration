---
project: murmuration
status: active
date: 2026-12-09
---

# Baseline Brief 01: Standard QFT Interference Versus Emergent Collective-Excitation Models

## 1. Universal Interference in Quantum Field Theory

In relativistic quantum field theory (QFT), every elementary particle species corresponds to a quantum field defined
across all of spacetime, and a single detected electron or photon is a one-quantum excitation of that field. In
Feynman's path-integral formulation (Feynman 1948; Peskin & Schroeder 1995), transition amplitudes between initial and
final states sum the complex phase factor $e^{iS[\Phi]/\hbar}$ over all field histories $\Phi(x)$ weighted by the
classical action $S[\Phi]$.

This mechanism explains why wave interference holds universally across rest mass, electric charge, and spin:

- A free Dirac electron beam in vacuum produces double-slit interference fringes (Tonomura et al. 1989; Bach et al.
  2013) without any atomic nucleus present.
- Composite neutral molecules including $C_{60}$ diffract as matter waves (Arndt et al. 1999).
- Positronium forms hydrogen-like bound orbitals with Bohr radius $2 a_0$ and ground-state energy $-6.8\text{ eV}$ from
  an electron and positron alone.
- Massless electromagnetic photons obey the same path-amplitude superposition while depositing energy in discrete
  detector events through local field couplings.

Because standard QFT accounts for universal interference to parts-per-billion precision in quantum electrodynamics (QED),
the unresolved questions in fundamental physics lie elsewhere:

1. **Measurement and definite outcomes:** QFT predicts Born-rule probabilities accurately, while the physical account of
   single macroscopic detector outcomes remains contested among decoherence, Everettian, pilot-wave, and collapse
   proposals.
2. **Non-renormalisable gravity:** Perturbative quantisation of the Einstein-Hilbert action loses predictive power near
   the Planck energy $E_{\text{Pl}} = \sqrt{\hbar c^5 / G} \approx 1.22 \times 10^{19}\text{ GeV}$, establishing the
   Standard Model plus general relativity as an effective field theory (EFT) below a UV cutoff.
3. **Vacuum energy and Standard Model inputs:** Zero-point field fluctuations disagree with the measured cosmological
   constant by many orders of magnitude, and the Standard Model takes its gauge group $SU(3) \times SU(2) \times U(1)$,
   three fermion generations, and coupling constants as inputs.

## 2. Emergent Collective-Excitation Programmes

Emergent-medium programmes reverse the standard EFT hierarchy by starting with a microscopic non-relativistic quantum
many-body system and asking whether relativistic fermions, gauge bosons, and effective curved spacetime arise at low
energies as collective modes.

### 2.1 Superfluid Vacuum and Weyl Points (Volovik)

Grigori Volovik (*The Universe in a Helium Droplet*, 2003) showed that fermionic quasiparticles near topologically
protected Weyl points in superfluid ${}^3\text{He-A}$ obey an effective relativistic Dirac equation at low energy.
Slow spatial and temporal variations of the superfluid order parameter act as effective gauge potentials, while
gradients in superfluid velocity and coupling stiffness yield an effective curved spacetime metric experienced by
quasiparticles, extending William Unruh's acoustic-metric programme (Unruh 1981).

### 2.2 String-Net Condensation (Wen)

Xiao-Gang Wen and Michael Levin (Levin & Wen 2005; Wen 2004) constructed explicit local qubit-lattice Hamiltonians whose
ground state is a topological liquid of fluctuating closed strings ("string-nets"). Long-wavelength density waves of the
string-net obey Maxwell's equations as massless spin-1 gauge bosons (emergent photons), while open string endpoints
behave as charged fermionic quasiparticles.

### 2.3 Evading the Weinberg-Witten Theorem

Steven Weinberg and Edward Witten (1980) proved that inside a strictly Lorentz-invariant QFT on a fixed Minkowski
background, no massless particle with spin $j > 1/2$ can possess a Lorentz-covariant conserved current, and no massless
particle with spin $j > 1$ (including a graviton) can possess a Lorentz-covariant stress-energy tensor.

Both Volovik's superfluid vacuum and Wen's string-net models bypass this no-go theorem by rejecting fundamental Lorentz
invariance at the microscopic scale. Their microscopic Hamiltonians are Galilean or lattice-based with no fundamental
Lorentz-covariant stress-energy tensor; relativistic symmetry appears only as an approximate low-energy property of the
collective spectrum.

## 3. Three Hard Obstructions

Giving up fundamental Lorentz symmetry immediately exposes emergent-medium models to three sharp theoretical and
experimental constraints:

1. **Wall 1: Lorentz-invariance violation and species-universal limiting speed $c$.** High-energy gamma-ray bursts
   (especially GRB 221009A measured by LHAASO and Fermi) constrain photon dispersion scales near and above
   $E_{\text{Pl}}$ for linear corrections, while Crab Nebula $1.4\text{ PeV}$ observations rule out vacuum Cherenkov
   energy loss down to fractional electron-photon speed differences near $6.7 \times 10^{-20}$. Milestone 1 tests this
   wall quantitatively in `02-wall1-lorentz-and-species-universality.md` and `workbench/`.
2. **Wall 2: Emergent Einstein dynamics versus kinematic acoustic metrics (deferred to Milestone 2).** Flowing media
   and inhomogeneous lattices reliably generate kinematic effective metrics $g_{\mu\nu}(x)$ governing wave propagation,
   yet reproducing nonlinear Einstein field equations $G_{\mu\nu} = 8\pi G T_{\mu\nu}$ from flat-lattice collective
   modes remains unsolved.
3. **Wall 3: Chiral fermions on a lattice (deferred to Milestone 3).** The Nielsen-Ninomiya theorem (1981) forces local,
   Hermitian, translation-invariant lattice actions to pair every left-handed fermion with a right-handed partner,
   obstructing direct construction of the chiral electroweak interaction unless bypassed by boundary anomalies or
   non-perturbative symmetric mass generation.

## References

- Arndt, M. et al. (1999). Wave-particle duality of $C_{60}$ molecules. *Nature*, 401, 680-682.
- Bach, R., Pope, D., Liou, S.-H., & Batelaan, H. (2013). Controlled double-slit electron diffraction. *New Journal of Physics*, 15, 033018.
- Feynman, R. P. (1948). Space-time approach to non-relativistic quantum mechanics. *Reviews of Modern Physics*, 20, 367-387.
- Levin, M. A., & Wen, X.-G. (2005). String-net condensation: A physical mechanism for topological phases. *Physical Review B*, 71, 045110.
- Nielsen, H. B., & Ninomiya, M. (1981). Absence of neutrinos on a lattice. *Nuclear Physics B*, 185, 20-40.
- Tonomura, A. et al. (1989). Demonstration of single-electron buildup of an interference pattern. *American Journal of Physics*, 57, 117-120.
- Unruh, W. G. (1981). Experimental black-hole evaporation? *Physical Review Letters*, 46, 1351-1353.
- Volovik, G. E. (2003). *The Universe in a Helium Droplet*. Oxford University Press.
- Weinberg, S., & Witten, E. (1980). Limits on massless particles. *Physics Letters B*, 96, 59-62.
