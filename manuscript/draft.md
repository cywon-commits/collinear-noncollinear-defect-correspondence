# Topological defect correspondence across a collinear-to-noncollinear transition

Changyeon Won (Department of Physics, Kyung Hee University)

Draft v0.1, 2026-12-11 (consistency pass). Evidence grades of the planning document are dropped here; every statement below is either derived in the text, checked numerically in the repository, or cited.

## Abstract

When a magnet passes continuously from a collinear to a coplanar (canted) state, its order-parameter space changes from the sphere S² of the collinear axis n to the rotation group SO(3) of a full spin frame. The two spaces support different defects: skyrmions classified by π₂(S²) = ℤ on one side, ℤ₂ vortices classified by π₁(SO(3)) on the other. We show that for a transition that keeps spin-rotation symmetry the correspondence between them is forced, and we work out its quantitative consequences in an effective theory of n and the canting field e ⊥ n, checked against a three-coupling triangular-lattice model. (i) A skyrmion of charge Q forces exactly 2Q same-sign zeros of e, which become 2π vortices of the coplanar order; their number is fixed by the boundary map of the fibration S¹ → SO(3) → S², their positions and the energy 2πQρ_e ln R are set by elasticity. (ii) The vortex about n stays the stable vortex up to the 120° state, where the stiffnesses about the two in-plane axes cross, shifted by a logarithmic correction; the barrier that changes Q is 4π√(ρ₂(ρ₁ − ρ₃)) and vanishes there. (iii) The canting order exerts a shrinking pressure 2πQρ_e on the skyrmion, which collapses, irreversibly, when this exceeds the largest restoring pressure the stabiliser can supply; with Dzyaloshinskii–Moriya stabilisation this happens at ρ_e ≈ (0.34–0.39) D R₀, as the measured restoring pressure and canting load predict. The lattice model obeys the same rule while the canting zeros are wide; deeper in the canted phase a Peierls barrier, enhanced by the three-sublattice structure, pins them and the skyrmion survives. Close to the strip-out point the skyrmion first stretches into a strip whose two meron end caps each carry one canting zero, and collapses later.

## I. Introduction

- Defects and the order-parameter space: point defects of S² (none in 2D: π₁(S²) = 0) and textures π₂(S²) = ℤ; SO(3): π₁ = ℤ₂ (Kawamura–Miyashita 1984), π₂ = 0 so no topological skyrmions (Dombre–Read 1989).
- Question: what happens to a skyrmion when the order changes continuously from collinear to coplanar, and to a ℤ₂ vortex on the way back.
- The topological core is the exact sequence of the fibration H → G → G/H. In superfluid ³He the same structure describes composite defects formed in two successive transitions, where skyrmions connect to spin vortices of even winding (Volovik and Zhang 2020; relative homotopy, Mineev–Volovik 1978). In general SSB language a skyrmion of charge ν maps to a 4πν flux of the residual U(1), and the ℤ₂ point defect of SO(3) is a 2π vortex (Wang, Liu, Lu 2024). Here we take this structure into magnets with a continuous collinear-to-coplanar transition and ask what it predicts beyond the counting: where the vortices sit, what they cost, when the correspondence can be reversed, and how long the skyrmion survives.
- Closest magnetic work: skyrmion lattices of chiral triangular antiferromagnets deform into ℤ₂-vortex lattices under DMI anisotropy (Osorio et al. 2019); ℤ₂ vortex crystals in tetrahedral order (Hirosawa et al. 2026); skyrmions on canted three-sublattice states in Rh/Co/Re films (Benny et al. 2026). None of these address the forced count, the zero positions and energy, or the reversibility threshold.

## II. Model and symmetry

**Three-coupling model.** H = J Σ(S_A·S_B + S_A·S_C) + J′ Σ S_B·S_C on the √3×√3 sublattices of the triangular lattice, g = J′/J. For g < 1/2 the state is a collinear ferrimagnet (B ∥ C, A antiparallel); n ≡ −S_A. For g > 1/2 B and C cant by ±θ about n with cos θ = 1/(2g); the 120° state is g = 1. The transition breaks the residual SO(2) about n with no discrete factor (the coplanar state is fixed by n and the canting direction), so order-parameter spaces are S² → SO(3).

**Effective theory.** With e the component of S_B − S_C normal to n,

  F = ½ρ_n|∂n|² + (κ/2)|D e|² + c(e·∂n)² + r|e|² + u|e|⁴,

λ = ρ_e/ρ_n with ρ_e = κ|e|², ξ_e = √(κ/|r|).

**Coefficients.** ρ_n = (2J − J′)/√3 on the collinear side; on the coplanar side ρ₁ = √3J′c², ρ₂ = J′(2c² + 1)/√3, ρ₃ = ρ_e = J′(1 − c²)/√3 about the canting axis, the plane normal and n, with c = cos θ. They agree with twisted-state lattice energies to 0.1–0.6 % (Fig. S2). The relation ρ₂ = ρ₁ + ρ₃ is the perpendicular-axis theorem of a planar order (Azaria et al. 1992 with p₃ = 0 of Dombre–Read; stated for anisotropic coplanar order by Stephan and Southern 2000). Small-angle expansion: per unit cell E = −6J cos θ + 3J′ cos 2θ, giving ξ_e² = g/[2(2g − 1)] in lattice units.

## III. From skyrmions to vortices

**Count.** The boundary map ∂: π₂(S²) → π₁(S¹) of the fibration S¹ → SO(3) → S² is multiplication by 2 (the Euler number of TS²). Hence on a skyrmion of charge Q any canting field has total winding Σw = 2Q, and its image in π₁(SO(3)) = ℤ₂ is trivial: the 2Q zeros are 2π vortices of the coplanar order that together can be unwound only together with the skyrmion. Locally this is the Mermin–Ho relation (Mermin and Ho 1976; for SO(3) magnets Zarzuela et al. 2019).

**Lowest Landau level.** For a holomorphic (Belavin–Polyakov) n, ∫|Dψ|² = 4∫|D_z̄ψ|² + ∫b|ψ|², b = n·(∂ₓn × ∂ᵧn) ≥ 0; the lowest level is the holomorphic sections, of complex dimension 2Q + 1 with exactly 2Q zeros. The local threshold is shifted to r + κb, so canting on the skyrmion switches on later than in the bulk (|r| > 4κ/R² at the centre).

**Positions.** In the London limit R ≫ ξ_e the zeros form a 2D Coulomb gas in the neutralising background b; force balance on a regular 2Q-gon gives n_z = −1/(2Q) at the zeros (ring radius R/√3 for Q = 1). Numerically n_z = −0.600, −0.521, −0.505, −0.494 for R = 6, 9, 14, 20 (Q = 1, ξ_e = 1.8) and −0.267 for Q = 2. The position is elastic, not topological. Writing n = (sin θ cos φ, sin θ sin φ, cos θ) and e = |e|(cos χ ê_θ + sin χ ê_φ), the term (e·∂n)² = |e|²[θ′² cos²χ + (sin θ/r)² sin²χ] is independent of the orientation χ only for θ′ = sin θ/r, the Belavin–Polyakov profile. In a thin-walled (DMI) skyrmion it orients e in the wall and draws the zeros towards it: n_z ≈ −0.15 to −0.35 at the zeros. A DMI acting on the canting field moves them further (n_z = −0.27, −0.41, −0.54 for D_m = +D, 0, −D at R = 12). The count 2Q holds in every case.

**Local form of the count.** The rule Σw = 2Q also holds piece by piece. In an elongated skyrmion the charge collects in the two curved end caps (the middle third of the long axis carries 21 % of Q for a round skyrmion, 13 % and 9 % at axis ratios 1.8 and 2.2), each cap is a meron with Q ≈ −1/2, and each carries exactly one zero with w = −1. A cap and its zero form a neutral pair, so the canting energy of a long strip does not depend on its length: on rigid stadium-shaped textures with cap radius 10, E_e/ρ_e = 11.19, 11.18, 11.18, 11.20 for half-lengths 8, 16, 28, 40, while a round skyrmion of the same area as the longest strip costs about 14.4. Experimentally this predicts one zero of the canting moment at each end of an elongated skyrmion.

**Energy.** E_e = 2πQρ_e ln(R/ξ_e) + const; measured slopes 0.951 (prediction 0.942) for Q = 1 and 1.945 (1.885) for Q = 2; spin model g = 0.56: 0.436 (0.412).

**Spin model.** With the A sublattice pinned to a skyrmion, B and C relaxed: two same-sign vortices, n_z = −0.54 at g = 0.56 (ξ_e ≈ 1.5). For g ≥ 0.65, ξ_e ≈ 1 lattice spacing and the cores pin to the lattice (n_z = −0.20). The count holds in every case.

## IV. Reversibility threshold and barrier

**Linear stability.** On a vortex winding N times about n, a tilt ν = n_x + i n_y with angular momentum m has F₂ = ½ρ_n[f′² + c_m f²/r²], c_m = m(m − Nλ). The m = 1 mode turns attractive for λ > 1/N; with free core and fixed rim it becomes unstable at √(λ − 1) ln(R/a) = π/2. Numerically λ_c = 1.185, 1.124, 1.101 for R = 12, 24, 40.

**Asymmetric top.** In the coplanar phase the softest tilt is about the plane normal and F₂ = ½ρ₂β′² + ½(ρ₁ − ρ₃)β²/r²; the vortex about n is stable while ρ₃ < ρ₁, i.e. g < 1, up to (ρ₃ − ρ₁)/ρ₂ = [π/2 ln(R/a)]². The zeroth-order statement, that a vortex winds about the axis of smallest stiffness, is consistent with the vorticity-modulus picture of Stephan and Southern (2000); the logarithmic window and the barrier below are new. Spin model: threshold between g = 1.15 and 1.20 (R = 11.6) and 1.10–1.15 (R = 23.7).

**Barrier.** With R = R_z(φ)R_y(β(r)) the energy in s = ln r is sine-Gordon, πρ_n∫[β_s² + (1 − λ) sin²β]; the kink β: 0 → π flips n on a ring, i.e. changes Q by 1, and costs ΔE = 4πρ_n√(1 − λ) independent of where it sits. In the asymmetric top ΔE = 4π√(ρ₂(ρ₁ − ρ₃)), from 4πρ_n at g = 1/2 to 0 at g = 1. Lattice kink energies agree within 1 % (symmetric) and 1.5 % (asymmetric).

**Same-sign pair from a skyrmion.** The outer region of a skyrmion is neutral, so each of its two zeros is a local N = 1 problem with R replaced by the pair separation d. A tilt about a zero does not change the number of zeros, which is fixed by Q; Q can change only through a kink. (The resulting threshold is discussed in Sec. VI.)

## V. Lifetime of the skyrmion

**Shrinking pressure.** Treating n as a Belavin–Polyakov texture whose size R is a slow coordinate (controlled for λ ≪ 1: degenerate perturbation theory on the scale-invariant n-sector), E(R) = E_stab(R) + ρ_e F(R) with F → 2πQ ln(R/ξ_e). Equilibrium: P(R) ≡ −R E_stab′ = ρ_e R F′. The large-radius branch disappears at

  ρ_e,c = max_{R<R₀} P(R) / [2πQ φ(R/ξ_e)],   φ ≡ R F′/2πQ.

Harmonic stabilisation gives ρ_e,c = kR₀²/8πQ and collapse at R₀/2. Free relaxation of n and e confirms the pinned-n results for λ ≤ 0.06 (zeros within 0.02, n within 2 % of BP) and the fold predicted at λ_c = 0.097 (Fig. 5a).

**DMI and anisotropy.** With E_stab from interfacial DMI and easy-axis anisotropy acting on n, R₀/ℓ (ℓ = 1/√K_u) and D R₀ depend only on D/D_c, D_c = 4√(AK_u)/π with A = ρ_n/2. For D/D_c = 0.67, 0.76, 0.89, 0.95 (R₀/ℓ = 0.58, 0.84, 1.6, 2.5) we find ρ_e,c/(D R₀) = 0.39, 0.38, 0.34, 0.345. The zeros persist in number up to collapse. Both ingredients of the rule can be measured at fixed size by holding the area M = Σ(1 − n_z) with a stiff constraint, whose field equals −dE/dM on either branch (Supplement S5). The restoring pressure peaks at R/R₀ = 0.48, 0.39, 0.33, 0.24 with P_max/(πDR₀) = 0.69, 0.71, 0.58, 0.45, below the value 1 of the parabolic collective coordinate E_stab = −4πDR + 2πDR²/R₀, which gives ρ_e,c = D R₀/2. The canting load per unit ρ_e is close to 2π, (0.87–1.07)·2π, for the BP-like cores of the two small sets, but only (0.65–0.87)·2π and (0.41–0.68)·2π for the wide-core sets, because the wall of n deforms near the zeros; with n frozen it is (0.8–1.0)·2π, and the relaxed load grows sublinearly with ρ_e. Inserting the measured curves, ρ_e,c = max P/λ gives 0.139, 0.21–0.23, 0.445, 0.713 against the sweep values (0.13, 0.15], (0.21, 0.22], 0.442, (0.70, 0.75]. The near-constant coefficient is thus ½ × (P_max/πDR₀)/(λ/2π): a weaker restoring pressure and a weaker load, both set by the wall, largely compensate. A shorter ξ_e makes the load closer to 2π and the collapse slightly earlier (D/D_c = 0.76: ρ_e,c in (0.21, 0.22], (0.19, 0.21], (0.17, 0.19] for ξ_e = 4.1, 2.0, 1.2).

**History and shape.** Collapse is a fold of the large-radius branch and removes Q together with both zeros (in SO(3) language a 4π vortex unwinds), so it cannot be undone by lowering ρ_e: whether the same-sign pair exists on the coplanar side depends on the largest ρ_e the system has passed through. Under a finite ramp the collapse is delayed (Supplement S3). Within about 5 % of the strip-out point (σ = 2√(2K_u) − πD ≈ 0) the zeros first stretch the skyrmion along their axis, because the canting energy of a strip with neutral ends does not grow with its length; the canting order keeps narrowing the end caps, the skyrmion rounds up again and collapses later (D/D_c = 0.95: ρ_e,c = 0.345 D R₀; D/D_c = 1.00: ρ_e,c = 1.7–2.0). It never pinches off: splitting would raise |Q| by one and create two new caps and zeros with no long-range stress to relieve.

**DMI on the canting field.** Writing sublattice spins as a_s n + b_s ê, the cross term cancels for symmetric canting and e acquires its own DMI with D_m/κ ≈ D/ρ_n of the same sign. It does not act in the uniform state (m_i × m_j ∥ ẑ), only inside the skyrmion. It delays collapse to 0.44 D R₀; the opposite sign leaves 0.39 unchanged.

**Consequence.** In the coplanar state ρ₂ = ρ₁ + ρ₃ makes the frame energy exactly (ρ₁/2)|∇n|² + (ρ₃/2)|∇ê|², so the effective theory has ρ_n = ρ₁ = √3 J′c² and λ(g) = ρ₃/ρ₁ = (4g² − 1)/3: 0.15 at g = 0.6, 0.42 at 0.75, 1 at the 120° state. A round skyrmion reaches the 120° state only if D R₀/ρ_n ≳ 2.5–2.9 (2.3 with the canting-field DMI), with ρ_n evaluated there; near the strip-out point it elongates instead. Because ρ₁ itself falls with g, a stabiliser that does not scale with ρ₁ moves the skyrmion towards strip-out as g grows.

**Spin-model check.** With interfacial DMI on the A–A bonds and easy-axis anisotropy on A (per unit area D and K_u act on n alone) and both scaled with ρ₁(g), the skyrmion of the three-coupling model (R₀ = 12.9, D/D_c = 0.79) carries two same-sign zeros at every g, Σw = 2Q, with one zero at n_z ≈ −0.5. It shrinks as λ grows (R = 12.9 → 9.6 between λ = 0 and 0.52) but does not collapse, whereas the continuum rule predicts λ_c ≈ 0.25 (g ≈ 0.66). Over the whole sweep the two zeros stay on the same lattice positions and do not move under random kicks of amplitude 0.3; the skyrmion stops shrinking where its wall reaches them. Here ξ_e = 0.7–1.7 lattice spacings, and collapse needs both zeros to reach the centre, so lattice pinning of the zeros protects the skyrmion. The pinning is set by symmetry. At the zero S_B ∥ S_C, and an A site carries no canting (S_A = −n for any e) and has the full sixfold symmetry, because B ↔ C exchange (e → −e) is a symmetry; the zero sits on A and hops over the B–C bond midpoint. The pinning lattice is therefore the A sublattice, with |G₁| = 4π/3 instead of 2π. The measured barrier (string method, Supplement S6) is ΔE_P/ρ_e = 0.36, 0.28, 0.17, 0.042 at ξ_e = 0.71, 0.82, 0.94, 1.22 and ≲ 0.005 at 1.66, against 0.067, 0.024, 0.0027, 8 × 10⁻⁵ on the square lattice at ξ_e = 0.7, 0.9, 1.2, 1.6; both follow ΔE_P ≈ Aρ_e exp(−κ|G₁|ξ_e) with κ = 1.0 and 1.3. Shrinking by δR releases (2πρ_e − P)δR/R and moves both zeros, so collapse now needs λ ≳ λ_c + R F_P/(πρ_n) with F_P = πΔE_P/√3; for the run above this requirement grows faster with g than λ does and is never met. When instead D R₀ is small enough that λ_c falls where the barrier is negligible (D/D_c = 0.6, R₀ = 7.9, predicted λ_c ≈ 0.06 at g ≈ 0.55), the lattice skyrmion collapses at λ in (0.055, 0.070], a coefficient 0.35–0.44 as in the effective theory. At the strip-out point (D = D_c, R₀ = 33) the lattice skyrmion stretches along the axis of its zeros (axis ratio 1.67 at the 120° state), and each half carries Q = 0.50 ± 0.01 and one zero, as in the effective theory.

## VI. Discussion

- The same-sign pair should unwind by tilting at λ_c ≈ 1 + [π/2 ln(cd/a)]² (≈ 1.6 for d ≈ 30, a = ξ_e). A round DMI skyrmion collapses at λ ≈ 0.35 D R₀/ρ_n, so reaching λ_c needs D R₀/ρ_n ≳ 4.5, which lies inside the strip-out window; the threshold is therefore unlikely to be observable through a skyrmion and remains an estimate.
- Fluctuations do not change what is forced (Σw = 2Q, the ℤ₂ class) but limit where it can be seen: for λ ≲ 2T/πρ_n the canting vortices unbind; above that the same-sign pair stays bound and Q switches by thermal activation. The activation energy is the sine-Gordon boundary-value problem πρ_n min∫[β_s² + (1 − λ) sin²β] ds over s ∈ [ln a, ln d]; it tends to the kink energy 4πρ_n√(1 − λ) only when ln(d/a)√(1 − λ) ≫ 1, and to the log-elastic value πρ_n(π/2)²/ln(d/a) as λ → 1. Overdamped Langevin dynamics of the frame model on a disk of radius 20 gives activation energies 3.61, 2.86, 2.62 at λ = 0.8, 0.9, 0.95, against 3.49, 3.05, 2.82 from the boundary-value problem with a lattice core r_c = 1 (kink values 5.62, 3.97, 2.81). In an ordered 2D system (T ≲ 0.4ρ_n) a measurable rate and the size-independent regime never coincide.
- Field-induced transitions (half-integer vortices at ℤ₃ junctions of the 1/3 plateau, meron pairs at the Ising-flop) are treated in a companion paper.
- Experiments: canted three-sublattice films (Benny et al.) host skyrmions on the canted state; NV magnetometry resolves zeros of the canting moment in hematite (Tan et al. 2023). Both break spin-rotation symmetry, so the count applies only where that breaking is weak compared with the exchange.

## References (to be completed and verified)

1. H. Kawamura, S. Miyashita, J. Phys. Soc. Jpn. 53, 4138 (1984) [abstract checked].
2. T. Dombre, N. Read, Phys. Rev. B 39, 6797 (1989) [original read].
3. P. Azaria, B. Delamotte, T. Jolicoeur, D. Mouhanna, Phys. Rev. B 45, 12612 (1992) [original read].
4. P. Azaria, B. Delamotte, D. Mouhanna, Phys. Rev. Lett. 68, 1762 (1992) [original read].
5. W. Stephan, B. W. Southern, Phys. Rev. B 61, 11514 (2000) [key sentence and Eq. (4) checked in full text].
6. A. Peles, B. W. Southern, Phys. Rev. B 67, 184407 (2003).
7. G. E. Volovik, K. Zhang, Phys. Rev. Research 2, 023263 (2020); K. Zhang, arXiv:2107.01023 (2021).
8. Y.-Q. Wang, C. Liu, Y.-M. Lu, Phys. Rev. B 109, 195165 (2024).
9. N. D. Mermin, T.-L. Ho, Phys. Rev. Lett. 36, 594 (1976) [first page and abstract checked]; erratum 36, 832.
10. P. W. Anderson, G. Toulouse, Phys. Rev. Lett. 38, 508 (1977) [title page checked].
11. R. Zarzuela, H. Ochoa, Y. Tserkovnyak, arXiv:1901.01208.
12. E. A. Osorio et al., Phys. Rev. B 100, 220404 (2019).
13. T. Hirosawa, A. Mook, M. Azhar, Phys. Rev. B 113, L020413 (2026).
14. Benny et al., arXiv:2602.03487.
15. Tan et al., Nat. Mater. (2023).
18. W. Stephan, B. W. Southern, see 5; arXiv:2506.16818 (noncollinear altermagnet with a collinear phase boundary).
19. F. N. Rybakov, O. Eriksson, N. S. Kiselev, arXiv:2412.17641.
16. A. A. Belavin, A. M. Polyakov, JETP Lett. 22, 245 (1975) [to verify].
17. A. N. Bogdanov, A. Hubert, J. Magn. Magn. Mater. 138, 255 (1994).
