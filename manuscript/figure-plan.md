# Manuscript outline and figure plan (2026-12-11, figures updated 2026-12-17)

Working title: Topological defect correspondence across a collinear-to-noncollinear transition

The two field-induced transitions (half-integer vortices at Z3 junctions, meron pairs at the Ising-flop) are moved to the companion paper (repo plateau-junction-half-vortex) and get one paragraph in the discussion.

## Sections

| Section | Key statement | Support |
|---|---|---|
| I. Introduction | When the order-parameter space changes from S^2 to SO(3) continuously, defects are matched by the boundary map (x2) of the fibration S^1 -> SO(3) -> S^2 | exact sequence, P1 |
| II. Model and symmetry | The collinear-to-coplanar transition of the three-coupling model is a sequential breaking SO(2) -> 1 without discrete factors; the effective theory closes on (n, e) with stiffnesses rho_n, rho_e | P14, microscopic table |
| III. From skyrmions to vortices | A skyrmion of charge Q forces 2Q same-sign vortices of the canting field and adds 2 pi Q rho_e ln R. The number is topological; the positions are energetic | P1, P9, P10 (scope: D_m = 0, R >> xi_e), P11, P19 |
| IV. Reversibility threshold and barrier | Coplanar order is an asymmetric top obeying the perpendicular-axis theorem rho_2 = rho_1 + rho_3 (cited); the vortex about n is stable up to the 120 deg phase plus a logarithmic correction; barrier 4 pi sqrt(rho_2 (rho_1 - rho_3)) | P7, P8, P15 |
| V. Lifetime of the skyrmion | Canting order exerts a shrinking pressure 2 pi Q rho_e; the skyrmion collapses when this exceeds the maximal restoring pressure of the stabiliser. For DMI + anisotropy rho_e,c ~ 0.4 D R0 | P17, P18, P19 |
| VI. Discussion | Fluctuations do not change what is conserved but limit where it is observable; field-induced transitions; contact with films and hematite | fluctuation section, prior work |

## Figures

| Fig. | Message | Panels | Source | Status |
|---|---|---|---|---|
| 1 | What maps to what | (a) phases along g and their order-parameter spaces, (b) fibration S^1 -> SO(3) -> S^2 and the x2 boundary map, (c) schematic: skyrmion Q -> 2Q same-sign vortices | manuscript/figures/fig1_concept.py | done |
| 2 | A skyrmion makes two same-sign vortices, distinguished from a thermal vortex-antivortex pair by n | (a) Q = 1 canting field and two zeros, (b) Q = 2 with four zeros, (c) vortex-antivortex pair on uniform n | manuscript/figures/fig2_pairs.py | done (7.2 in) |
| 3 | Positions and energy of the zeros | (a) n_z at zeros vs R/xi_e (effective model, spin model, D_m = +-D), (b) E_e vs ln R with slope 2 pi Q rho_e | manuscript/figures/fig3_zeros.py | done (7.2 in); panel (c) = strips (local form) |
| 4 | Reversibility threshold and barrier | (a) tilt threshold vs ln(R/a), (b) kink energies (symmetric, asymmetric) vs prediction, (c) spin-model threshold in g | manuscript/figures/fig4_threshold.py | done (7.2 in); (b) adds spin-model depths, (c) symmetric and asymmetric kinks collapsed |
| 5 | Lifetime of the skyrmion | (a) R vs rho_e for D/D_c = 0.67-1.00 (collapse at (0.34-0.39) D R0), (b) shrinking pressure phi(R/xi_e), (c) elongated skyrmion near strip-out: meron end caps, one zero each; canting energy of strips vs length | manuscript/figures/fig5_lifetime.py | done (7.2 in); (b) measured-pressure prediction, (c) spin model S1/S3 |
| S3 | Delayed collapse under a finite ramp, exponent 0.56 | - | fig13 | supplement |
| S4 | Thermal activation: sine-Gordon boundary value on a finite disk | - | fig11 | supplement |
| S5 | Collapse rule from measured ingredients: restoring pressure P(R) at fixed area, canting load λ(R) rigid and relaxed | - | fig14 | supplement |
| S6 | Peierls barrier of one canting zero against ξ_e: spin model (A-sublattice pinning, |G₁| = 4π/3) and square-lattice effective theory | - | fig15 | supplement |
| S7 | Free relaxation of n and e vs the collective coordinate (harmonic stabiliser, fold at λ_c = 0.097) | - | fig8 | supplement |
| S1 | Skyrmion -> bimeron with Q conserved under in-plane anisotropy | - | fig3 | supplement |
| S2 | Spin-model stiffnesses agree with the formulas within 0.1-0.6 % | - | m1 | supplement |

Style: double-column width 7.2 in, text 9/8/7 pt (manuscript/figures/_style.py), English labels, categorical colours in fixed order (blue, orange, aqua), no dual axes.


## Update 2026-12-20

- Target journal: Physical Review B (regular article). The dynamics work stays a separate paper.
- Master files: `manuscript/tex/main.tex`, `supplement.tex`, `refs.bib`, `preamble.tex` (REVTeX 4.2 when installed, plain-article fallback otherwise).
- Fig. 1 restyled with `_style.py` (7.2 in, 9/8/7 pt, bold panel letters). Fig. 4(b) axis is ln R_f, R_f = R - 1.5 the free-disk radius.
- Supplement numbering in the LaTeX version: Table S1 (stiffness), Fig. S1 = fig8 (free relaxation), S2 = fig14 (pressure and load), S3 = fig13 (ramp), S4 = fig15 (Peierls), S5 = fig11 (Langevin). The bimeron figure (old S1) is not cited and was dropped.
