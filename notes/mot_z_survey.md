# (Mot_z): literature survey for the Chow-group statement (2026-12-19)

Target (journal, prop:Nepscrit): N_eps = (bar W', e) = 0, equivalently e kills CH_0 and CH_1 of the
Kuga-Sato threefold over every finitely generated field. New sharper target (prop:polecycle): the single
cycle e*Delta_u (epsilon-part of the CM cycle at the poles u_+-) vanishes in CH^2(bar W')_Q over Q(sqrt-3).
Everything below was read by us at the level stated; nothing was used that we could not read.

## What the literature gives
1. Gordon-Murre, "Chow motives of elliptic modular surfaces and threefolds" (alg-geom/9610007, 1996).
   For the elliptic modular threefold 2E of level N: Chow-Kuenneth decomposition (Thm 5.1), Murre's
   Conjectures B and D (F^1 CH^j = CH^j_hom, 1<=j<=3), and only part of C (canonicity of the filtration):
   F^2 CH^2 is contained in CH^2_AJ, F^2 CH^3 = CH^3_Alb. For the Scholl motive 2W: CH^0 = CH^1 = 0,
   CH^2(2W) = CH^2_hom, CH^3(2W) = F^3; F^2 CH^2 = CH^2_AJ iff AJ is injective on CH^2(2W) (Prop 6.5.6),
   left open. Consequences for us: (a) e CH^0 = e CH^1 = 0 (as in the journal); (b) e CH^2 = 0 would follow
   from AJ-injectivity on CH^2(2W), since AJ vanishes on the e-part; (c) e CH^3 lies in F^3 CH^3, Bloch's
   conjecture territory; (d) Murre's Conjecture C for 2E in codimensions 2 and 3 implies N_eps = 0
   (journal prop:murreC: move the phantom idempotent from pi_3 to pi_4 or pi_6).
2. Gordon-Hanamura-Murre, C. R. Math. 335 (2002): Chow-Kuenneth projectors for Kuga-Shimura varieties. Existence only.
3. Kimura (2005), Vial: finite-dimensionality known for abelian type; bar W' is not of abelian type
   (non-CM weight-4 form 6.4.a.a in H^3), so the route is closed (journal rem:notabelian). Qiu-Zhang
   (arXiv 2209.09736, 2310.19707) kill modified diagonal cycles in Chow by automorphism arguments, but they
   need the motive of a curve power (abelian type). Same obstruction.
4. Modularity of Heegner cycles in Chow groups: Zemel (arXiv 1306.6463; modular "in an appropriate quotient
   group", we did not see the precise group), arXiv 2105.12561 (Hecke modules of CM cycles modulo the kernel
   of the Beilinson-Bloch height, C-coefficients), Du (arXiv 2611.31153, Nov 2026, unrefereed, several steps
   sketched: Chow-valued cusp form, C-coefficients, Scholl projector). Even granting a Chow-valued GKZ
   theorem at level 6, it does not reach e*Delta_u: the poles are W_3-fixed points, tau = (3+sqrt-3)/6 has
   form [3,-3,1] with 6 not dividing 3, End(E) and End(E/C_6) differ, so they are not Heegner points of
   level 6 in the Gross-Kohnen-Zagier sense.
5. Schoen, CM cycles on elliptic modular threefolds (Duke 1986): nonvanishing of CM cycles in Griffiths groups
   (the opposite direction); Heegner cycles in Griffiths groups (arXiv 2107.06731) likewise.
6. Beilinson's Eisenstein symbol / Kings' elliptic polylog give motivic classes on Kuga-Sato varieties with
   boundary at the cusps, not at CM points, so they do not lift the pole class.
7. Sreekantan (arXiv 2502.04608): indecomposable cycles at level Gamma(2), same discriminant; not level 6.

## What we proved (journal)
- prop:polecycle: (Mot_z) for all thirteen series follows from e*Delta_u = 0 in CH^2(bar W')_Q
  (localization sequence of higher Chow groups); e*Delta_u is a nonzero multiple of e*Sigma in CH^2 (the
  marked family is a rational equivalence between them), so the two cycle routes are one statement.
- prop:murreC: Murre's Conjecture C for 2E (codim 2, 3) implies N_eps = 0.
- Special case (prop:level12mellit read through prop:polecycle): on the twisted fibre products
  E x_X E'^{(v+3)} and E x_X E'^{((v-6)(v+2))} the Pi-part of the CM cycle at one pole IS rationally trivial
  (the families there have torsion defect), unconditionally.

## Open
e*Delta_u = 0 for the untwisted threefold: a Bloch-Beilinson vanishing for one explicit homologically
trivial cycle with zero Abel-Jacobi image and no L-function attached.
