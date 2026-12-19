# The BLY denominator κ: literature check (2026-12-19)

Purpose: check the reading of Bruinier–Li–Yang behind `prop:kappaDz`, `prop:kappa3`,
`prop:kappa2` and `cor:kappabound` (journal `sec/ordinary.tex`, draft
`anomalous_series_draft.tex`), and find out whether BLY's Section 5 adds factors to κ.

## Sources read (all open access)

- **[BLY]** J. H. Bruinier, Y. Li, T. Yang, *Deformations of theta integrals and a conjecture
  of Gross–Zagier*, arXiv:2204.10604v3 (Forum Math. Sigma). Read in the arXiv HTML
  rendering: Sections 3.1–3.6, Proposition 4.7 with its proof, Propositions 4.9 and 4.11,
  all of Section 5.
- **[Li21]** Y. Li, *Algebraicity of higher Green functions at a CM point*, arXiv:2106.13653.
  Read Theorems 1.1 and 1.3, Section 4 (Theorems 4.3 and 4.11, Proposition 4.9, Remark 4.12).
- **[BEY]** Y. Li, *Average CM-values of higher Green's function and factorization*,
  arXiv:1812.08523 (Amer. J. Math.). Level 1, averaged over CM points; its κ is existential.
- BEY21 Theorem 5.10 (explicit incoherent Eisenstein coefficients) is used by BLY
  Corollary 5.2; only its statement as quoted in BLY was read.
- Not read in this pass: Viazovska's papers on CM values of higher Green functions, and
  Ehlen–Li–Schwagenscheidt. The conclusions below rest only on BLY and Li21.

## What the text says, and how it compares with the paper

Checked and matching the paper:

- (3.7) `V_Z = {(a,b,λ,μ) ∈ Z² × (d⁻¹)² : λ − μ ∈ O_F}`; (3.11) the action of SL2(F).
- (3.38) the local integral `F_{φ,ϱ}(g) = ∫ φ((g,h1)⁻¹(x,0,λ,λ)) ϱ(h1) dx dλ dh1`, with
  self-dual dλ (`∫_O dλ = |D|_p^{1/2}`) and the maximal compact of H1 of volume 1.
- Lemma 3.2 (3.40): `(1 − p^{−2−2s}) Π L(1+s, χ_v)` at unramified p, maximal lattice.
- Proposition 3.8: surjectivity; averaging over G(Z_p) is allowed since
  `F_{ω(g)φ,ϱ} = F_{φ,ϱ}`.
- Theorem 3.10 (3.52): `F_{φp,ϱp} = (1 − p^{−2}) |D/D_E|_p^{1/2} Π_{v|p} L(1,χ_v) λ_{α,v}(φ_v)`,
  with D_E the absolute discriminant.
- Proposition 4.7 proof: `c̃_t = −(2/κ) log|β/β'|` with
  `β = Π_r Π_β (rβ)^{−vol(K_ϱ) ϱ(ξ) κ F1(φ_f)((0,r), t'/r, ξ⁻¹β) sgn(rβ)}`, where κ clears an
  integer c with `2c F1(φ_f) ∈ Z` (by Theorem 3.10 and Lemma 3.7).
- Section 3.6 / Theorem 3.14 (deformed sections) only concerns primes split in F. None of
  our bad primes 2, 3, p | D_z splits in F, so this adds nothing.

Small additions found, now in `cor:kappabound`:

- Theorem 3.3 also asks for `ω_f(−1) φ_f = −φ_f` and K_ϱ-invariance. Projection costs a
  factor 2. Averaging over K_ϱ costs at most |F¹ mod 3| = 4 and |F¹ mod 8| ≤ 48. The bound
  becomes κ ≤ 2^60 · 3^14 < 6·10^24 (it was 2^53 · 3^13).

## What Section 5 adds

1. **Theorem 5.1** evaluates on the CM *cycle* Z(W_α) (difference with Z(W_α∨) for r odd),
   with the rational factor `C' = deg Z(W) / (2 Λ(0,χ))`. Remark 3.4 gives
   `Λ(0,χ) ∈ Q^×`. This is explicit.
2. **The proof of Theorem 5.1** has an extra term `2C' √D^r log ε_ϱ Σ_μ c_μ(f)`, with
   `c_μ(f) ∈ Q` the regularized integral of Proposition 4.11. Rationality is proved via the
   Millson lift (Proposition 4.9) paired with unary theta series. No denominator bound is
   given. For our r = 1 this is a rational multiple of log of the fundamental unit, so it
   enters the unit exponent y directly.
3. **Corollary 5.2** uses BEY21 Theorem 5.10 for the explicit part.
4. **Theorem 1.5** (single point): `κ := κ̃ · |Z(W)|`, with κ̃ from [Li21, Theorem 1.3]
   (differences `Φ([z0,h]) − Φ([z0,h'])` when Nm(h1 h2⁻¹) is a square class). κ̃ is
   existential: it comes from the order of the multiplier system of Borcherds products
   (Remark 4.12) and the coefficients of harmonic preimages (Theorems 4.3 and 4.11).

## Consequences for the paper

- `cor:kappabound` is a valid bound, checked against the text, for the κ of BLY
  Proposition 4.7: κ < 6·10^24.
- It does **not** close y = 0. Two more quantities are needed: the denominators of the
  c_μ(f) (item 2, explicit in principle), and either a bound for Li's κ̃ (item 4) or an
  argument applying (G1_z) to the whole Galois orbit Z(W), which avoids item 4.
- The paper's `rem:kappabound`, the paragraph after `prop:A2prime` and the open-problems
  item in `sec/open.tex` now say this. The "paraphrased reading" caveats are removed,
  since the Section 3–4 inputs have been checked.

## Next step, if pursued

Compute c_μ(f) for the integral input F of `prop:Gepsinput`: Millson lift of the
principal part (terms `e(−d²τ)/(2d^{1+r})`), paired with the unary theta functions of the
CM lattice. That is a finite computation and would give its denominator explicitly.

## Second pass (2026-12-19): c_μ(f) and the single-point step

Read as written: BLY Propositions 4.9, 4.11 with proof, Proposition 2.8, the proof of Theorem 5.1
and Corollary 5.2; Charollois–Li, *Harmonic Maass forms associated to real quadratic fields*,
arXiv:1612.03351 (JEMS 2020), Theorem 4.5.

- **c_μ(f)** (proof of BLY Prop 4.11): `c_μ = −2^{2r0−r+1} vol(K_ϱ) Σ_j CT(√v Θ̃⁺_{1,C}(φ⁻_{1,μ,j}) G_{μ,j})`.
  Θ̃⁺ is the holomorphic part of a harmonic preimage of a binary theta function on V1; BLY Prop 2.8
  deduces its rationality from CL20 Theorem 4.5, which says Θ̃⁺(τ,L) ∈ (1/κ_L) Z[L*/L]((q)) with
  κ_L = 12A³(N')³φ(N), dividing 12(AM)³φ(2AM), for L = L_{𝔞,M}. G_{μ,j} is weight −1, built from the
  Millson lift I^M(τ,f_μ,φ_{00}) (BLY Prop 4.9: principal part with factors e(−d²τ)/(2d^{1+r}), times
  1/[SL2(Z):Γ(N)]) and a Rankin–Cohen bracket with θ_D. So den(c_μ) is an explicit product once the
  matching sections are decomposed along V = V00 ⊕ U_D ⊕ V1. Not carried out.
- **Which gap matters where** (new `prop:cyclesplit`, script `scripts/a2_cycle_orbits.py`): u_+ is a
  rational point, Z(W) is a union of Gal(Q̄/E)-orbits of (τ_z,u_+) and its complex conjugate, and
  G^ε(στ_z,u_+) = χ_{P(z)}(σ) G^ε(τ_z,u_+).
  - z = −1/45: P(z) = (7/5)², so G^ε is constant on Z(W). Li's κ̃ is not needed; only c_μ(f) matters.
  - the other four: Q(√P(z)) = Q(√21), Q(√13), Q(√3), Q(√3) ⊄ E, each Gal(Q̄/E)-orbit is {τ, Wτ} with
    ε_W = −1, and the cycle sum Φ(Z(W)) = 0. The single-point value is entirely Li's difference term,
    so only Li's κ̃ matters; c_μ(f) drops out.
- Possible route for κ̃: Li21's harmonic preimages are of the real-dihedral type, whose coefficients
  CL20 bounds explicitly; the other ingredient is the order of the multiplier system of the Borcherds
  products (Li21 Remark 4.12). Not checked.

## Third pass (2026-12-19): the c_μ(f) denominator for z = −1/45 (`rem:cmubound`)

Read: BLY §2.2–2.8 (V_a, K_ϱ, Hecke theta, deformed theta, Thm 2.7, Prop 2.8), §3.1 (V = V0 ⊕ V1,
V0 = V00 ⊕ U_D), §4.1 (Prop 4.2, Lemmas 4.3, 4.4), and (2.35) (Z(W) uses both orientations; it is
defined over F, and its Galois conjugate is Z(W_{α∨})). CL20 (2.1.1): L_{𝔞,M} = (M𝔞, Nm/(AM)),
dual 𝔞𝔡⁻¹. ANS18 = Alfes-Neumann–Schwagenscheidt arXiv:1605.07054, Theorem 5.1 (Millson lift
Fourier expansion: principal part (1/(2i√N d))(1/(4πid))^k t^c(F;−Nd²,h) q^{−Nd²}).

For r = 1: r0 = 0, so 2^{2r0−r+1} = 1 and the Rankin–Cohen step is a product. Factors of den c_μ(f):
vol(K_ϱ)⁻¹ ≤ 4 (twice); CL20 κ_L | 12·576³·φ(1152) = 2^28·3^9 for L = L_{O,576} (V1 part, after
rescaling); [SL2(Z):Γ(1152)] = 2^22·3^5; matching-section coefficients ≤ 2^51·3^13. Product
2^105·3^27 < 4·10^44. Not yet fixed: lcm over the finitely many d in the Millson principal part
(BF04 Prop 4.7) and the archimedean normalizations (√2/4π, √D, √N). If these are < 10^40, y = 0
follows from (Mot_z) for −1/45.

## Fourth pass (2026-12-19): the Millson principal part, closing −1/45

- Read ANS18 §5.3–5.4 (arXiv 1605.07054v2, pp. 19–20) and BLY v3 pp. 24–25, 56–58.
- ANS18: for X with Q(X)=−Nd², σ_ℓX^{-1}X = d(1,−2r;0,−1); the q^{−Nd²} coefficient is (2i√N d)^{-1}(4πid)^{-k} t^c with t^c built from a⁺_ℓ(w)(4πw)^k e(rw). So π and i cancel; √N is their scaling of Q. BLY Prop 4.9 is already in this normalized form.
- New Lemma lem:millsond: translating x by Y = σ_ℓ(0,N;0,0)σ_ℓ^{-1} ∈ N L_00 fixes det, cusp and ψ and shifts r_x by −N/(2d). So S_ℓ(d,w) = e(−Nw/2d) S_ℓ(d,w), and only d with Nw/(2d) ∈ Z occur; then 1/(2d²) ∈ (Nw)^{-2}Z.
- BLY (3.2): V_00 = V_0 ∩ M_2(Q) with det, U_D = √D Q(0,−1;1,0) ≅ (Q, Dx²), D = 5 for −1/45.
- BLY Prop 2.8: √v Θ̃⁺_{a,C} holomorphic with coefficients in Q(φ_f). The limits (2.84) vanish for m<0, so no principal part. Also θ_D^{(1)} has zero constant term. So only the Millson principal part enters the CT in Prop 4.11.
- BLY Prop 4.11: c_μ(f) = √D^{−r}(π/3)[SL2:Γ(N)]^{-1}∫^{reg} v^r f_μ R̃C_r Ĩ_f dμ; f_μ are the components of f (in τ). The proof ends with −vol(K_ϱ)Σ_j CT(√v Θ̃⁺ G_{μ,j}) ∈ Q.
- Count for (iii): N²·36·10N·5² = 2^24·3^8·5^3 ≈ 1.4·10^13. So den c_μ | 2^129·3^35·5^3 < 5·10^57, and den(y) < ~10^84 × (C′, Λ(0,χ)). So y = 0 for −1/45, given (Mot_z), on our reading of BLY.
- Still open: Li's κ̃ for 1/900, 1/10404, −1/396, −1/1123596.

## Fifth pass (2026-12-19): Li's κ̃ for 1/900, 1/10404, −1/396, −1/1123596

- Read Li21 (arXiv 2106.13653v2) §4.4 (pp. 34–38) and §5.1 (pp. 38–39).
- Thm 1.3: Φ(z0,h1,f) − Φ(z0,h2,f) = Σ λ_j log|σ_{h1}(α_j)/σ_{h2}(α_j)|, λ1 = D^{r/2}/κ for F real quadratic.
- Proof: Φ(z0,1,f) − Φ(z0,h,f) = −{g_r, E_P δ̂⁺}, then Thm 4.10, whose λ = −2/(c_{K_Û}·#S_W) and the Borcherds products Ψ_{L_i}(z,h,f) of (4.4.7) with multiplier order M ((4.4.8)). Remark 4.11: the denominators depend on f via M.
- κ̃ factors: (i) c_{K_Û}·#S_W/2, explicit; (ii) M, finite and plausibly ≤ 2 if the L_i split 2U (not checked); (iii) denominators of g_r (a duality argument in Hilbert–Whittaker forms over Q(√m)) and of g_r = Σλ_i f_i; (iv) ℓ ≥ ℓ0 (Thm 4.3) and the lattices P̃, P1, P2 (Prop 3.4).
- (iii) and (iv) are existential. Making them effective needs Hilbert modular form software (Magma-level), so not done here. Recorded as rem:litilde.
- Alternative: a χ_{P(z)}-twisted BLY cycle formula would give deg Z(W)·G^ε(τ_z,u_+) directly; none exists in level 6 for the non-coprime pair (D_z,−3).

## Sixth pass (2026-12-19): an explicit κ̃, or a way around it (`prop:twistedavg`, `lem:nolevelone`, `rem:beyroute`)

Sources read this pass (open access; arXiv/HTML renderings, partly through a summarizing fetcher, so
quotations below are of statements, not of proofs):
- **[Li21]** arXiv:2106.13653v2: abstract, Thms 1.1, 1.3, 1.8, Rem 1.6, Rem 4.12. κ in Thm 1.1 "depends on
  d1, d2, r and f"; Thm 1.3 gives λ1 = D^{r/2}/κ with κ not made explicit; Thm 1.8 (λ1 = 1, explicit) needs r
  even, n = 4, F of odd class number, so it does not cover our r = 1. Nothing on genus characters or twisted
  averages. So no explicit κ̃ in the source itself.
- **[BLY]** v3: Thms 1.2, 1.4, §1.2, §2.4. Thm 1.4 is the single-point statement, κ existential. Their
  character ϱ is not a free twist: ϱ ∘ Nm⁻ = χ_{E/F} (Rem 2.1, 3.5), so BLY has no genus-twisted cycle formula.
- **[BEYinv]** Bruinier–Ehlen–Yang, *CM values of higher automorphic Green functions for orthogonal groups*,
  Invent. Math. 225 (2021), arXiv:1912.12084. Read: abstract, Thm 1.2, Rem 1.3, Cor 1.4, Thm 1.6 (intro, via the
  Springer HTML); §7 up to the set-up of §7.4 (Bruinier's homepage PDF): Def 7.1 (generalized genus character
  χ_Δ, local at p | Δ only), Def 7.5 (twisted divisor Z_Δ(m,h), needs Δ ≡ r² mod 4), Thm 7.9, Thm 7.10 (twisted
  Zagier lift Za^j_d), **Thm 7.11**: for fundamental d1, Δ with (−1)^j d1 < 0 < (−1)^j Δ,
  G_{j+1,f}(Z_Δ(|d1|/4), (z,h)) = −2^{j−1} Φ̃^j_Δ(z, h, Za^j_{d1}(f)). §7 is level 1 only ("for simplicity").
  §7.4 allows any discriminant d2 < 0 at the second point. Cor 7.15 itself was NOT read (the fetcher stops at
  120 000 characters); its content is taken from the introduction. The denominator r: "r only depends on L"
  for integral input (Thm 3.9), coming from a nice preimage G_N of θ_N (Duke–Li, Ehlen).
- Not read this pass: Viazovska's CM values of higher Green functions, Ehlen–Li–Schwagenscheidt, Alfes–Ehlen's
  twisted traces, Gritsenko–Hulek–Sankaran on abelianizations (for factor (ii) of κ̃).

Findings:
1. **The four values are twisted partial averages** (new `prop:twistedavg`, script
   `scripts/a2_twisted_divisor.py`). D = Δ d1 with (Δ, d1) = (−8, 21), (−24, 13), (−11, 12), (−59, 12); Δ < 0 < d1
   coprime fundamental; Cl(O_D) = (Z/2)²; the four Heegner points of disc D on X_0(6) are exactly Z_z, and
   G^ε(τ_Q, u_+) χ_Δ(Q) is constant (sign(s) = −χ_Δ(Q) at all 16 points). So
   G^ε(τ_z,u_+) = (χ_Δ(Q_z)/4) Σ_Q χ_Δ(Q) G^ε(τ_Q,u_+): exactly BEY's Thm 7.11 / Cor 7.15 shape, with j = 1
   (signs OK) and second point u_+ of disc −12.
2. **No reduction to level 1** (new `lem:nolevelone`): the Atkin–Lehner kernel Σ ε_Q W_Q is not a combination of
   pull-backs of level-one Hecke correspondences under (az1, bz2), a, b | 6. Proof: the Steinberg-type character
   χ(T_s) = χ(T_{s'}) = −1, χ(T_ω) = ∓1 of the Iwahori–Hecke algebra at 2 (or 3) kills e_K H + e_{K'} H but not
   T_1 ∓ T_ω. So BEY §7 cannot be applied as it stands.
3. **What a level-6 BEY would need** (`rem:beyroute`): (a) the twisted theta kernel needs r² ≡ Δ mod 24 on the
   level-24 lattice: true for Δ = −8 (r = 4), −24 (r = 0), false for Δ = −11, −59 (≡ 13 mod 24). (b) the analogue
   of Thm 7.11 for the AL-twisted input. (c) the denominator is explicit: N = L ∩ U at u_+ has N(−1) =
   2(x² − 3xy + 3y²), class number one in its genus (also after rescaling by Δ), so G_N is the incoherent
   Eisenstein derivative (BEYinv Thm 5.10, as in BLY Cor 5.2), and the rest are denominators of finitely many
   coefficients of Za^1_{d1}(f).
4. κ̃ itself: still existential (factors (iii), (iv)); no source makes it explicit.

Outcome: y = 0 for 1/900, 1/10404, −1/396, −1/1123596 stays open given (Mot_z). The sharpest open target is now
a level-6, AL-twisted BEY Thm 7.11 for Δ = −8, −24 (and a twisted lift for Δ = −11, −59).

## Seventh pass (2026-12-19): §7.4 / Cor 7.15 of BEYinv, and a correction to `rem:beyroute(c)`

- Could not read BEYinv §7.4 to the end. arXiv (pdf v1/v3, ar5iv HTML), Bruinier's homepage PDF, the Springer HTML
  and the tuprints copy all stop at about 120 000 characters in the fetch tool (homepage PDF: mid-§7.4, at the
  lattices N_Δ = ΔL ∩ U, P_Δ = ΔL ∩ U^⊥; arXiv: §6/start of §7; Springer: §5). Direct download from arxiv.org and
  www.mathematik.tu-darmstadt.de is refused by this environment's network settings. Reading Cor 7.15 needs one of
  those hosts allowed, or a copy of the paper in the project folder.
- Correction: the previous pass said the denominator on the BEY route would be explicit because N(−1) = 2·(norm form
  of Z[ω]) has class number one, so G_N is an incoherent Eisenstein derivative. That cannot be the whole twisted
  formula: k = Q(√m) = Q(√(Δ d2)), d2 = −12 (Q(√6), Q(√2) for 1/900, 1/10404), and W_z = √6 − 16 (norm −2·5³, 5
  split) and 71 − 8√2 (norm 17³, 17 split) have non-Galois-invariant W/W' ideals, so log|W/W'| is not a rational
  combination of log u_m and logs of rational primes. The twisted formula must involve logs of non-rational elements
  of k, as for harmonic preimages of weight-one forms attached to the real quadratic field k (Charollois–Li 2020,
  explicit denominators for L_{a,M} by their Thm 4.5). Whether BEY's twisted level-6 formula has this shape is in
  the unread part of §7.4. `rem:beyroute(c)` and open.tex now say this; no claim of an explicit denominator remains.
- Also fixed in `rem:litilde`: Li's F there is the real subfield Q(√(3|D_z|)) = Q(√14), Q(√26), Q(√11), Q(√59) of E,
  which the text had called Q(√m) although m (the field of W_z) is 6, 2, 33, 177.
- The level-6 twisted Theorem 7.11 was not proved.

## Eighth pass (2026-12-19): BEYinv read in full from the arXiv source (arxiv.org allowed by the user)

- Read: §7 entire (Defs 7.1, 7.5, Lemmas 7.2–7.3, twisted Siegel/Millson thetas, Thm 7.9 = thm:PhiMlift, Thm 7.10
  = Millson/Zagier lift with integrality (3), Thm 7.11, §7.4: Lemma 7.12, Thm 7.13 (CM value: odd j uses the weight
  3/2 unary theta θ̃_{P_Δ} and G⁺_{N_Δ}), Cor 7.15, Lemma 7.16, Cor 7.18 (class group of exponent 2)), and Appendix A (numbered §9 in earlier notes)
  (Thm 9.1 = preimages of binary thetas).
- Cor 7.15: |d1 d2 Δ|^{j/2} G_{j+1,f}(Z_Δ(m1,h), z_U) = −(1/t) log|α|, α ∈ H_{d2}(√Δ), t = t'·m depending only on
  d2, Δ; m ≤ [H_{d2Δ²} : H_{d2}]; t' = denominator of the preimage coefficients (Thm 9.1), built from 12, a bound B
  for denominators of finitely many weight-1 weakly holomorphic forms for ρ_{N_Δ} (Lemma 9.2, Prop 9.4), and the
  Howard–Madapusi integer A_0 (Cor 9.5; HM20 §"sufficient divisibility": the exponent killing the multipliers of
  Borcherds products, finite by Borcherds' GKZ correction, reached in general through auxiliary lattices of rank
  ≥ 6). So t is existential as written.
- Field check: H_{−12}(√Δ) = Q(√−3, √Δ) has real subfield Q(√(3|Δ|)) = Q(√6), Q(√2), Q(√33), Q(√177) = the field of
  W_z for all four series. The shape of Cor 7.15 matches the observed W_z.
- Alfes–Ehlen (JNT 2013, arXiv:1108.3961, read §3): level-N generalized genus character needs Δ ≡ r² mod 4N, is
  zero unless D/Δ ≡ □ mod 4N, and is invariant under all AL involutions; ψ_{Δ,r} intertwines only for Δ ≡ r² mod 4N.
  Our d1 = D/Δ ≡ 21, 13, 12, 12 mod 24 are not squares (and Δ = −11, −59 ≡ 13 mod 24 are not either); our χ_Δ is odd
  under W_2. So the level-6 twisted divisors vanish on our points: **the previous claim that the standard
  construction carries over for Δ = −8, −24 was wrong** and is withdrawn in `rem:beyroute(c)`.
- New `lem:alcancel` (scripts/a2_al_cancel.py): W_Q acts by the class p_Q, χ_Δ(p_2) = −1 = ε_2, χ_Δ(p_3) = +1 = ε_3 for
  all four, so G^ε(τ_z,u_+) = χ_Δ(Q_z) Σ_Q χ_Δ(Q) G_2^{(6)}(τ_Q,u_+) (checked: ratio 4 to 1e-4).
- Outcome: no level-6 twisted Thm 7.11 is available for our character; y = 0 for the four series stays open. What is
  needed: a twisted theta lift for a genus character odd under W_2 (an intertwiner for Δ not a square mod 4N), plus an
  explicit bound for the analogue of t.

## Ninth pass (2026-12-19): fresh look, and a reduction to level 3 (`lem:level3red`, `rem:level3`)

Fresh survey (beyond BLY / Li / BEY), what each gives for a single explicit denominator:
- Doran–Kerr, *A note on higher Green's functions*, arXiv:2509.02382 (read in full): weight-4 Gross–Zagier for the
  groups of 23 mirror K3 families (incl. Γ0(6)^{+3}, Γ0(6)^{+6+3}, Γ0(3)^{+3}) by a higher cycle W built from the
  rationality of the total space and H³ = 0 (CM cycle zero in CH², lift through localization). Values are
  Σ γ_j log|f_i(p)|. Gives Q̄ log Q̄, no denominator bound stated; but for a rational threefold obtained from a toric
  variety by blowing up rational curves, CH²(Y) ≅ H⁴(Y,Z) is torsion-free, so the CM cycle vanishes integrally, which
  is a possible integral route to (Eff^Z_z) / cor:denyeff (not pursued; q_z and the matching of our (10,3,9) family
  with their groups are needed).
- Brown–Fonseca (already cited as BF25): motivic GZ in weight 4, level 1 only.
- T. Du, arXiv:2412.00688: arithmetic inner product formula / Kudla program on modular curves; no single-point
  denominators. Not relevant to κ.
- HIPS arXiv:2405.01219 (hyperbolic 3-space): not relevant.
- Not found: any twisted lift or Borcherds product for a genus character odd under W_2; any p-adic route bounding
  den(y) without an integral motivic class.

New reduction (the "move to a level the lifts accept" option): `lem:level3red`, scripts/a2_level3_reduction.py.
G^ε(τ_z,u_+) = −(χ_Δ(Q_z)/3) Σ_Q χ_Δ(Q) G_2^{(3)}(τ_Q, P_{−3}), using W_2 u_− = u_+, χ_Δ(p_2) = −1, and that u_− = P_{−3}
is the elliptic point of X_0(3) (stabilizer [[2,−1],[3,−1]] ∉ Γ0(6)), so G^{(3)}(τ,u_−) = 3 G^{(6)}(τ,u_−). Checked to
1e-5 for all four series. In level 3 (4N = 12): Δ ≡ 4,0,1,1 and d1 ≡ 9,1,0,0 are squares mod 12, χ_Δ(p_3) = +1, so the
Alfes–Ehlen character and intertwiner exist; S_4(Γ0(3)) = 0, so the input is weakly holomorphic and the L-value
condition of Cor 7.15 is empty. Remaining: (i) level-3 versions of BEY Thms 7.9, 7.11, 7.13, Cor 7.15 (proofs not
written); (ii) explicit t for d2 = −3, N_Δ at P_{−3} (Howard–Madapusi exponent + weight-1 denominators + degree m).

## Tenth pass (agent K, 2026-12-19): level-3 BEY written out

- thm:level3BEY (ordinary.tex) states and proves the level-3 versions of BEY Thms 7.9, 7.11, 7.13 and Cor 7.15 for our four
  values at P_{-3}. No Millson lift is needed: the weight −1/2 input f is weakly holomorphic because S_4(Γ0(3)) = 0.
  The intertwiner is AE13 Prop 3.2 (Δ ≡ r² mod 12 holds), and Thm 7.13 runs through BEY Thm 5.2 (general lattices).
- rem:level3t: t | 96·m·A_0·den(f). The BEY appendix numbering is A (Lemma A.2 bound, Lemma A.3 G_N, Thm A.4 = Thm 3.9,
  Prop A.5 see-saw, Cor A.6 A_0); earlier notes called it §9.
- Z ⊕ N_Δ is anisotropic for Δ = −8, −24, −11, −59, so A_0 lives on a compact Shimura curve.
- den(f) matters only if G_{N_Δ}^+ has a principal part (forced by M_{1,ρ_{N_Δ}}); otherwise only f's integral principal part enters.
- Numerics (scripts/a2_level3_identity.py): √|d1·3·Δ|·S(P_{-3}) = 36 log|W/W'| (1/900, 1/10404), −9 log|W/W'| (−1/396, −1/1123596).
- Remaining gap: an explicit A_0 (Howard–Madapusi multiplier exponent plus B), and whether M_{1,ρ_{N_Δ}} forces a principal part.

## Eleventh pass (agent K, 2026-12-19): explicit replacement for A_0
- Ehlen, Duke 2017 (arXiv 1701.03662), Prop. "independence of r": on a Γ0(N) lattice the constant r is explicit. It is built from
  the torsion of J_0(N) over the field of the cusps, the Weyl-vector denominators (Bruinier–Schwagenscheidt 1607.02701, Thms 4.5/5.1),
  coefficient denominators (McGraw) and 12^A from the see-saw.
- Embedding: N_Δ ≅ λ^⊥ in L_M = {(a,b,c)}, Q = ac − M b², M = −3Δ (24, 72, 33, 177), Q(λ) = |Δ|, index |Δ|
  (scripts/a2_ehlen_embed.py).
- Torsion bounds from gcd #J_0(M)(F_p): 2^3 | 2^13·3^2 (over Q(√−3)) | 2^3·5^2 | 2^3·5·29^2 (scripts/a2_jacobian_torsion.py).
- Still not computed: the Weyl-vector denominator κ and the weight-1 coefficient denominators for ρ_{N_Δ(−1)}; possibly den(f).
- Leg series: the route needs a Leg analogue of thm:A1/prop:A2prime and a level-3 (D_u = −12) or level-4 (D_u = −16) theorem;
  recorded in rem:legremain(2).

## Twelfth pass (agent K, 2026-12-19): y = 0 for 1/900 given (Mot_z)
- Done in thm:y900. Inputs: Borcherds Thm 13.3 (finite-order character, as stated in Ehlen 2017 Thm 2.8), Shimura 1971 §6 (F_N, reciprocity),
  Bruinier–Funke Prop 3.5 / BEY Thm 5.2 for CT⟨h,G^+⟩ (one power of 2 left unpinned; only den(c) | 8 matters).
- Field of definition of the divisor: from the q-expansion principle over Q(ζ192), not from Kudla's canonical models.
- Remaining three quadratic series: need their own L0 = Zλ ⊕ N_Δ, discriminant kernel, F0, Weyl vectors, Jacobian torsion.

## 2026-12-19 round 14: torsion of the Kuga–Sato threefold (−1/1123596, cycle route)
- Nekovář, Kolyvagin's method for Chow groups of Kuga–Sato varieties, Invent. Math. 107 (1992) 99–126, §2: Scholl's theorem
  Π H^*(W̄, Z/ℓ^M) = H^1_par(j_*Sym^w)[−w−1] holds with finite coefficients for ℓ ∤ 2N·w!, and H^1_par is torsion-free.
  Used in lem:torsW(a): only the {2,3,5}-torsion of H^{2,3,4}(W̄') matters. No result found on the 2-, 3-torsion of the
  integral cohomology of the compactified Kuga–Sato threefold; computed here except the cusp specialization step (rem:t30).
