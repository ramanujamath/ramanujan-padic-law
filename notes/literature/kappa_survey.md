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
