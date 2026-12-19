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
