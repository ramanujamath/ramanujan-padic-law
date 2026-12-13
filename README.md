# Ramanujan's rational 1/π series modulo p⁴

Anonymous

This repository contains a mod p⁴ law for all 25 rational Ramanujan-type series for 1/π in the three hypergeometric families (½)³, (½)(⅓)(⅔) and (½)(¼)(¾). It also contains the transfer of the proof of Ramanujan's 1103 supercongruence ([zhao-1103-supercongruence](https://github.com/ramanujamath/zhao-1103-supercongruence)) to all of these series.

## The law

For a series Σ (An + B) aₙ zⁿ = C√d/π with aₙ = (½)ₙ(1/s)ₙ(1−1/s)ₙ/n!³, put S(p) = Σ_{n<p}(An + B) aₙ zⁿ. Then for every prime p ≥ 5 not dividing the denominator of z,

    S(p) ≡ B·χ(p)·p + c·p³·L(3−p, χ)   (mod p⁴),
    c = −κ_ℓ · z·A·D_ℓ(τ₀) / (√(1−z) · L(2, χ)),   κ_ℓ = γ_s · 240/(ℓ²−1).

(A is the slope and B the constant term, as in the manuscript. The older scripts `check_law.py` and `verify_inputs.py` use the reverse letters.)

The symbols are as follows.

- χ is the odd quadratic character attached to √d.
- ℓ = 4, 3, 2 is the level of the family with s = 2, 3, 4.
- γ_s = ½·(1/s)(1−1/s), so κ_ℓ = 2, 10/3, 15/2 for ℓ = 4, 3, 2.
- τ₀ is the CM point of the series.
- D_ℓ(τ) = 𝒢(ℓτ) − 𝒢(τ), with 𝒢(τ) = (Im τ)²/(4π²) Σ′ |m + nτ|⁻⁴.

For the 1103 series this gives c = −5/1089 (Zhao's constant). For (42n+5)/64ⁿ it gives c = −2, that is −p³E_{p−3} (Sun's conjecture, proved by Hu–Mao).

## Status

- **The law.** It is verified exactly for all 25 series and all good primes p < 140 (`data/law_table.csv`, `scripts/check_law.py`). The closed formula for c agrees with the fitted constants to 30 digits.
- **The proof.** Every series-dependent input of the 1103 proof is either proved, reduced to a classical identity, or verified, for all 21 series (`paper/all21.pdf`). These inputs are:
  - the Frobenius matrix and the weighted truncation;
  - the model with Γ₀(ℓ)-structure;
  - the Fricke isogeny and descent datum;
  - the CM eigenline;
  - the Eisenstein normalization;
  - the genus identity;
  - the finite endpoint.
- **What the result is conditional on.** Theorem 3 of `paper/all21.pdf` assumes the items still marked `AUTHOR-CHECK` in the 1103 paper. None of these depend on the series. Every series-dependent input is now settled: Section 4 writes out the exact Euler factors for 7n+1, 65n+8, 5n+1 and D = −60, and Section 5 checks the hypotheses of Chisholm–Deines–Long–Nebe–Swisher for all 21 series, so the Frobenius sign is χ(p)·p in every case (Bauer's series, with z = −1, via their Remark 2 or Mortenson's proof of (B.2)).

## Level-1 family (1/2)(1/6)(5/6), including Chudnovsky's series (numerical, Dec 2026)

The family s = 6 has exactly 11 rational series, one for each class-number-one CM point with j ≠ 0, 1728
(d = 7, 8, 11, 12, 16, 19, 27, 28, 43, 67, 163; z = 1728/j). Each comes from B/A = (1 − E₂*E₄/E₆)/6 at the CM point;
d = 163 gives Chudnovsky's 545140134n + 13591409.

- **The law holds numerically** for all 11 series and all good primes 7 ≤ p < 170, with no failures
  (`scripts/check_law_level1.py`, `data/law_table_level1.csv`). For Chudnovsky's series:
  S(p) ≡ 13591409·(−40020/p)·p + (5/36992)·p³·L(3−p, χ₋₄₀₀₂₀) (mod p⁴).
- **The character, exactly:** χ = χ_{d_K}·χ_{ℚ(√(1−z))}, using 1 − z = E₆²/E₄³. This rule also gives
  D = −8 for the 1103 series and D = −4 for (42n+5)/64ⁿ.
- **The constant c, in closed form (numerical, Dec 2026).** One rule covers all four levels:

      c = −120γ_s · zA · ℛ(F²√(1−z))(τ₀) / (√(1−z) · L(2, χ)),
      ℛ(h)(τ) = (π²/90)y² − L(h,3)/(240πy) + (1/120) Σₙ hₙ n⁻² (1 + 1/(2πny)) e^{−2πny} cos(2πnx).

  Here F is the weight-2 form of the family and h = F²√(1−z) has weight 4.
  - At level ℓ = 2, 3, 4, h = (ℓ²E₄(ℓτ) − E₄)/(ℓ² − 1), and ℛ(h) is exactly 2D_ℓ/(ℓ²−1). This is proved (`notes/level1_construction.pdf`, Prop. 4.1).
  - At level 1, h = E₆/E₄^{1/2} and L(h,3) = 62ζ(3). This reproduces all 11 constants c to 70 digits, and the regulator to all 45 stored digits
    (`scripts/level1_closed_form.py`). It replaces the old leading-term approximation of `scripts/level1_c_formula.py`.
- **Exceptional primes.** At every prime 5 ≤ p < 200 not dividing den(z), the law holds for all 11 series except at the two primes dividing den(c): d = 67 at p = 13 (holds mod p³) and d = 163 at p = 17 (holds mod p²). There p | L(3−p, χ). So the level-1 statement is for p ∤ den(z)·den(c) (`scripts/check_level1_steps.py main`).
- **The manuscript's Sections 2–4 at s = 6 (checked).** The constants are N = 1728, β = (120, 1104, 2592), γ = 5/72 and μ = 31. With them, `scripts/check_level1_steps.py` runs the manuscript's own checks: the operator identities, Dwork division, the unit factor, the parametrization F₀ = E₄^{1/2}, the CM line, the weighted truncation and the target congruence (4.1). All pass. The Fricke isogeny becomes the twist isomorphism (x, y) ↦ (−x, iy), with μ² = −1 = −ℓ, and τ ↦ −1/τ flips ρ = E₆/E₄^{3/2}. ℛ(h₁) is odd under it (numerical), as D_ℓ is under Fricke.
- **Uniform ζ(3) constant, proved at level 1.** L(h,3) = 2μ_s·ζ(3) at all four levels: 20, 10, 6 for ℓ = 2, 3, 4, and 62 = 2·31 at level 1. Section 8 of the notes proves the level-1 value:
  - The Mellin integral reduces to the conifold sum T(v) = Σₙ C(n+v)·1728^{−(n+v)}/(n+v), with C(x) = Γ(1+6x)/(Γ(1+3x)Γ(1+x)³). That gives L = 62ζ(3) + (τ₂ − 4π²τ₀), and 62 is the Gamma class: −[v³] log C(v) = 62ζ(3).
  - The lattice sum Σ_{n∈ℤ} f(n+v) is a finite sum of cotangents. Since csc²(π/6) = 4, this forces τ₂ = 4π²τ₀.
  - `scripts/level1_conifold.py` checks every step (τ₂ − 4π²τ₀ = 10⁻³² at 45 digits).
- **Fricke sign at level 1, proved.** ℛ(h₁)(−1/τ) = −ℛ(h₁)(τ) is now Proposition 4.5 of the notes, proved by an Eichler-integral computation in which the L(h₁,3) term cancels. It is checked at the 11 points −1/τ₀ by path integration (10⁻²⁶).
- **An invariant form of c.** Ψ = ℛ(h₁)/ρ, with ρ = E₆/E₄^{3/2}, is SL₂(ℤ)-invariant (checked to 10⁻²⁰), and c = −120γ_s·zA·Ψ(τ₀)/L(2,χ) at every level (notes, Section 9). The one remaining archimedean statement is that Ψ's values at the 11 CM points are rational multiples of L(2,χ)/(zA). Sun–Zhou (arXiv:2602.12091) do the level-4 analogue with Epstein zeta values. We found no level-1 evaluation in the literature.
- **A candidate for the missing class (notes, Section 10).** Our family is Golyshev's level-1, index-2 family B₁, with tempered Laurent polynomial f = (xy+yz+zx+1)³/(xyz) and CT(f^{2n}) = Cₙ. Its Mahler measure at the CM points d = 8, 12, 16 is (numerical, 30 digits)

      m(λ − f) = r₁·L′(g_d ⊗ χ, 0) + r₂·L′(χ_{D_χ}, −1),   with χ_{D_χ} exactly the character of the law,

  and the Dirichlet part equals ρ·(√|d_K|/π)·X(τ₀), with ρ = 15/2, 10, 15/2. So the Doran–Kerr symbol {x, y, z} of B₁ carries our regulator, which makes it the natural candidate for the missing class (`scripts/level1_mahler_B1.py found`). The same pipeline reproduces Samart's level-4 evaluation f₂(256).
- **Reduction to standard inputs (notes, Section 11).** The reflexive model φ = x + y + z + 1/(xyz³), with CT(φ⁶ⁿ) = Cₙ, is in fact tempered. Its genus-one facet curve is a 3:1 isogenous image of the line u + v + 1 = 0, so the boundary symbol is torsion; the previous note saying otherwise was wrong.
  - **(A)** Every hypothesis of Doran–Kerr's Theorem 1.7 (n = 3) is checked for φ (`scripts/level1_dk_check.py`): reflexive, Δ-regular, tempered, boundary components nonsingular and defined over ℚ. So the coordinate symbol extends to a family of motivic classes.
  - **(C)** Dwork's uniqueness of Frobenius structures gives Φ_cris = c·Φ. Compatibility with the cup product gives c² = 1, and the weight-0 Tate class at the maximal-unipotent-monodromy point gives c = 1.
  - **Result.** Theorem 11.3 now gives the *form* of the level-1 law for p > 200 not dividing the denominator of c′, with c′ ∈ ℚ given by the closed formula ℛ(E₆/E₄^{1/2}). For d = 8 (j = 8000), Sections 14.3–14.5 build the extra curve Z explicitly, evaluate β = π_*(Ξ·Z) in the Bloch group of ℚ(√−5), and prove ℛ(h₁)(i√2) = (√10/24)·L(2,χ₋₂₀). So c′ = c = −15/2 for that series, and the sign ε = +1 for all eleven (Theorem 14.4, `scripts/level1_d8_exact.py`). Writing sections as points on the Hesse cubic P³ + P̃³ + wRPP̃ = R³ (notes, Subsection 14.6) finds them also at d = 7 (P linear, R quadratic, over ℚ(√−15)) and d = 12 (P cubic). There ℛ(h₁)((1+√−7)/2) = (√105/112)·L(2,χ₋₁₅) and ℛ(h₁)(i√3) = (3√5/32)·L(2,χ₋₁₅), so c′ = c = 20 and −5/8 (Theorem 14.7, `scripts/level1_hesse_sections.py`). A C homotopy-continuation solver (`scripts/hesse_homotopy.c`, driver `scripts/hesse_sweep.py`; singular-Jacobian filter, shared-factor mode `s`, Shioda-height pruning `plan`) finds all isolated Hesse sections of a given shape in seconds; it found integer-coefficient sections at d = 11 (P = s(s²−4s+7), R = s²(s²+3)) and d = 16, giving ℛ(h₁)((1+√−11)/2) = (8√22/165)·L(2,χ₋₈) and ℛ(h₁)(2i) = (11√33/160)·L(2,χ₋₁₃₂), so c′ = c = 15 and −5/4. It then found d = 19 (shape (5,3), P = s(s²+3s+27)(s²+9s+27), R = −s²(s⁴+21s²+81)): ℛ(h₁)((1+√−19)/2) = (4√114/95)·L(2,χ₋₂₄), c′ = c = 5/2. With the msolve/Singular exact search and the optimized homotopy, d = 28 followed (shape (7,2), λ = √255; confirmed exactly over ℚ by msolve): ℛ(h₁)(i√7) = (17√1785/1344)·L(2,χ₋₂₅₅), c′ = c = −5/81. Then d = 27 (shape (7,4) with shared factor; all coefficients integers times powers of a = ∛3, w₀ = −40a): ℛ(h₁)((1+√−27)/2) = (2√10/9)·L(2,χ₋₁₂₀), c′ = c = 5/12. Then a structural result (notes, Subsection 14.7): D = 6E₁ + WR₁ divides t·R₁³·(W³ − 27), and 108M² + tN² = (4/c)R₂³H_e is a norm form, so Ψ = √108·M + i·s·N = κ·η·B³. This cuts d = 43 from 15 cubic unknowns to 10 small ones; msolve solves it in 0.5 s. The d = 43 section has integer coefficients (`data/level1_section_d43.json`): ℛ(h₁)((1+√−43)/2) = (3√645/86)·L(2,χ₋₁₅), c′ = c = 5/64. The same pure-cube norm form gives **d = 67**: G = W² + 858W + 90729, B = s⁶ + 7√−3 s⁵ + 2367s⁴ + 13824√−3 s³ + 1544265s² + 6305121√−3 s + 195458751. The section has integer coefficients and deg P = 17 (`data/level1_section_d67.json`). ℛ(h₁)((1+√−67)/2) = (11√22110/871)·L(2,χ₋₁₃₂₀), c′ = c = 5/104. The exact rationality step at d = 67 needs an upper bound for #K₂(𝒪_H), H = ℚ(√−330) (Δ = −1320, beyond the proven tables). This is now proved: **#K₂(𝒪_H) divides 52** (and 4 | #K₂ by Tate's 2-rank formula), by Tate's method in three certified steps (notes, Proposition 14.10): Groenewegen's start S = {Nv ≤ 191833}; elimination by Tate's test in C (`scripts/k2_tate.c`, down to 139 ideals) and by an exact lattice-index criterion U₁ = ker β (`scripts/k2_lattice.py`, down to 6 ideals); then 8051 Steinberg relations among S-unit symbols give #M/#∂(M) = 52 (`scripts/k2_final.gp`, `scripts/k2_final_run.py`; data in `data/k2_330_*`). The same pipeline returns the known value 1 for ℚ(√−2), ℚ(√−5) and the sharp value 6 for ℚ(√−21), ℚ(√−30). So **d = 67 is now proved** under the same cited inputs as d ≤ 43. At d = 163 the same step needs ℚ(√−10005) (Δ = −40020, Cl ≅ ℤ/8 × (ℤ/2)³); with Groenewegen's sharper quadratic constant c_F ≈ 0.234|Δ|^{3/2} = 1873334 the starting set has 139783 prime ideals; at about 1.3 s per ideal near the top that is roughly a day of CPU with the current per-ideal test, so a faster test is needed. **The d = 163 curve is now found**, through the Inose model instead of the Hesse norm form (notes, Remark "the d = 163 curve, through the Inose model"; details in `notes/d163_inose_section.md`). X_λ is birational to the Inose surface of E × E with j(E) = λ⁶: u = −x²yz³ is an elliptic parameter with fibres 2II* + I₂ + 2I₁, and with ξ = u(1−u)xz + λ²u²/12, η = −u(1−u)x³yz⁵ − λu²(1−u)xz/2 one gets η² = ξ³ − (λ⁴/48)u⁴ξ + u⁵(u² − 2(1−j/1728)u + 1). Utsumi's Cayley–Bacharach construction (arXiv:2209.02463) turns the CM endomorphism α = (1+√−163)/2 (degree 41, exact kernel polynomial in `data/level1_d163_kernel41.gp`) into a section of this model. It was computed modulo 60 primes and reconstructed over ℚ: X(s) = N(s)/(s²E(s)) with N palindromic of degree 82, E = ((s+1)g)², deg g = 38, coefficients up to 261 digits (`data/level1_section_d163_inose.json`). The section satisfies the Inose equation exactly, and its pull-back is a rational curve on X_λ (λ² = −640320, defined over ℚ(√−10005)) satisfying x + y + z + 1/(xyz³) = λ exactly. A general version of Goncharov's pushforward for any rational curve (`scripts/curve_beta.gp`; all residues are torsion or 3-term, so 3β ∈ B(F′)) gives, at 60 digits: D_χ(β)/(y₀ℛ(h₁)(τ₀)) = 40 (44 digits), D_χ(β) = (3335/578)·√40020·L(2,χ₋₄₀₀₂₀), ℛ(h₁)((1+√−163)/2) = (667√1630815/188428)·L(2,χ₋₄₀₀₂₀), and **c′ = 5/36992 = c** (45 digits). The same pipeline reproduces −40 at d = 19 from both the Hesse section and the Inose curve (`scripts/inose_d19_check.py`). The archimedean half (μ² = 1) is rigorous as at d = 43, 67. **The K₂ bound is now computed: #K₂(𝒪_ℚ(√−10005)) divides 2312 = 2³·17²** (and 8 | #K₂ by Tate's 2-rank formula). A fast Tate elimination with automatic certificates (`scripts/k2_fast.c`: rational representatives x/y with |x|,|y| ≤ √p for the first prime of each conjugate pair, a table of small non-rational representatives for the second, and coset representatives over F_q for inert primes) removes every ideal of norm > 90121 in about 3 CPU hours; a sequential run below leaves 84 ideals, the lattice criterion (PARI version, `scripts/k2_lattice_pari.py`) reduces them to 8 that generate the class group, and the relation stage (`scripts/k2_final_run_pari.py`) gives 2312 (`notes/k2_10005_fast.md`, data in `data/k2_10005_fast/`). The same pipeline gives the known sharp value 6 for ℚ(√−30) and ℚ(√−21). The 17² is exactly what the value D_χ(β) = (3335/578)·√40020·L(2,χ₋₄₀₀₂₀) predicts. The remaining factor [F′:H] in the denominator bound is now handled in two independent ways, so **d = 163 is proved** (c′ = c = 5/36992) under the same cited inputs as d ≤ 67. (1) *Galois descent* (`notes/d163_descent.md`): Merkurjev–Suslin descent for K₃^ind replaces [F′:H] by 12·w(F′)², and w(F′) | 240 because Gal(F′/H) contains A₁₀ × A₁₉ × A₃₀ × A₁₂₂ (Jordan l-cycles); the 45-digit value then suffices, and integrality forces #K₂(𝒪_H) = 2312. (2) *The degree-41 Hesse section*, with no descent (`notes/d163_hesse41.md`, `data/level1_section_d163.json`): adding the 122 points of the Inose curve in each fibre of z (computed mod p) gives, after a 3-torsion translate, a section of exactly the Hesse shape, P = s·A, R = −s²·R₁ with integer coefficients (deg P = 41, deg R = 42, up to 106 digits; the norm form is the predicted pure cube with deg G = 6), satisfying P³ + P̃³ + wRPP̃ = R³ identically over ℚ. Its roots give [F′:H] < 1.6·10⁵⁶, and D_χ(β)/(√40020·L(2,χ₋₄₀₀₂₀)) = 3335/578 to 349 digits, far more than the 61-digit denominator bound needs; this is the d = 67 argument verbatim. In every case (d = 163 included) the section projects to the CM form Q_τ₀ itself: D_χ(β) = ±40·Im(τ₀)·ℛ(h₁)(τ₀). So c′ = c is now proved for all eleven level-1 series, Chudnovsky's included. The value L(h₁,3) = 62ζ(3) is due to Golyshev–Zagier (Izv. Math. 2016); Section 8 is a second proof. The integral model, the CM class Z over H and the exact normalization constant are still to be written out in full.
- **What is still missing for a proof.** E₆/E₄^{1/2} is not a modular form: it changes sign around ρ = e^{2πi/3}. So no Eisenstein class from a modular curve
  has this de Rham realization, and that is the precise level-1 obstruction. The missing input is a motivic class on the ρ-cover with de Rham
  realization (1/120)h·ω²dq/q (Conjecture 7.1 of the notes). Theorem 7.2 of the notes shows that this one conjecture gives all 11 congruences
  for p > 200, p ∤ den(c), Chudnovsky's included. Borel's theorem replaces the genus identity, and the exact value of each c then rests only on the 70-digit match.

## Layout

| Path | Contents |
|---|---|
| `manuscript/main.tex`, `manuscript/main.pdf` | **Manuscript** (22 pp.): full proof for all 36 rational series (25 at levels 2, 3, 4 and 11 at level 1), in journal form |
| `notes/numerical_companion.tex`, `.pdf` | Worked example at p = 13 and the list of numerical checks (not needed for the proofs) |
| `scripts/check_manuscript.py` | One check per numbered statement of the manuscript, in its notation (about a minute); only the check `main` is part of a proof |
| `paper/all21.tex`, `paper/all21.pdf` | Working summary: the law, the input table for levels 2, 3 and 4, and the status |
| `notes/` | Working notes: `step1_level4` (Frobenius matrix), `step2_level4` (model, Fricke, CM line), `step3_level4` (Eisenstein normalization), `levels34` (levels 3 and 4 combined) |
| `data/law_table.csv` | The 25 series of levels 2, 3, 4 with χ and the constant c (rows 3g, 3h, 3i, 4l are the series 615n+53, 165n+13, 14151n+827, 644n+41, added in December 2026: they complete the list of 36 rational series of Chan–Cooper and Chen–Glebov–Goenka) |
| `data/c_formula_check.csv` | The closed formula for c against the fitted constants, with D_real and W |
| `scripts/check_law.py` | Exact check of the mod p⁴ law |
| `scripts/verify_inputs.py` | Checks of the weighted formula (exact), CM eigenline, genus identity, formula for c (numerical) and finite endpoints (exact) |
| `scripts/check_level4_frobenius.py` | The level-4 weighted formula on its own |
| `scripts/hesse_homotopy.c`, `scripts/hesse_sweep.py` | C homotopy solver for Hesse sections and its sweep driver (build: `gcc -O2 -march=native -o hesse_homotopy hesse_homotopy.c -lm`) |
| `scripts/hesse_norm_mixed.py`, `scripts/hesse_norm_numeric.py` | Norm-form search with mixed multiplicities D = c t F_e G₁G₂²G₃³, numerical multistart plus 120-digit refinement; found d = 67 |
| `scripts/hesse_norm_163.py`, `scripts/hesse_norm_roots.py` | d = 163 search: high-precision filtering of near-solutions (residual ~ e^{−π√d}) and a root parametrization (imaginary, sign-alternating roots of B; real roots of G) |
| `scripts/utsumi_section.gp`, `scripts/kummer_cubic_w.gp`, `scripts/utsumi_modp.gp` | Utsumi's construction of the CM section on the Inose model (Kummer cubic, Cayley–Bacharach residual point, Weierstrass model with origin O), exact over K or modulo p |
| `scripts/hesse41_setup.py`, `scripts/hesse41_trace.py`, `scripts/hesse41_trace.gp`, `scripts/hesse41_prime.py`, `scripts/hesse41_analyse.gp`, `scripts/hesse41_reconstruct.py` | d = 163: the degree-41 Hesse section from the Inose curve (fibrewise trace mod p, about 3 min per prime; integer CRT over 8 primes; exact Hesse identity; D_χ(β) to 349 digits in 10 s) |
| `scripts/d163_section_crt.py`, `scripts/d163_beta.py` | d = 163: multimodular reconstruction of the Inose section (two workers, about 12 min); exact checks, pull-back to X_λ and D_χ(β) (about 15 min) |
| `scripts/k2_fast.c` | Fast Tate elimination for K₂ O_F with automatic certificates (first/second of a conjugate pair, inert primes); START mode for parallel norm ranges |
| `scripts/k2_lattice_pari.py`, `scripts/k2_lattice_run_pari.py`, `scripts/k2_final_run_pari.py` | The lattice-index and relation stages with PARI in place of python-flint |
| `scripts/curve_beta.gp` | Goncharov's pushforward β for an arbitrary rational curve on X_λ (triple sum plus residue nullhomotopies) |
| `scripts/inose_d19_check.py`, `scripts/toric_fibrations.gp` | d = 19 end-to-end check of the Inose route (3 s); scan of monomial elliptic fibrations of X_λ |
| `scripts/level1_norm_sections.py` | Rebuilds and verifies the d = 43, 67 sections; computes D_χ, ℛ(h₁) and c′ |
| `scripts/hesse_norm.py` | Norm-form search for d = 8k+3 (Ψ = κηB³), solved with msolve; d = 43 in 0.5 s |
| `scripts/hesse_guided.py`, `scripts/hesse_reduced.py` | Guided least-squares search (structured starts) and the reduced k-unknown search from the divisor of D |
| `scripts/hesse_msolve.py` | msolve (F4/FGLM, from the PyPI package `passagemath-msolve`) version: fixes the sign of P's leading coefficient where the top equation allows it, hybrid plan sweep (Singular screen over F_p, msolve for hard shapes, exact solve over Q) |
| `scripts/hesse_singular.py` | Exact Groebner-basis version of the search (Singular; Q, Q(a) or F_p), with the same Shioda-pruned plan |
| `scripts/level1_hesse_sections.py` | Hesse-cubic sections: elimination, d = 7 and 12 sections, β and the exact constants |
| `scripts/level1_d8_exact.py` | d = 8: the exact value of ℛ(h₁)(i√2) and c′ = c = −15/2 |
| `notes/level1_construction.tex`, `.pdf` | Level-1 family: the local system, the closed form of the regulator, and what remains |
| `scripts/check_law_level1.py`, `data/law_table_level1.csv` | The level-1 law for the 11 series, p < 170 |
| `scripts/check_level1_steps.py` | The manuscript's checks of Sections 2–4 with the s = 6 constants, and the law at every prime p < 200 (about two minutes) |
| `scripts/level1_symmetry.py` | Oddness of ℛ(h₁) under τ ↦ −1/τ (symbolic identity and the 11 CM points), and invariance of Ψ = ℛ(h₁)/ρ |
| `scripts/level1_conifold.py` | The conifold sum behind L(h₁,3) = 62ζ(3), and exact checks of the mirror map and the Clausen relation |
| `scripts/level1_closed_form.py` | The closed form ℛ(E₆/E₄^{1/2}) against the 45-digit regulators and the 11 constants c (under a minute) |

## Running

Python 3 with `sympy` and `mpmath`:

```sh
cd scripts
python3 check_manuscript.py       # every check listed in notes/numerical_companion.pdf (about a minute)
python3 check_law.py 140        # the law, all 25 series, p < 140
python3 verify_inputs.py all    # all inputs (a few minutes)
```

## Prior results

- **Known cases.** Several individual congruences are already known:
  - (42n+5)/64ⁿ: Hu–Mao, Ramanujan J. 42 (2017).
  - (6n+1)/4ⁿ: Mao–Wen.
  - Bauer's (4n+1)(−1)ⁿ series.
  - Many level-3 and level-4 refinements were conjectured by Z.-W. Sun.

  What is new here is the uniform law with the explicit constant c, and the single argument that covers ordinary and supersingular primes.
- **The 1103 proof itself is unrefereed.** See its `REVISION_NOTES.md`.
