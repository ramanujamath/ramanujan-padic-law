# Rational Ramanujan series for 1/π modulo fourth powers of primes

Sumit Kumar Jha · <kumarjha.sumit@alumni.iiit.ac.in>

This repository accompanies the manuscript [`manuscript/main.pdf`](manuscript/main.pdf) (60 pp.),
which proves a uniform mod p⁴ law for all 36 rational Ramanujan-type series for 1/π, including
Ramanujan's 26390n + 1103 series and Chudnovsky's 545140134n + 13591409 series. The manuscript is
self-contained; everything else here is supporting computation, data and working notes.

## The law

The 36 series belong to four hypergeometric families: for s ∈ {2, 3, 4, 6},

    Σ_{n≥0} (An + B) aₙ^{(s)} zⁿ = C√d/π,     aₙ^{(s)} = (½)ₙ(1/s)ₙ(1 − 1/s)ₙ/n!³,

with z, A, B ∈ ℚ. Write Sₚ = Σ_{n<p} (An + B) aₙ^{(s)} zⁿ, and let χ be the quadratic character of
ℚ(√−d), so χ(p) = (−d/p). The families s = 2, 3, 4 are attached to the modular curves X₀(ℓ) with
ℓ = 4, 3, 2; the family s = 6 is attached to the class-number-one points of the j-line, and is called
level one.

**Theorem 1.1.** For each of the 36 series and every prime p ≥ 5 dividing neither the denominator of
z nor that of c,

    Sₚ ≡ B·χ(p)·p + c·p³·L(3 − p, χ)   (mod p⁴),

where c is the explicit rational number in Table 1 of the manuscript.

For the 25 series of levels 2, 3, 4 the condition on den(c) is empty. At level one it excludes exactly
two primes: p = 13 for Row 35 (|D| = 67), where the congruence holds only mod p³, and p = 17 for
Row 36, Chudnovsky's series (|D| = 163), where it holds only mod p².

**Theorem 1.2 (the constant at levels 2, 3, 4).** With 𝒢(τ) = (Im τ)²/(4π²)·Σ′|m + nτ|⁻⁴,
D_ℓ(τ) = 𝒢(ℓτ) − 𝒢(τ), γ_s = ½·(1/s)(1 − 1/s) and τ₀ the CM point of the series,

    c = −γ_s · (240/(ℓ² − 1)) · z·A·D_ℓ(τ₀) / (√(1 − z) · L(2, χ)).

Moreover D_ℓ(τ₀) = W·L(2, χ)L(2, χ_real)/π², with χ_real the character of ℚ(√(1 − z)) and W the
rational number of Table 2. The factor γ_s·240/(ℓ² − 1) is 15/2, 10/3, 2 for ℓ = 2, 3, 4.

**Theorem 1.3 (the constant at level one).** Let h₁ = E₆/E₄^{1/2} = 1 − 624q + 64368q² − ⋯ and let
ℛ(h₁) be its real-analytic Eichler integral (Section 10). Then for each of the eleven level-one
series,

    c = −(25/3) · z·A·ℛ(h₁)(τ₀) / (√(1 − z) · L(2, χ)).

The values ℛ(h₁)(τ₀)/L(2, χ) are algebraic of degree at most two; for example
ℛ(h₁)(i√2) = (√10/24)·L(2, χ₋₂₀) and ℛ(h₁)((1 + √−163)/2) = (667√1630815/188428)·L(2, χ₋₄₀₀₂₀).

## Structure of the proof

Part I (Sections 2–8) proves Theorem 1.1 for Rows 1–25 in six steps: the Frobenius matrix of the
symmetric-square equation from Dwork's Frobenius structure; complex multiplication and the weighted
truncation, which reduces the theorem to a congruence for an explicit residue 𝒟₃,ₚ; the syntomic
realization of a weight-four motivic Eisenstein class; a global comparison using a genus identity for
Epstein zeta functions and Borel's theorem; the finite endpoint, where the syntomic regulator reduces
to finite dilogarithms at roots of unity; and direct computation for the small primes. Because the
whole Frobenius matrix is used, the argument never divides by the truncated period, so ordinary and
supersingular primes are treated uniformly.

Part II (Sections 9–13) proves Rows 26–36. Steps 1 and 2 carry over with a new column of constants.
Step 3 does not: the weight-four function required is h₁ = E₆/E₄^{1/2}, which changes sign around
e^{2πi/3} and so is not a modular form, and the series lives on a double cover of the j-line that is
not a modular curve — there is no Eisenstein class to specialize. The modular curve is replaced by the
K3 family of fibres of x + y + z + 1/(xyz³), whose transcendental cohomology is the symmetric square
of the hypergeometric local system. By a theorem of Doran and Kerr the coordinate symbol {x, y, z}
extends to a motivic class on this family with exactly the required de Rham realization. At a CM point
the fibre carries one extra algebraic curve, which replaces the graph of the CM endomorphism; this
gives the congruences with a rational constant c′ (Theorem 10.16). Identifying c′ = c occupies
Sections 11–13: the extra curve is found explicitly as a section of an elliptic fibration (a polynomial
solution of a single Hesse cubic identity for |D| ≤ 67; for |D| = 163 the degree-41 section is obtained
from the Shioda–Inose structure), the pushforward of {x, y, z} along it is evaluated in a Bloch group,
and the denominator of its regulator is bounded through the Lichtenbaum conjecture by the order of a
tame kernel.

## Published results used in Part II

Part II cites, besides standard material, the Lichtenbaum conjecture for imaginary quadratic fields
with its 2-part (Burns–de Jeu–Gangl–Rahm–Yasaki, Cor. 2.6); Suslin's exact sequence for K₃^ind;
Galois descent for K₃^ind (Merkurjev–Suslin), used only in the second of two proofs at |D| = 163 and
for the exact value #K₂(𝒪_ℚ(√−10005)) = 2312; Levine's localization sequence; the realizations of
symbols and functoriality of rigid syntomic cohomology; Goncharov's polylogarithmic complex; and the
tame kernels of Belabas–Gangl. Remark 13.14 of the manuscript gives the precise statements and
sources.

## Status of the computations

The manuscript distinguishes the following kinds of computation, and says at each use which it is.

- **Exact.** Identities of polynomials and rational functions, factorizations, Galois cycle types,
  class groups, the Hesse and Inose identities, the index and order computations for the tame kernels,
  and both sides of the law modulo p⁴ for the small primes.
- **Certified.** The tame-kernel bounds, by Tate's method with explicit certificates:
  #K₂(𝒪_ℚ(√−330)) | 52 and 8 | #K₂(𝒪_ℚ(√−10005)) | 2312, the latter with equality given Galois
  descent for K₃^ind.
- **Certified (ball arithmetic).** The evaluations of D_χ(β_S), L(2, χ), r_D, ℛ(h₁)(τ₀) and the
  ratio |D_χ(β_S)|/(y₀ℛ(h₁)(τ₀)) for all eleven level-one sections. They are computed in Arb ball
  arithmetic (FLINT), so every value is an interval guaranteed to contain the true one; roots are
  isolated rigorously and the tail of the q-series for ℛ(h₁) is bounded explicitly. Each identifies a
  number known a priori to be an integer or a rational of bounded denominator, and each interval is
  narrower than the separation needed by many orders of magnitude (10⁻¹⁵⁸ against 9·10⁻⁶⁵ at
  |D| = 163; 10⁻¹⁸³ against 10⁻²¹ for |D| ≤ 67). Two independent programs agree:
  `scripts/certify_level1.py` (all eleven) and `scripts/certify_level1.c` (the six with rational
  coefficients, including |D| = 163). Together they take a few seconds.
- **Floating point only.** The second proof at |D| = 163, through the Inose curve and Galois descent.
  The first proof, through the degree-41 Hesse section, is certified and does not depend on it.

## Verification

- **The law, levels 2, 3, 4.** Exact for all 25 series and all good primes p < 140
  (`scripts/check_law.py`, `data/law_table.csv`).
- **The law, level one.** Exact for all 11 series and all good primes 7 ≤ p < 170
  (`scripts/check_law_level1.py`, `data/law_table_level1.csv`), and, as a check on Part II, for all
  384 primes 211 ≤ p < 3000 allowed by the standing assumption
  (`data/level1_law_check_211_3000.json`), together with the three primes 263, 10177 and 1045493 that
  divide B for |D| = 43, 67, 163.
- **The closed formula for c.** Agrees with the fitted constants to 70 digits at level one, and the
  regulators to all 45 stored digits (`scripts/level1_closed_form.py`, `data/c_formula_check.csv`).
- **The level-one identifications, certified.** `scripts/certify_level1.py` and `scripts/certify_level1.c`
  certify r_D for all eleven sections, the archimedean ratio 40 (to within 10⁻¹⁵⁷), and the positivity
  of ℛ(h₁)(τ₀); the enclosures are in `data/level1_certificate.json` and `data/level1_certificate_c.txt`.
  Negative controls (a wrong rational, a corrupted section) are rejected.
- **The manuscript's numbered statements.** `scripts/check_manuscript.py` runs one check per numbered
  statement in the manuscript's own notation (about a minute); `scripts/check_level1_steps.py` does the
  same for Sections 9–10 with the s = 6 constants N = 1728, β = (120, 1104, 2592), γ = 5/72, μ = 31
  (about two minutes).

## Layout

| Path | Contents |
|---|---|
| `manuscript/main.tex`, `manuscript/main.pdf` | **The manuscript** (60 pp., two parts, 13 sections): the full proof for all 36 series |
| `manuscript/level1_*.tex` | Part II, one file per section: `family`, `regulator`, `curve`, `tame`, `bloch` |
| `notes/numerical_companion.tex`, `.pdf` | Worked example at p = 13 and the list of numerical checks (not needed for the proofs) |
| `data/law_table.csv` | The 25 series of levels 2, 3, 4 with χ and c (Rows 22–25, the series 644n+41, 615n+53, 165n+13 and 14151n+827, complete the list of Chan–Cooper and Chen–Glebov–Goenka) |
| `data/law_table_level1.csv` | The 11 level-one series with χ and c |
| `data/c_formula_check.csv` | The closed formula for c against the fitted constants, with D_real and W |
| `data/level1_section_d*.json` | The explicit Hesse and Inose sections (|D| = 43, 67, 163) |
| `data/k2_330_*`, `data/k2_10005_fast/` | Tame-kernel data for ℚ(√−330) and ℚ(√−10005) |
| `scripts/certify_level1.py` | Certified (Arb ball arithmetic) evaluation of D_χ(β_S), L(2,χ), r_D, ℛ(h₁)(τ₀) and the archimedean ratio for all eleven level-one sections, with the separation checks of Section 13 (under a minute) |
| `scripts/certify_level1.c` | Independent C implementation (FLINT 3) for the six sections with rational coefficients, including \|D\| = 163 (a few seconds; build: `gcc -O2 -o certify_level1 certify_level1.c -lflint -lmpfr -lgmp -lm`, run from `scripts/`) |
| `data/level1_certificate.json`, `data/level1_certificate_c.txt` | The certified enclosures from the two programs |
| `scripts/check_law.py`, `scripts/check_law_level1.py` | Exact check of the mod p⁴ law, levels 2–4 and level one |
| `scripts/check_manuscript.py`, `scripts/check_level1_steps.py` | One check per numbered statement of the manuscript |
| `scripts/verify_inputs.py` | The weighted formula (exact), CM eigenline, genus identity, formula for c (numerical) and finite endpoints (exact) |
| `scripts/check_level4_frobenius.py` | The level-4 weighted formula on its own |
| `scripts/level1_closed_form.py` | The closed form ℛ(E₆/E₄^{1/2}) against the 45-digit regulators and the 11 constants c (under a minute) |
| `scripts/level1_conifold.py` | The conifold sum behind L(h₁,3) = 62ζ(3), and exact checks of the mirror map and the Clausen relation |
| `scripts/level1_symmetry.py` | Oddness of ℛ(h₁) under τ ↦ −1/τ, and invariance of Ψ = ℛ(h₁)/ρ |
| `scripts/level1_dk_check.py` | The hypotheses of Doran–Kerr's Theorem 1.7 for φ = x + y + z + 1/(xyz³) |
| `scripts/level1_d8_exact.py`, `scripts/level1_hesse_sections.py`, `scripts/level1_norm_sections.py` | The exact constants at \|D\| = 8; the \|D\| = 7, 12 sections; rebuild and verification of \|D\| = 43, 67 |
| `scripts/hesse_homotopy.c`, `scripts/hesse_sweep.py` | C homotopy solver for Hesse sections and its sweep driver (build: `gcc -O2 -march=native -o hesse_homotopy hesse_homotopy.c -lm`) |
| `scripts/hesse_norm.py`, `scripts/hesse_norm_mixed.py`, `scripts/hesse_norm_numeric.py`, `scripts/hesse_norm_163.py`, `scripts/hesse_norm_roots.py` | Norm-form searches (Ψ = κηB³, mixed multiplicities, the \|D\| = 163 filtering and root parametrization) |
| `scripts/hesse_msolve.py`, `scripts/hesse_singular.py`, `scripts/hesse_guided.py`, `scripts/hesse_reduced.py` | Exact Gröbner and msolve versions of the search, and the guided and reduced variants |
| `scripts/utsumi_section.gp`, `scripts/kummer_cubic_w.gp`, `scripts/utsumi_modp.gp` | Utsumi's construction of the CM section on the Inose model, exact over K or modulo p |
| `scripts/hesse41_*.py`, `scripts/hesse41_*.gp` | \|D\| = 163: the degree-41 Hesse section from the Inose curve (fibrewise trace mod p, integer CRT, exact Hesse identity, D_χ(β) to 349 digits) |
| `scripts/d163_section_crt.py`, `scripts/d163_beta.py` | \|D\| = 163: multimodular reconstruction of the Inose section; exact checks, pull-back to X_λ and D_χ(β) |
| `scripts/curve_beta.gp` | Goncharov's pushforward β for an arbitrary rational curve on X_λ |
| `scripts/inose_d19_check.py`, `scripts/toric_fibrations.gp` | \|D\| = 19 end-to-end check of the Inose route (3 s); scan of monomial elliptic fibrations of X_λ |
| `scripts/k2_fast.c`, `scripts/k2_tate.c` | Tate elimination for K₂𝒪_F with automatic certificates |
| `scripts/k2_lattice*.py`, `scripts/k2_final*.py`, `scripts/k2_final.gp` | The lattice-index and relation stages (python-flint and PARI versions) |

### Superseded

These record the route taken and are kept for reference. Where they disagree with
`manuscript/main.pdf`, the manuscript is correct.

| Path | Note |
|---|---|
| `paper/all21.tex`, `.pdf` | Early working summary, when Part I was organized as a transfer of a single-series proof. Its Theorem 3 is conditional; the manuscript's Part I is self-contained and is not. |
| `notes/level1_construction.tex`, `.pdf` | The first level-one route, through an Eisenstein class on a ρ-cover, which its Conjecture 7.1 left open. Part II reaches the same conclusions unconditionally via Doran–Kerr. Its Sections 8–9 (the proof of L(h₁,3) = 62ζ(3), the invariant form of c) remain valid and are reworked in Section 10 of the manuscript. |
| `notes/step1_level4`, `step2_level4`, `step3_level4`, `levels34` | Working notes on the Frobenius matrix, the model and Fricke involution, the Eisenstein normalization, and levels 3 and 4. |
| `notes/proof_sketch/`, `notes/d163_*.md`, `notes/k2_10005_fast.md`, `notes/literature/`, `notes/survey/` | Proof sketches, the \|D\| = 163 descent and Hesse-section notes, the tame-kernel run log, and literature surveys. |
| `scripts/level1_c_formula.py` | Leading-term approximation of c, replaced by `scripts/level1_closed_form.py`. |

`manuscript/journal/` holds a separate manuscript, *Anomalous Apéry-like series for 1/π*, which is not
part of this paper.

## Running

Python 3 with `sympy` and `mpmath`; some scripts need PARI/GP, `cypari2` or `python-flint`, and a few
need a C compiler. Each script states its purpose and usage at the top.

```sh
cd scripts
python3 check_manuscript.py          # one check per numbered statement (about a minute)
python3 check_law.py 140              # the law, the 25 series of levels 2, 3, 4, p < 140
python3 check_law_level1.py 170       # the law, the 11 level-one series, p < 170
python3 check_level1_steps.py main    # Sections 9–10 with the s = 6 constants (about two minutes)
python3 verify_inputs.py all          # all inputs (a few minutes)
python3 certify_level1.py             # certified level-one identifications (under a minute; needs python-flint)
gcc -O2 -o certify_level1 certify_level1.c -lflint -lmpfr -lgmp -lm && ./certify_level1   # same, in C
```

## Relation to earlier work

Van Hamme observed the p-adic shadows of these series; Zudilin conjectured the congruence mod p³ for
all of them; Chisholm–Deines–Long–Nebe–Swisher proved it mod p², and Beukers mod p³ at split primes.
Individual cases of the mod p⁴ law were known: Row 1 (Bauer's series) by Z.-W. Sun, refining
Mortenson; Rows 2 and 11 by Mao–Wen; Row 4 by Hu–Mao, its half sum being Van Hamme's (K.2), proved by
Osburn–Zudilin; and Row 20, Zhao's conjecture for the 1103 series, in the author's preprint
[`zhao-1103-supercongruence`](https://github.com/ramanujamath/zhao-1103-supercongruence) — which this
paper does not use, since Row 20 is proved here by the same argument as the other 24 series of
Part I. The remaining cases at levels 2, 3, 4, the uniform shape of the law, and Theorem 1.2 are new.
At level one, no case appears to have been known mod p⁴, nor mod p³ at supersingular primes. The value
L(h₁,3) = 62ζ(3) is due to Golyshev–Zagier; Section 10 gives a second proof. The evaluations of
Theorem 1.3 and the tame kernel of ℚ(√−10005) appear to be new.

## AI disclosure

Claude Opus 5.5 (Anthropic) assisted in mathematical exploration and checking of proofs. The author is
responsible for the manuscript.
