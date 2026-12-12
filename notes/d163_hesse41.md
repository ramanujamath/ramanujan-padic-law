# d = 163: the degree-41 Hesse section, recovered from the Inose curve (agent-A, task A; December 12, 2026)

Summary in `level1_construction.tex`, Remark `rem:K2gap`, paragraph "The Hesse section at d = 163, without descent".

## Result

The Hesse section of Lemma `lem:hesse` exists at d = 163, with integer coefficients:
P(s) = s·A(s), R(s) = −s²·R₁(s), s = z − λ/2, w = w₀ − s², w₀ = −160080, λ² = −640320.
- A is monic of degree 40. R₁ is even of degree 40.
- The coefficients have up to 106 digits; they are in `data/level1_section_d163.json`.
- P³ + P̃³ + wRPP̃ = R³ holds identically over ℚ.

Then:
- D_χ(β)/(√40020·L(2,χ₋₄₀₀₂₀)) − 3335/578 = O(10⁻³⁴⁹) at 360 digits, and the trivial component is O(10⁻³⁶²).
- An independent mpmath evaluation (`level1_hesse_sections.beta_D_general_common`, 200 digits) agrees to 4·10⁻¹⁷⁶.
- [F′:H] ≤ 14!·26!·(2²·2!)(2⁴·4!)(2¹⁴·14!) < 1.6·10⁵⁶. Over ℚ, A factors in degrees 14 and 26, and R₁ in degrees 4, 8 and 28, each even in s.
- With h₂ | 2312, the denominator is less than 12·2312·1.6·10⁵⁶ < 4.3·10⁶⁰, so the rational is 3335/578.
- Hence c′ = c = 5/36992 at d = 163. The argument is the d = 67 one verbatim, with no Galois descent; agent-B's descent proof is independent.

## Method

1. `hesse41_setup.py` rebuilds the Inose curve Z exactly and saves x, y, z ∈ H(u) to `data/hesse41/Z.bin`. The degrees are 162/161, 199/203 and 122/121.
2. `hesse41_trace.py`, `hesse41_trace.gp`: modulo p with λ ∈ 𝔽_p, for z₀ ∈ 𝔽_p:
   - the fibre is the cubic X²Y + XY² + Z³ = wXYZ, with X = xz, Y = yz, w = z₀(λ − z₀), origin the flex (1:−1:0);
   - Z meets it in the roots of num(z) − z₀·den(z), of degree 122;
   - the points are added with the chord–tangent law in projective coordinates; each Galois orbit is summed in 𝔽_{p^k} with Frobenius and then descended to 𝔽_p.
   The result is tr(Z)(z₀). It takes 0.2–0.9 s per fibre.
3. Rational reconstruction from 180 fibres. X(tr Z) has degree (82, 80) and Y has degree (80, 81), so the interpolation is overdetermined.
   - tr(Z) itself has the square numerator A₀² with A₀ odd: it is not of Hesse shape.
   - tr(Z) + (1:0:0), with (1:0:0) a 3-torsion section, is of Hesse shape: X = −A²/(Ã·s·R₁) and Y = +Ã²/(A·s·R₁), i.e. P = sA, R = −s²R₁ (`hesse41_analyse.gp`).
   - Both signs of λ mod p give the same A and R₁, so P, R ∈ ℚ[s].
   - (At height d/2 this is consistent with μ² = 1: tr(Z) = ±S + torsion.)
4. `hesse41_prime.py` runs one prime, in about 3 min at p ≈ 2⁶².
5. `hesse41_reconstruct.py` does the reconstruction and the evaluation.
   - Centred CRT over 8 primes; the coefficients are stable when one prime is left out.
   - It checks the Hesse identity over ℚ exactly. This certificate makes the reconstruction rigorous whatever the number of primes.
   - It then evaluates Prop. `hessebeta` (common root s = 0 as in Remark `rem:commonroots`) in PARI at PREC + 60 digits.
   - Running it takes 3 s at 130 digits and 10 s at 300.

## Structure (compare Remark `rem:d163`)

- **Norm form.** E₁, M and R₁ have degree 19, 20 and 20 in t = s², and M is monic. D = 6E₁ + WR₁ = c·t·(W² + 3W + 9)·G³ with
  G = W⁶ + 220905W⁵ + 14098319670W⁴ + 282309170249309W³ + 1509418556822605158W² + 1590261077297597289273W + 188720582339080335721241.
  This is the predicted pure cube (e = 2, deg G = 6). R₂ = R₁/G has degree 14 in t and splits over ℚ(√−3) as B·B̃ with deg B = 14.
- **Zero section.** gcd(R, E) = s²·G(w₀ − s²) has degree 14 = S·O, as Prop. `hesselattice` requires.
- **The guesses of Remark `rem:d163`.**
  - G(w₀) = 7⁸·11⁵·19¹¹·127².
  - B(0)² = −3⁴·7¹⁶·11¹⁰·19²⁴·127⁶, so |B(0)| = 9f·|G(w₀)| with f = 19·127 holds.
  - The extrapolations B(0) = 3^a f³ and G(w₀) = 3^{a−2} f² fail: 7 and 11, the other primes of q = 7·11·19·127, enter.
  - So the earlier search fixed the wrong normalisation. With the condition-number problem described there, this explains why it found only near-solutions.
