# Literature for congruence (C) of rem:p3L8 (2026-12-19)

(C): Σ_{r≤(p−1)/2} (−1)^r (4H_{2r} − H_r)/r² ≡ (17/8) B_{p−3} (mod p), p ≥ 11.

Read in this session (abstract-level or summaries of the arXiv text; equation numbers are those of the arXiv versions):

- **J. Singer, J. Zhao, Finite and symmetrized colored multiple zeta values, arXiv:1512.03691.** Finite colored MZVs ζ_A(N)(s;η) = Σ_{p>k1>…>kd>0} Π η_j^{k_j}/k_j^{s_j}. Proved: stuffle (Thm 3.2), reversal (eq. 13), and the *linear shuffle* relations ζ_ш(u ш v) = ζ_ш(τ(u)v), u a level-1 word (Thm 3.3; ζ_ш = ζ_* ∘ q, q sends y_{s1,η1}y_{s2,η2}… to y_{s1,η1}y_{s2,η2/η1}…). The paper works with p ≡ −1 mod N, but the proof (coefficients of z^p of iterated integrals) only needs the colours to be p-adic units. Conjecture 6.4: for N = 4 the weight-w span over Q(i) has dimension 2^{w−1} (4 at weight 3). No distribution or duality relations are proved there. This is the ingredient the earlier attempt lacked.
- **S. Mattarei, R. Tauraso, Congruences for central binomial sums and finite polylogarithms, arXiv:1012.1308 (J. Number Theory 2013).** Polynomial congruences for £_d(x) = Σ_{k<p} x^k/k^d: inversion (3), its mod-p² form (4), (6) £2(x) ≡ £2(1−x) + x^p£2(1−1/x), (8) ½Q_p(x)² ≡ −x^p£2(x) − (1−x^p)£2(1−x), the weight-3 functional congruence (9) (a finite Landen identity with polynomial coefficients), and (10) Σ_{k1<…<kd} x^{kd}/(k1⋯kd) ≡ (−1)^{d−1}£d(1−x). Section 4: £2(±i), £3(±i), and Theorem 4.2: £2(1±i), £2((1±i)/2) in terms of q_p(2)², E_{p−3}; its proof uses Re £1(i), a quarter-range sum, modulo p². No trilogarithm at (1±i)/2 and no (−1)^k half-range sums.
- **S. Seki, New functional equations of finite multiple polylogarithms, arXiv:1706.09136 (Tohoku Math. J. 2020).** t ↔ 1−t symmetries for £^{OY}_{{1}^n}; no two-variable functional equations, no t ↦ 1/t. Not used.

From the earlier attempt (notes in rem:p3L8 (10)): Tauraso arXiv:1009.5375 (A1 ≡ 2χE_{p−3}), Hessami Pilehrood–Tauraso, Sakugawa–Seki arXiv:1509.07653, Seki arXiv:1605.06739: no evaluation of half-range alternating sums of H_k/k² or H_{2k}/k².

Not checked in this session: Z.-W. Sun's and Z.-H. Sun's quarter-range congruences modulo p², p³ (Lehmer-type, Bernoulli and Euler numbers), Dilcher–Skula, Granville, Wang–Cai, Tauraso–Zhao (alternating MHS). The quarter-range results modulo higher powers of p are the likely input for the last relation (see rem:p3L8 (12)).

## What came out
- Proved: the formula A4 ≡ 29/24 B − χEq + q³/6 − 8Λ (certificate, `scripts/l8_C/cert_A4.py`); the two-variable congruence for Σ x^k y^j/(jk), y ∈ {−1, ±i} (by differentiation).
- Open: (C) ⇔ the formula for A3 ⇔ one more relation among level-4 values of weight 3; the x ↔ 1−x dualities at the Gaussian orbit (MT11 (6)–(10), integrated two-variable congruences) give none.
