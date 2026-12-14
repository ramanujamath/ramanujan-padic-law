# Conjectural p-adic laws for the anomalous Apéry-like 1/π series (overnight run, 2026-12-13/14)

> **Consolidated write-up (14 Dec 2026):** `notes/proof_sketch/anomalous_series_draft.tex` / `.pdf` — conjectures, proved results, numerical structure and the open step. Earlier working versions are in `notes/proof_sketch/history/`.


Companion to `notes/apery_like_survey.md`. All statements are numerical conjectures: exact computations of
S_p = Σ_{n<p} (A+Bn) u_n z^n mod p^4 for every prime 7 ≤ p ≤ 4000 not dividing the data
(`scripts/c/lawdata.c`, data in `data/anomalous/NN.txt`, catalogue `scripts/anomalous_catalogue.py`), and fits of the
residues by lattice reduction on 150–220 primes, checked on all (≈500) primes. Fits with large coefficients are rejected.

## 0. Morning summary
1. **p² term: identified for all 74 anomalous series** (section 2, 2a). Always X_p = (1/N)·Im log_p(W) with W an
   S-unit of ONE quadratic subfield of the genus field of the CM order (or a rational S-unit, where it becomes a
   combination of Fermat quotients). For class number ≥ 4 the field ℚ(t₀, √D) is multiquadratic and W lies in a
   *real* quadratic subfield (e.g. ℚ(√6), ℚ(√33), ℚ(√177)). Every fit is checked on 190–370 held-out primes.
2. **Complete mod p⁴ law** S_p ≡ Aχp + χp²X^ + p³[cL(3−p,χ) + quadratic in logs + finite dilogarithms] (section 4):
   for the 30 rational-W series (held-out checked) and now also for 40 of the 44 quadratic-W series (section 4b), 70 of 74 in all. There
   the p² lift has to be **Frobenius-twisted** (an extra (1 − (m/p))X_p appears at p³, exactly) and the
   √m-component of the finite dilogarithm is twisted by (m/p). Status file: `data/anomalous/p3_status.json`.
3. Negative results: level 11 (Cooper): S_p/(pA) mod p is not a character, not a_p(11a)/c, not a combination with
   Fermat quotients (all fundamental discriminants |d| < 2000 tried), and not of small multiplicative order: the
   leading term there is of a different nature.

## 1. The 74 anomalous series
C(2n,n)×(Zagier sporadic sequence) families 6A (7,2,−8), (10,3,9), level 5 (11,3,−1), level 8 (12,4,32), (17,6,72),
level 9 (9,3,27), the Legendrian products C(2n,n)×(32,12,256), ×(54,21,729), Franel⁴ (level 10), Cooper's level 7 and
the Apéry-like (14,6,192,−12). For every one of them

  S_p ≡ A χ(p) p   (mod p^2)     (Zudilin's congruence, χ = χ_D),

but not mod p^3.

## 2. The p² term (main finding)
Write X_p := χ(p)(S_p − Aχ(p)p)/p² mod p. **For 58 of the 74 series, X_p is a fixed rational combination of p-adic
logarithms of algebraic numbers attached to the CM point**, of three kinds:

* Fermat quotients q_p(ℓ) = (ℓ^{p−1}−1)/p for primes ℓ | 6z  (i.e. X_p = ½ q_p(W) with W ∈ ℚ^×);
* β_k(p): the p-adic log of the fundamental unit ε_k of ℚ(√k), defined by ε_k^{p²−1} ≡ 1 + p(α + β_k√k) (mod p²),
  for k = 2, 3, 5 (real quadratic subfields of the genus field of the CM order);
* Im_K(π)(p): the "imaginary part" of the p-adic log of an element π of the CM field K = ℚ(√D) of norm a power of a
  prime ℓ | 6z that splits in K: π^{p²−1} ≡ 1 + p(a + b√m) (mod p²), Im_K(π) := b.  (Equivalently log_p(π/π̄)/(2√m).)

Examples (all verified at all primes 200 < p < 4000):

| family | z | A+Bn | D | X_p |
|---|---|---|---|---|
| 6A | 1/96 | 1+5n | −8 | −Im(1+√−2) |
| 6A | 1/50 | 2+9n | −4 | −4 Im(2+i) |
| 6A | −1/49 | 4+15n | −3 | −16/3 Im(2+√−3) |
| 6A | 1/896 | 13+90n | −7 | 8 Im((1+√−7)/2) |
| 6A | 1/10400 | 11+102n | −39 | ⅓ Im((5+√−39)/2) − ⅙ Im(1+4√−39) |
| 6A | −1/1123600 | 14903+207621n | −4 | 4 Im(2+i) − 4/3 Im(7+2i) |
| L5 | −1/828 | 29+190n | −23 | 4/3 Im((3+√−23)/2) − 8/3 Im(2+√−23) |
| Franel⁴ | 1/36 (Yang) | 1+4n | −15 | 6 Im((1+√−15)/2) |
| Franel⁴ | −1/20 | 1+3n | −4 | 3/2 Im(2+i) |
| Cooper 7 | 1/125 | 4+21n | −4 | 3 Im(2+i) |
| L8 | 1/64 | 1+6n | −4 | −q_p(2) |
| L8 | 1/160 | 1+6n | −20 | −⅓ β_5 |
| L8 | −1/32 | 1+3n | −8 | β_2 |
| (10,3,9) | 1/100 | 3+16n | −3 | 2q_p(2) − q_p(5) |
| (10,3,9) | −1/45 | 2+7n | −15 | 4/9 β_5 |
| (17,6,72) | 1/144 | 1+7n | −4 | −β_3 |
| L9 | 1/640332 | 58831+786638n | −3 | −2q_p(2) − 20q_p(7) + 16q_p(11) |
| Leg(54,21,729) | −1/108 | 1+3n | −24 | 3β_2 |

Full lists: `data/anomalous/fit_p2.json` (rational W and real units), `fit_cm.json` (CM-field elements),
`fit_genus.json`, `fit_genus2.json` (attempts on the rest).

Structural observations.
* Series with the same character D in the families 6A, L5, Franel⁴ and Cooper 7 have **proportional** p² terms, and the
  element π always lies above a prime ℓ dividing the denominator of z (D = −4: ℓ = 5 for z = 1/50, −1/400, −1/20, 1/125;
  D = −8: ℓ = 3 for z = 1/96, 1/72, 1/1296; D = −3: ℓ = 7 for −1/49, 1/147; D = −7: ℓ = 2).
* In every identified case W lies in the genus field of the CM order (ℚ, a real quadratic subfield, or K itself).
* Mechanism (conjectural): these families are algebraic transforms of each other. For C(2n,n)×(a,b,c),
  x = t(1 − a t + c t²)/(1 − c t²)², with F(x) = R(t) f(t)², f the weight-one Zagier series (checked to 50 terms for
  (7,2,−8), (10,3,9), (12,4,32)). A truncated sum does not commute with an algebraic change of variable; the defect
  at p² is the p-adic logarithm of the algebraic factor at the CM point, which lies in the genus/ring class field.

### 2a. The last 16 series (resolved in the second half of the night) — now 74/74
These were the series with CM class number ≥ 4. For the C(2n,n)×(a,b,c) and Legendrian families, x(t₀) = z has a
root t₀ of degree 4 and **F = ℚ(t₀, √D) is always multiquadratic** (triquadratic of degree 8, or biquadratic of degree 4
for the Legendrian ones; `nfsubfields`) — i.e. F is the genus field. Fitting X_p against the Im-logs of the
(S-)unit groups of **all** quadratic subfields of F (S = primes | 6zAB) gives, for every one of the 16 series, a
small-height fit that uses **a single quadratic subfield** k = ℚ(√m), and that was validated on all held-out primes
(fit on the first 150 admissible primes ≥ 100, checked on the next 191–370, no exception):

  **X_p ≡ (1/N) · Im_k log_p(W)  (mod p)**,  where W^{p²−1} ≡ 1 + p(a + b√m) (mod p²), Im_k log_p(W) := b.

| # | family | z | A+Bn | D | k | X_p |
|---|---|---|---|---|---|---|
| 14 | (10,3,9) | 1/900 | 1+7n | −8 | ℚ(√6) | ⅛ Im log(−16+√6), N(W) = 2·5³ |
| 15 | (10,3,9) | 1/10404 | 7+65n | −24 | ℚ(√2) | 1/24 Im log(71−8√2), N(W) = 17³ |
| 19 | (10,3,9) | −1/396 | 7+40n | −11 | ℚ(√33) | Im log(561+161√33) |
| 22 | (10,3,9) | −1/1123596 | 2587+36040n | −59 | ℚ(√177) | ⅓ Im log(W), W of norm −2¹⁴·3·23²⁴·59 (7 terms, height 4) |
| 31 | L8 | 1/800 | 1+7n | −24 | ℚ(√6) | ⅓ Im log(−2+3√6), N(W) = −2·5² |
| 33 | L8 | 1/156832 | 193+2310n | −116 | ℚ(√29) | ⅓ Im log(35215−12461√29), N(W) = −2²·13⁸ |
| 36 | L8 | −1/1568 | 23+165n | −8 | ℚ(√2) | Im log(31+41√2), N(W) = −7⁴ |
| 42 | (17,6,72) | 1/2736 | 8+65n | −19 | ℚ(√57) | Im log(285−41√57) |
| 43 | (17,6,72) | 1/24336 | 107+1085n | −4 | ℚ(√3) | Im log(194−55√3), N(W) = 13⁴ |
| 49 | (17,6,72) | −1/39168 | 73+770n | −51 | ℚ(√17) | −14/3 Im log(4−√17) + 5 Im log((√17−3)/(√17+3)) = ⅓ Im log(171633+38473√17), N(W) = 2³² |
| 55 | Leg(32,12,256) | −1/4032 | 1+8n | −7 | ℚ(√7) | ¼ Im log(5+√7), N(W) = 2·3² |
| 59 | Leg(54,21,729) | 1/1836 | 11+96n | −51 | ℚ(√17) | 24 Im log(4−√17) + 18 Im log((√17+3)/(√17−3)), N(W) = 2³⁸ |
| 60 | Leg(54,21,729) | −1/3267 | 2+15n | −15 | ℚ(√5) | −48/25 Im log((1−√5)/2) + 18/25 Im log((1−3√5)/(−1−3√5)), N(W) = 11³⁶ |
| 62 | Leg(54,21,729) | 1/110700 | 527+6144n | −123 | ℚ(√41) | 5 terms, height 36 |
| 64 | Leg(54,21,729) | 1/27000108 | 87659+1500000n | −267 | ℚ(√89) | 5 terms, height 54 |
| 69 | Franel⁴ | 1/5776 | 47+408n | −95 | ℚ(√−95) | Im log(7787−261√−95), N(W) = 2²⁶ |

Exact term lists: `data/anomalous/fit_quadsub.json`; the combined W: `data/anomalous/p2_quadsub_summary.json`
(scripts `fit_quadsub.py`, and `fit_quartic.py` for the equivalent fit in the octic field itself, also validated).

So **every one of the 74 anomalous series has a p² term of the form (1/N)·Im log_p(W), W an S-unit of one quadratic
subfield of the genus field (or a rational S-unit, where "Im" is replaced by q_p)**. For the real-quadratic cases the
p² term is not a CM-type quantity at all: it is a p-adic regulator-type quantity of a real quadratic field.
Observation: k is never ℚ(√D) itself for the C(2n,n)-type families once h(D) ≥ 4; it is a real quadratic subfield of
the genus field (ℚ(√6) for D = −24, ℚ(√33) for D = −11·3, …).

## 3. The p³ term (partial)
With the p-adic-log lift X^_p := Σ c·log_p(W^{p²−1})/(p(p+1)) mod p², the residue
Y_p := χ(p)(S_p − Aχ(p)p − χ(p)p²X^_p)/p³ mod p is **not** of the form c·L(3−p,χ) + (quadratic in the logs) in general,
even allowing L(3−p,ψ) for all odd ψ of conductor ≤ 60. It is in four cases:
L8 1/64: −6 L(3−p,χ_{−4}) + ½ q_p(2)²; L8 −1/128: 14 L + ½·(...)…  (see `data/anomalous/p3_fit_p2.json`).
**Finite dilogarithms are needed**: with Li₂,p(x) := Σ_{k=1}^{p−1} x^k/k² mod p over S-units x (x and 1−x S-units,
S = primes | 6zAB), small-height fits appear (section 4).

## 4. Finite-dilogarithm form of the p³ term — a complete mod p⁴ law for the 30 rational-W series
Notation: λ_p(ℓ) := log_p(ℓ^{p−1})/p (mod p²) (so λ_p(ℓ) ≡ q_p(ℓ) mod p), X^_p := Σ a_ℓ λ_p(ℓ) with the a_ℓ of
section 2, and the finite dilogarithm  Li₂,p(x) := Σ_{k=1}^{p−1} x^k/k² (mod p).

**Conjecture (rational W).** For each of the 30 series of section 2 whose p² term is a combination of Fermat quotients,
with S = {primes ℓ ≤ 50 dividing 6zAB}, there are rational numbers c, d_x, e_{ℓm} such that for all primes p ∤ 6zABD

  S_p ≡ A χ(p) p + χ(p) p² X^_p + p³ [ c L(3−p, χ) + χ(p) ( Σ_x d_x Li₂,p(x) + Σ_{ℓ≤m} e_{ℓm} q_p(ℓ) q_p(m) ) ]   (mod p⁴),

x running over the S-units with 1 − x an S-unit (up to the six-fold symmetry). The fits were made on 200 < p < 1200 and
then **checked on all 181–182 primes 1200 < p < 2600 with no exception, for all 30 series**
(`data/anomalous/fit_p3dilog.json`, field `heldout`; scripts `fit_p3dilog.py`, `validate_p3dilog.py`).
The representation is not unique (the Li₂,p(x) satisfy the finite analogues of the dilogarithm functional equations),
so only the existence of a small-height representation is significant (heights 9–1275 against ≈10⁶–10⁸ for a random fit).

Simplest cases (λ = λ_p, q = q_p, L = L(3−p,χ)):

* L8, Σ(6n+1)u_n/64ⁿ, χ = χ₋₄:  S_p ≡ χ(p) p − χ(p) p² λ(2) + p³(−6L + ½χ(p) q(2)²), i.e. S_p ≡ χ(p) p 2^{1−p} − 6p³L (mod p⁴).
* L8, Σ(30n+7)u_n(−1/128)ⁿ, χ₋₄:  S_p ≡ 7χ(p)p + 2χ(p)p² λ(2) + p³(14L − 2χ(p) q(2)²).
* L9, Σ(7n+2)u_n(−1/54)ⁿ, χ₋₃:  S_p ≡ 2χ(p)p + χ(p)p²λ(2) + p³(33/8 L − ½χ(p) q(2)²).
* L9, Σ(133n+26)u_n(−1/243)ⁿ, χ₋₃:  S_p ≡ 26χ(p)p + 2χ(p)p²λ(3) + p³(39L − 2χ(p) q(3)²).
* (17,6,72), Σ(10n+3)s_n(−1/64)ⁿ, χ₋₃:  S_p ≡ 3χ(p)p + 3χ(p)p²λ(2) + p³(45/4 L + χ(p)(−2Li₂,p(−2) − 5/2 q(2)²)).
* (10,3,9), Σ(80n+13)s_n/324ⁿ, χ₋₃:  S_p ≡ 13χ(p)p + χ(p)p²(λ(3) − 2λ(2)) + p³(−21L + χ(p)(−2Li₂,p(−2) + 4q(2)² − 2q(2)q(3) − q(3)²)).
* Leg(32,12,256), Σ(8n+1)s_n/576ⁿ, χ₋₄:  p² term −½λ(3); p³: −6L + χ(p)(−3Li₂,p(−2) − Li₂,p(−3) + 3q(2)² − 9q(2)q(3) + 2q(3)²).

Since Li₂,p(−1) ≡ 0, Li₂,p(2) and Li₂,p(1/2) reduce to q_p(2)² (classical), the series whose W involves only the prime 2
need no dilogarithm at all.

## 4b. The p³ term when W lies in a quadratic field: the Frobenius twist
For W in k = ℚ(√m) the right lift of the p² term is the **Frobenius-twisted logarithm**: with
I_p(g) := Im_k[(p−1)/p · log_p g] (mod p²), the residue

  Y_p := χ(p)(S_p − Aχ(p)p − χ(p)p² X^_p)/p³,   X^_p = Σ c_t I_p(g_t) + Σ a_ℓ λ_p(ℓ),

contains the extra first-order term **(1 − (m/p))·X_p**: it vanishes when p splits in k and equals 2X_p when p is
inert. This is exactly what one gets by replacing (p−1)/p·log g with −log_p(g^{σ_p}/g^p)/p, σ_p the Frobenius
(σ_p g = ḡ for inert p). After that correction the p³ term has the same shape as in the rational case:
c L(3−p,χ) + quadratic expressions in the first-order logs + finite dilogarithms Li₂,p(α) of S-units α of k, where
**the "real" component of Li₂,p(α) enters untwisted and the √m-component enters twisted by (m/p)** (as Galois
equivariance requires).

**Conjecture (quadratic W).** Let X_p = Σ_t c_t Im_k log_p(g_t) + Σ_ℓ a_ℓ q_p(ℓ) be the p² term of section 2, with
the g_t S-units of the quadratic field k = ℚ(√m) and S = primes | 6zAB. Define the Frobenius-twisted lift
X^F_p := X^_p + p(1 − (m/p))X_p (mod p²). Then for all primes p ∤ 6zABDm

  S_p ≡ Aχ(p)p + χ(p)p² X^F_p + p³[ c L(3−p,χ) + χ(p)( Q(q_p(ℓ), I_p(g_t)) + Σ_α (d_α Re Li₂,p(α) + d'_α (m/p) Im Li₂,p(α))
        + Σ_x e_x Li₂,p(x) ) ]   (mod p⁴),

with c, d, d', e rational, Q a quadratic form with rational coefficients, α over S-units of k with 1−α an S-unit
(Li₂,p(α) computed in 𝔽_p[√m] = 𝔽_p or 𝔽_{p²}, Re/Im its two coordinates) and x over rational S-units with 1−x an
S-unit. (When k = ℚ(√D) is the CM field, (m/p) = χ(p).)

Evidence: the fit is made on the first 150–440 admissible primes 200 < p < 4000 and checked on all remaining primes
< 4000 with no exception. In every validated case the first-order part of the fit is **exactly (1 − (m/p))X_p**
(modulo the identically vanishing combinations), confirming the Frobenius twist. Status: `data/anomalous/p3_status.json`
(`scripts/p3_status.py`); individual fits in `data/anomalous/fit_p3q2*.json`.

Observations.
* For many CM-field cases the L-term is absent (c = 0): 6A at 1/96, 1/320, −1/112, −1/400, 1/50, L5 at 1/72.
  Otherwise c is small: 6A 1/896: −7; 6A −1/49: −1/3; L5 1/147: −2/5; (10,3,9) −1/45: 5/2; (10,3,9) −1/396: 22/3;
  L8 1/160: −5/2; L8 1/800: −1; (10,3,9) 1/900: −2/3; Leg(32,12,256) −1/4032: 63/64.
* The prime of A sometimes has to be in the dilogarithm set (6A at 1/39200, A = 53: fails with S ≤ 50, validated on
  152/152 primes once 53 is allowed).
* **Implementation that made the difference** ("lean" mode of `fit_p3q2.py`): build the Frobenius twist into the
  lift and use only the Galois-compatible twists (Re Li₂ untwisted, Im Li₂ twisted by (m/p)); this cuts the number
  of unknowns by a factor ≈4, so much larger S-unit sets (denominators up to 400, all primes of 6zAB, including the
  prime of A) and data up to p < 6000–8000 become affordable.
* Status at the end of the night: **70 of 74** series have a held-out-validated mod p⁴ law (see
  `data/anomalous/p3_status.json`). Open: 6A at −1/2704 and −1/1123600 (D = −4, z with large square denominators
  52², 1060²), and (10,3,9) at −1/1123596 (D = −59), Leg(54,21,729) at 1/27000108 (D = −267) (not yet found with the large sets; runs interrupted by an environment restart). For the two 6A
  cases even 200+ dilogarithm features give no small fit, so something structurally new may enter (the CM order
  has large conductor there).

Simplest example (6A, Σ(5n+1)u_n/96ⁿ, D = −8, k = ℚ(√−2), validated on 354 held-out primes):
X_p = −Im log_p(1+√−2), c = 0, and with q = q_p, I = I_p(1+√−2), (α) = Li₂,p(α), χ = χ₋₈:
the p³ coefficient is χ(p)[2q(2)² + 2q(2)q(3) − 2q(3)² − 2(q(2)+q(3))I − 2Re(√−2) + χ Im(√−2) + 2Re(−1+√−2)
− χ Im(1+√−2) + 2Re(2√−2) − Re(2+√−2) + χ Im(2+√−2) − 2Re(−1+2√−2) − 2Re(1+2√−2) − χ Im(1+2√−2) + 2Re(2+2√−2)]
(this representation is not unique: the Li₂,p satisfy the finite five-term and inversion relations).

## 5. Next steps
* p³ term for the remaining quadratic-W series (see 4b): try dilogarithms over the ring class field.
* A proof strategy: the change of variable x = t(1−at+ct²)/(1−ct²)² plus Dwork's congruences for truncations of
  algebraic pull-backs; the finite polylogarithms Li₁,p, Li₂,p are exactly what such truncation defects produce.
