# Conjectural p-adic laws for the anomalous Apéry-like 1/π series (overnight run, 2026-12-13/14)

Companion to `notes/apery_like_survey.md`. All statements are numerical conjectures: exact computations of
S_p = Σ_{n<p} (A+Bn) u_n z^n mod p^4 for every prime 7 ≤ p ≤ 4000 not dividing the data
(`scripts/c/lawdata.c`, data in `data/anomalous/NN.txt`, catalogue `scripts/anomalous_catalogue.py`), and fits of the
residues by lattice reduction on 150–220 primes, checked on all (≈500) primes. Fits with large coefficients are rejected.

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

Not yet identified (16 series, mostly CM discriminants with class number ≥ 4): (10,3,9) at 1/900, 1/10404, −1/396,
−1/1123596; L8 at 1/800, 1/156832, −1/1568; (17,6,72) at 1/2736, 1/24336, −1/39168; Leg(32,12,256) at −1/4032;
Leg(54,21,729) at 1/1836, −1/3267, 1/110700, 1/27000108; Franel⁴ at 1/5776. Presumably W needs elements of the ring
class field beyond its quadratic subfields.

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

## 5. Next steps
* p³ term for the series whose W involves real units or CM-field elements: needs finite dilogarithms of S-units of the
  quadratic fields (Li₂,p evaluated in F_p[√m]).
* The 16 series of section 2 still unidentified.
* A proof strategy: the change of variable x = t(1−at+ct²)/(1−ct²)² plus Dwork's congruences for truncations of
  algebraic pull-backs; the finite polylogarithms Li₁,p, Li₂,p are exactly what such truncation defects produce.
