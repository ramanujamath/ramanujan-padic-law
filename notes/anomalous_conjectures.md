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

## 4. Finite-dilogarithm form of the p³ term
(being filled in; see `data/anomalous/fit_p3dilog.json`)
