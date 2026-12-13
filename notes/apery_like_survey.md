# Does the mod p^4 law extend to Apéry-like 1/π series? (numerical survey, 2026-12-13)

Law tested: S_p = sum_{n<p} (A+Bn) u_n z^n ≡ A χ(p) p + c p^3 L(3-p,χ)  (mod p^4), c rational.

## Method
1. For each sequence u_n: guessed its recurrence (all are order 2 with cubic coefficients),
   computed the log solution of the ODE and the mirror map t(q) to 150 terms (all integral).
2. Evaluated t at τ = i·sqrt(n/m) and 1/2 + i·sqrt(n/m), m ≤ 18, and kept the rational values
   (continued fractions, tolerance 1e-40). 82 rational CM values in all.
3. For each z: recovered B/A from the mod p^2 congruence (CRT + rational reconstruction over 6 primes),
   read off χ from the signs, tested mod p^3 on primes 11..190, then fitted c from half the primes and
   checked it on all of them. L(3-p,χ) = -B_{p-2,χ}/(p-2) mod p.
Numbers: exact modular arithmetic; identification of z and c is by rational reconstruction (numerical evidence, not proof).

## Results
**Original law holds (every prime tested, 37–38 primes each):**
- Apéry ζ(3) (6B): z=-1, B/A=2, χ_{-3}, c=3/2.
- Domb (6C): z=-1/2 (χ_{-4}, c=6); -1/8 (χ_{-3}, 15/4); -1/32 (χ_{-4}, 2); 1/64 (χ_{-3}, -3).
- Almkvist–Zudilin: z=-1 (21/2), -1/9 (15/4), 1/9 (3/2), 1/27 (-3), -1/81 (3/2), all χ_{-3}.
- C(2n,n)·Franel3 (6A): z=-1/16, B/A=3, χ_{-4}, c=2.
These are exactly the families whose recurrence is of Apéry ζ(3) type (leading coefficient (n+1)^3, symmetric "Calabi–Yau" shape).

**Only mod p^2 (an extra p^2 term):** every other CM series found:
Franel4 (level 10, incl. Yang's (4k+1)/36^k, χ_{-15}), Cooper's level 7 (z=1/125), C(2n,n)×Apéry ζ(2) (level 5: 1/72, 1/147),
C(2n,n)×Franel3 (13 further values), C(2n,n)×Σ C(n,k)^2C(2k,k) (13 values), level 8 (10 values), level 9 (2 values).
Four z per family were singular points (fail mod p^2): Domb 1/16, Franel4 1/16, Cooper7 1/27, 6A 1/32.

**Shape of the p^2 term.** For the cases where it could be identified,
  S_p ≡ χ(p) p (A + (p/2) q_p(W))  (mod p^3),  q_p(W) = (W^{p-1}-1)/p,
with W rational: level 8 z=1/64 → W=1/4; z=-1/128 → 16; z=-1/768 → 9/4; z=1/1600 → 64/625;
level 9 z=-1/54 → 4; z=-1/243 → 81; C(2n,n)ΣC(n,k)^2C(2k,k) z=1/54 → 3/4.
For the others W is presumably an algebraic number (p-adic log of a unit), not identified.
In four cases the p^3 term then fits c·L(3-p,χ) + κ·χ(p)q_p(W)^2:
level 8 z=1/64: c=-6, κ=-1/8; z=-1/128: c=14, κ=-3/8; level 9 z=-1/54: c=33/8, κ=-3/8; z=-1/243: c=39, κ=-3/8.
Other cases: p^3 term not yet identified.

Values checked numerically: (π S)^2 = 64 (level 8, 1/64), 243/16 and 19683/4 (level 9), 108/5 (Yang), 64/3 (Domb 1/64).

## Consequence for the paper's method
The proof in Part I transfers directly only to the first group (Apéry/Domb/AZ type and 6A at -1/16):
same leading term, rational c. For the C(2n,n)-type and Franel4/level 7 series the leading term itself carries a
p-adic logarithm, so a statement of the law needs a new p^2 term (and a corrected p^3 term) before any proof.

## Cross-check with agent-A's scan (data/levels/, commit cc081fa)
- All 46 of agent-A's series re-tested with this pipeline: same z, same A+Bn, same χ; mod p^3 fails for all of them.
  Agent-A's extra series (family (17,6,72), level 5 z=-1/828, -1/15228, level 9 z=1/640332) also only mod p^2.
- Agent-A's scan evaluates power series inside the disc of convergence and covers only the C(2n,n)·(Zagier sequence)
  families, so it misses (a) divergent CM points (6A z=-1/16, Domb z=-1/2, Franel4 z=-1/9, where the law HOLDS) and
  (b) the Apéry ζ(3)/Domb/Almkvist–Zudilin families, where the law holds for all 12 series found. Its conclusion
  "the mod p^4 law does not hold" applies to the C(2n,n)-type families only.
- Agent-A's identification S_p ≡ Bχ(p)p·2^{1-p} (mod p^3) at (12,4,32), x0=1/64 is the case W=1/4 below.
- Rational W (S_p ≡ χ(p)p(A + (p/2)q_p(W)) mod p^3) found for 22 series, all with D=-3 or -4, e.g.
  (12,4,32): 1/64→1/4, -1/128→16, -1/768→9/4, 1/1600→64/625;  (9,3,27): -1/54→4, -1/243→81;
  (10,3,9): -1/12→16, 1/54→3/4, 1/100→16/25, -1/108→81/16, 1/324→9/16, 1/39204→176/243;
  (17,6,72): -1/64→64, 1/432→4/81, -1/864→16/3, -1/10368→6561/256, 1/81→3^-16.
  For every series with |D|>4 no rational W in the primes 2,3,5,7 and those dividing z, D, A, B was found.

## Remaining levels (2026-12-13, second pass)
**Systematic family search.** Integer solutions of
 (n+1)^3 u_{n+1} = (2n+1)(a n^2+a n+b) u_n - n(c n^2+d) u_{n-1}, |a|<=40, |b|<=20, |c|<=600, |d|<=60 (checked to n=80),
and of Zagier's (n+1)^2 u_{n+1} = (a n^2+a n+b) u_n - c n^2 u_{n-1}, |a|<=60, |b|<=30, |c|<=1000 (then C(2n,n)·u).
After removing degenerate/rescaled ones and those with non-integral mirror map, the new families are
AZ-type (9,3,-27,0), (12,4,16,0), (16,8,256,0), (11,5,125,0), (14,6,192,-12), (4,2,16,-4), (20,8,432,-48), and the
Hadamard products C(2n,n)×(32,12,256), C(2n,n)×(54,21,729). (The six Zagier sporadic cases were already covered.)

**Law holds (d = 0 families):**
 (9,3,-27,0): z=-1/3 (B/A=2, χ_-3, c=1), z=1/27 (B/A=4, χ_-3, c=-9/4);
 (12,4,16,0): z=-1/4 (B/A=2, χ_-4, c=2);  (16,8,256,0): z=-1/16 (B/A=2, χ_-4, c=6).
 With the earlier Apéry/Domb/AZ results: every CM series of a family with d = 0 satisfies the law (17 series).
**Only mod p^2:** (14,6,192,-12) at 1/36, 1/144, 1/2916; C(2n,n)×(32,12,256) at -1/192, 1/576, -1/4032;
 C(2n,n)×(54,21,729) at 9 points including χ_-123 (z=1/110700) and χ_-267 (z=1/27000108). The last two are the
 class-number-two CM points of the hypergeometric level-3 rows 22-25 (where the law holds): the same CM point, expanded
 in a different coordinate, only satisfies the congruence mod p^2. So the p^2 term is a property of the coordinate
 (an algebraic change of variable), not of the CM point.
**No CM points found** for (11,5,125,0), (4,2,16,-4), (20,8,432,-48) in the scanned range.

**Corrected law in the simplest case.** For C(2n,n)×(12,4,32) (level 8), z=1/64, (6n+1):
 S_p ≡ χ_-4(p) p 2^{1-p} - 6 p^3 L(3-p, χ_-4)  (mod p^4) at all 37 primes 11<=p<190.
 For A>1 or non-square W neither A·W^{(p-1)/2} nor (A-1)+W^{(p-1)/2} gives a rational c: the p^3 term is not identified.

**Level 11** (x = η(τ)^2η(11τ)^2/(5Z), Z = (11E_2(11τ)-E_2(τ))/10; s_n = 1,12,444,20028,..., 4-term recurrence):
 rational CM values z=-1/68 (55n+21) and z=-1/228 (1105n+307), confirmed as 1/π series numerically
 ((πV)^2 = 1336336/2041875 and 168896016/335781875). Here even the mod p^2 congruence fails: S_p ≡ 0 (mod p) but
 S_p/(pA) mod p is not ±1 (not a_p of 11a either). The level-11 operator is not a symmetric square, so the
 method does not apply as it stands.
**Levels 12 and 18** not yet treated (need their Hauptmoduln/weight-2 forms).

## Third pass: levels 11, 12, 18 (2026-12-13)
Tools are now in `scripts/apery_like_tools.py` (series, mirror maps, CM scan, p-adic tests) and
`scripts/eta_families.py` (eta-quotient Hauptmoduln and weight-2 forms on Γ0(N) via Ligozat's criterion).

**Calibration (N = 6).** Families Z(x) with x an eta Hauptmodul invariant under a subgroup H of the Atkin–Lehner group
and Z a weight-2 eta quotient reproduce Apéry (H = <W6>), Domb (H = <W3>, up to sign) and Almkvist–Zudilin (H = <W2>),
and the CM scan (direct eta-product evaluation) recovers the law at z = -1, 1/2, 1/8, 1/32, -1/64, ±1/9, -1/27, 1/81.
Families with Z an Eisenstein combination (dE2(dτ) - eE2(eτ))/(d-e) give CM values but no series (B/A not rational).

**Level 11 (Cooper's four-term sequence** (n+1)^3T(n+1) = 2(2n+1)(5n^2+5n+2)T(n) - 8n(7n^2+1)T(n-1) + 22n(2n-1)(n-1)T(n-2),
T = 1, 4, 28, 268, 3004, ...; Cooper, arXiv:2302.00757). Integral mirror map; rational CM points z = 1/22 and z = -1/44
give the 1/π series with 14n+3 and 221n+67 ((πV)^2 = 1331/196 and 21296/48841, computed from the q-expansions).
As with the independent construction of the second pass: S_p ≡ 0 (mod p) but S_p/(pA) mod p is not ±1, not a fixed
rational, and not a combination of a character and a_p(11a). So Zudilin's mod p^2 shape fails at level 11.

**Levels 12 and 18 (eta-quotient families).** 271 (N=12) and 384 (N=18) integral families Z(x); 22 and 23 of them satisfy
a recurrence with at most 11 terms. Their CM scans give few rational points and none of them yields a series satisfying
even the mod p^2 congruence. Cooper's own level-12 and level-18 sequences are not among these (or have longer
recurrences); this part is inconclusive and needs the families from the literature.
