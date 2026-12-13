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
