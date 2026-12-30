# Published lower-half congruences for Rows 5–36 (wave 4, task 1, 2026-12-30)

Question: for which rows 5–36 of tab:series is there a *published proof* of a congruence for the lower half
S_lo = sum_{k<=(p-1)/2} (Ak+B) a_k z^k modulo p^3 or p^4? (Rows 1–4: prop:halfsplitS2, via Long, Mao, Sun.)

Result: **one hit, Row 12, modulo p^3** (prop:halfsplitGZ). Nothing modulo p^4 for any row with s >= 3.

## The hit

| Row | series | statement | source (opened) | DOI (checked on publisher page) | use |
|---|---|---|---|---|---|
| 12 | (8k+1) C(4k,2k)C(2k,k)^2/(2^{8k}3^{2k}), s=4, z=1/9 | sum_{k<=(p-1)/2} == p(-3/p) (mod p^3), p>3 prime; also sum_{k<p} | V. J. W. Guo, W. Zudilin, A q-microscope for supercongruences, Adv. Math. 346 (2019) 329–358, eqs. (2), (3), Theorem 1.1 (eq. (6) at n=p, q->1) | 10.1016/j.aim.2019.02.008 | S_hi == 0 mod p^3: the p^2 digit P_2 = 0 proved; plus a mod-p congruence for the truncated Clausen square of lem:halfmid at w=9 |

Checked: termwise identity with (8k+1) a_k 9^{-k}; (2), (3), S_hi == 0 mod p^3 and the lem:halfmid consequence at all 76 primes 5 <= p < 400
(scripts/halfsplit_lit_check.py, data/anomalous/outside/halfsplit_lit_check.txt).
The p^3 digit of Row 12 (S_hi/p^3 = -17/8 L(3-p,chi_-3) fitted) is not covered: S_hi/p^3 mod p is 3, 3, 4, 29 at p = 19, 23, 29, 31.

## Why there can be no other hit of the usual shape

S_lo == B chi(p) p (mod p^3) (i.e. P_2 = 0) holds at all admissible 19 <= p < 400 only for Rows 1–4 and 12; for every other row
it fails at all but at most two primes (script, [P2=0] table). The fitted P_2 of those rows are non-zero combinations of
Fermat quotients (z<0) or of quadratic constants lambda_m(l) (z>0). A published mod-p^3 half-sum congruence for them would
have to contain such terms; none of the papers below has one.

## Papers opened, row families covered, outcome

All statements below were read in the paper (arXiv/HTML or publisher page). "Full" = sum over k < p (covered mod p^4 by [Jha]).

| Paper | relevant content | outcome for Rows 5–36 |
|---|---|---|
| Guo–Zudilin, Adv. Math. 346 (2019), arXiv:1803.01830 | Thm 1.1/1.4: (8k+1)/48^{2k} (Row 12), half and full, mod p^3; Thms 4.x: (1/d)_k^3 families, s=2 | **Row 12 half, mod p^3** |
| Guo–Zudilin, "The method of creative microscoping", arXiv:1912.06829 (survey) | only the (8k+1)/9^k series among levels 3, 2, 1 | nothing new |
| W. Zudilin, slides "Creative microscoping" (SLC 81) | (20k+3)(-1/4)^k full mod p^3 (WZ, Guillera's pair); 21460k+1123, 26390k+1103 full mod p^3 experimental; (8k+1)/9^k | full sums only |
| W. Zudilin, Ramanujan-type supercongruences, JNT 129 (2009), arXiv:0805.2788 | Thm 3: (20n+3) series full, mod p^3 (WZ); levels 3 and 1 only as conjectures | full only |
| Z.-W. Sun, Open conjectures on congruences, arXiv:0911.5665 (v59) | A3(ii): half sum (35k+8) C(4k;k,k,k,k)/81^k == 8p 3^{p-1} (z = 256/81, not a table row); A4(iii): upside-down sum (11k-3)64^k/(k^3 C(2k,k)^2C(3k,k)) half (z = 16/27 partner, not a table row); both open | no table row |
| Z.-H. Sun, D. Ye, Supercongruences via Beukers' method, arXiv:2408.09776 | half sums for C(2k,k)^3 only; C(4k,2k), C(6k,3k) families full, no linear weight | none |
| Z.-H. Sun, Congruences involving products of three binomial coefficients II, arXiv:2611.16834 | half sums for C(2k,k)^3 only | none |
| Z.-H. Sun, arXiv:2210.17255 | half sums for C(2k,k)^3/(k+1) only | none |
| Z.-H. Sun, arXiv:2007.12042 | all sums over k < p | none |
| C. Wang, Symbolic summation methods and hypergeometric supercongruences, arXiv:1911.09497 | (3k-1)(-1/2)_k^2... and C(2k,k)^3 half sums | none |
| V. J. W. Guo, Further q-supercongruences from a transformation of Rahman (preprint, ECNU page) | (1/4)_k^2(1/8)_k families, (12k+1) | none |
| J. M. Campbell, q-analogues of pi-formulas due to Ramanujan and Guillera, arXiv:2509.05897 | q-series identities, no congruences | none |

Only Guo–Zudilin (2019) is cited in the paper (its DOI checked on sciencedirect). The others are recorded here as searched,
not cited.

## Open (not found in the literature)

- Every s = 3 row (5–10, 23–25): no published half-sum congruence beyond mod p (trivial).
- s = 4 rows other than 12: none. Note that a "half" version of the WZ-proved full congruences for Rows 11 and 13
  ((20k+3)(-1/4)^k, (28k+3)(-1/48)^k) would be false as stated: P_2 = -q_2 and (2/3)q_2 - (1/2)q_3 there.
- Level one (26–36): none.
- Round 2 (2026-12-30): Zudilin's terminating WZ pair for Row 11 (JNT 129 (2009), proof of Thm 3; G needs 2^(4n-5))
  cut at (p-1)/2 proves Row 11's P_2 = -q_2 (prop:halfsplitWZ): boundary terms G(h+1,k) sum to H_{(p-1)/2}.
  Guillera's pair for Row 13 (Ramanujan J. 22 (2010), completed with (1/6)_k(5/6)_k/k!^2) does not terminate in k;
  its pieces are only == 0 mod p, no p^2 digit (rem:halfsplitWZ(2)).
