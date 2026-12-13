# Other levels: exploratory scan (December 2026)

`scripts/levels_scan.py a b c level` finds rational series  sum_k binom(2k,k) u(k) (k + lambda) x0^k = C/pi  for Zagier's
sporadic sequences, (k+1)^2 u(k+1) = (a k^2 + a k + b) u(k) - c k^2 u(k-1) (Chan–Cooper's form at levels 5, 6, 8, 9),
by guessing the order-3 operator, computing the mirror map, and testing CM points tau = {0, 1/2} + i sqrt(n/m), m | 4*level
(calibrated on binom(2k,k)^3: tau = i sqrt(7/4), lambda = 5/42). Output: scan_a_b_c.txt (Re tau, (Im tau)^2, x0, lambda, C^2).

`scripts/levels_law.py` tests  S_p = B chi(p) p + c p^3 L(3-p, chi) (mod p^4)  on them (law_results.txt).

Findings: 46 rational series (levels 5: 3, 6: 33, 8: 9, 9: 1; the scan is not exhaustive). For all of them
S_p = B chi(p) p (mod p^2) holds, but the congruence fails modulo p^3 at almost every prime, so the mod p^4 law of the
manuscript does not hold in this normalization. In one case (u for (12,4,32), x0 = 1/64) the p^2 term is
-B chi(p) p^2 q_2(p), i.e. S_p = B chi(p) p 2^(1-p) (mod p^3); in the others it is not a simple Fermat-quotient factor.
By contrast the Domb series sum (5k+1) D_k/64^k = 8/(sqrt3 pi) (level 6, Domb normalization) satisfies the mod p^4 law
with chi_-3 and c = -3 at all 21 primes 7 <= p < 90.
