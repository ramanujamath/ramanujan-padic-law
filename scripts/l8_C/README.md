# Congruence (C) of rem:p3L8: level-4 finite colored MZVs

Run every script from this directory (`cd scripts/l8_C`). Needs Python 3 and sympy.

- `cert_A4.py [outfile]`: exact certificate for the formula for A4 (rem:p3L8 (11)). For p ≡ 1 and p ≡ 3 mod 4 it writes A4 − (29/24 B − χ E q + q³/6 − 8Λ) as a Q(i)-combination of 58 proved relations and verifies the identity in exact arithmetic. Output: `data/anomalous/outside/l8_C_A4_certificate.txt`.
- `run_checks.py`: checks every relation family mod p in F_p[i] at primes of both classes, and prints the dimension count of (12): with all families the 100 weight-3 level-4 values still span a 7-dimensional quotient, and (C) is not implied.
- `minimal.py`: removing any one of linear shuffle, the Fermat-quotient relation, the half-range relations, MT11 (9), or the orbit relation P(x) ≡ £3(x)+B+T12(1−x) breaks the A4 certificate.
- `numrel.py`: lattice search for Gaussian-integer relations among values (used to see that the 7-dimensional quotient has true dimension 4).

Modules: `fcmzv.py` (words, stuffle, shuffle, reversal, linear shuffle, values mod p), `core.py` (relation spaces mod a large prime), `exact.py` (the same over Q(i)), `orbit.py`, `orbit2.py` (orbit and MT11 (9)), `gu.py` (inner colour −1, the function U), `two.py` (Φ(x,y) for y ∈ {−1, ±i} and MT11 (8), integrated), `final2.py` (MT11 (10), d = 3), `final4.py` (all families together), `lll.py` (small exact LLL).

Second round (p-adic and two-variable routes, rem:p3L8 (12)):
- `quarter_inputs.py` (with `pfit.py`): fits H_{(p-1)/2}, H_{⌊p/4⌋} mod p³ and H^{(2)} mod p² in q_p(2), B_{p-3}, B_{2p-4}, E_{p-3}, E_{2p-4} (Lehmer, Z.-H. Sun).
- `padic.py`, `padic_check.py`, `padic_solve.py`: the mod p³ system (p of weight −1); `padic_check.py` checks every relation at p = 11, 13, 17, 19; `padic_solve.py` shows the level-4 quotient does not drop and (C) is not implied.
- `w2orbit.py`, `w2test.py`: the weight-2 missing relation follows from the two-variable congruences with MT11 (6) or (8), and not without them.
- `phi12_search.py` (with `phi.py`, `phi12.py`, `phi12b.py`, `fp.py`): no closed form for Σ x^k y^j/(k j²), y ∈ {−1, ±i}, among 55 candidate functions.
