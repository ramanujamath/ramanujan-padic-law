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

## Round 3: finite depth reduction (rem:p3L8 (13))
- `sys3.py`, `run3.py`: the integrated two-variable congruence of (12) and reversal on the closed orbit of 40 colour pairs (11 colours); all 100 relations check numerically, no new level-4 relation.
- `sunits.py`, `fsearch.py`, `fs3.py`, `fs4.py`, `fs6.py`, `fs7.py`: search over F_p (p ~ 1000) for congruences among finite trilogarithms of the 36 S-units of {0,1,inf,-1,x}, their L1*L2 products and constants, with coefficients in x^p; rational reconstruction; pruning to the 22-term formula (D1) (`formula_min_Zxm1.pkl`).
- `fp2.py`, `fp2check2.py`: check (D1) and (D2) at every point of F_{p^2}, p = 43, 47, 59 (x^p = Frobenius).
- `ker.py`, `ker2.py` (argument 4): the 394 congruences among those functions (`kernel_full_4.pkl`); relation 138 is (D2).
- `run4.py`, `run6.py`, `ker_min.py`, `final_inputs.py`: span tests modulo a large prime.
- `cert_C2.py`: exact Q(i) certificate, both classes mod 4: (C) from (D1), (D2) at x = i and proved relations (94 used). `write_cert.py` writes `data/anomalous/outside/l8_C_depth_reduction.txt`.
- `dist.py`, `dist_test.py`: finite distribution relations x -> x^2 with x^p twist; nothing new.
Run from this directory; needs python-flint for lattice reduction and rank computations.

## Round 4: proof of (D1), (D2) and of (C) (rem:p3L8 (13))
- `pf/psym.py`: formal calculus in F_p(x) (D = x d/dx, X = x^p, lambda-normal form of L_1, known constants).
- `pf/prove_all.py`: for (D1) and for relations 50, 55 of `kernel_reg_4.pkl` ((D2) is relation 50): DF = G1 + G2/(x-1) + G3/(x+1), DG_j = 0 formally, pole/degree/boundary checks, Cartier step, top-level boundary values. Prints RESULT.
- `ker_reg.py`: the 144 congruences among arguments regular at x = 0 and 1.
- `cert_C3.py`: exact Q(i) certificate, both classes: (C) from (D1), (D2) at x = i and proved relations.
