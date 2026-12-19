# The Leg32/Leg54 good-side sum: literature survey and round-25 attempts

Compiled 2026-12-19. Context: Conjecture A (the p^2 law) for the eleven Leg32/Leg54 series rests, by
prop:legtransport and cor:rholeg, on one mod-p evaluation on the hypergeometric side:

    Theta_p = sum_{k <= (p-1)/2} (alpha + beta k) g_k w0^k C_k,   C_k = sum_{j <= k} c_j,

with c_j = f_j/(j^3 g_j) an inverse-binomial term (Apery zeta(2) type). In classical form
(scripts/leg_goodside_classical.py, all twelve series, 446/446 checks from the definition, p < 200):

    Sigma_p = sum_{k<=(p-1)/2} (a0 + b0 k) g_k w0^k sum_{j=1}^k e_j  ==  kappa * eps_p ((1-lam z)/p) chi(p) r_p   (mod p),
    e_j = 16^j/(j^2 C(2j,j)^2) (Leg32),   e_j = 27^j j!^3/(j^2 (3j)!) (Leg54),

for example
* z = 1/576:  sum_k (6k+1) C(2k,k)^3 (-512)^{-k} sum_{j<=k} 16^j/(j^2 C(2j,j)^2) == 6 (2/p) q_p(3);
* z = 1/8748: sum_k (9k+1) C(2k,k)C(3k,k)C(2k,k) (-8640)^{-k} sum_{j<=k} 27^j j!^3/(j^2 (3j)!) == (5/p)(18/5)(q_p(2)+2q_p(3));
* z = -1/192: sum_k (6k+1) C(2k,k)^3 256^{-k} sum_{j<=k} 16^j/(j^2 C(2j,j)^2) == 12 b_3(p), with b_3 the sqrt3-part of the
  p-adic log of 2+sqrt3 (eps^{p^2-1} = 1 + p(a + b sqrt3)).
The full list (constants kappa, characters, S-unit terms) is in data/anomalous/outside/leg_goodside_classical.txt.

## What is in the literature

| Source | What it proves | Applies to Theta_p? |
|---|---|---|
| Mortenson, *A supercongruence conjecture of Rodriguez-Villegas* (JNT 2003); *Supercongruences for truncated n+1Fn* (Proc. AMS 2005) | sum_{k<p} truncated 2F1/3F2 at z = 1, mod p^2, via Gaussian hypergeometric functions / Greene | plain truncations only, no weights |
| Kilbourn (Acta Arith. 2006), Long–Ramakrishna (Proc. AMS 2016) | mod p^3 for 4F3(1) and 3F2(1) truncations; p-adic Gamma perturbation a -> a + pt | technique (Gamma_p perturbation) gives harmonic-weighted sums, not inverse-binomial partial sums |
| Z.-W. Sun, many papers and conjecture lists (e.g. *Super congruences and Euler numbers*, Sci. China 2011; *Series with summands involving harmonic numbers*, arXiv:2210.07238) | Ramanujan-type truncations weighted by H_k, H_2k^(2) - (5/16)H_k^(2), H^(3) etc., mod p to p^3 (many conjectural) | weights are harmonic numbers; no inner sums of 16^j/(j^2 C(2j,j)^2) or 27^j/(j^2 C(2j,j)C(3j,j)) (checked in 2210.07238) |
| Sun–Tauraso (Adv. Appl. Math. 2010; IJNT 2011), Tauraso (JNT 2010), Mattarei–Tauraso (JNT 2013) | sum_{k<p} C(2k,k) x^k/k, sum 1/(k C(2k,k)) etc. mod p, p^2: Lucas quotients, Fermat quotients, finite polylogarithms | single sums only; they show the right-hand sides above (Fermat/Lucas quotients, sqrt m-unit logs) are of standard type, but give no reduction of the double sum |
| arXiv:2201.03418 (proof of two of Sun's conjectures on sum H_k^(2) C(2k,k)^2/(k 16^k)) | telescoping identities for sum C(x,k)C(-1-x,k)H_k^(2), then p-adic expansion | needs an identity in the parameter x; our weight is not harmonic (see test (H) below) |
| Osburn–Schneider (Math. Comp. 2009), Sigma-package method | double sums of binomial products with harmonic numbers, via identities valid for all n, specialised at n = (p-1)/2 | would need an identity at the special CM argument valid for all n; none exists even for the plain truncation (sum_k (6k+1)C(n,k)^2C(n+k,k)4^{-k} is not closed form) |
| Zudilin (JNT 2009), Guillera (WZ proofs 2002-2010), Au (*Wilf–Zeilberger seeds*, 2022+) | WZ pairs give Ramanujan-type supercongruences mod p^3 | WZ pairs exist for the good sides of the three Leg32 series ((6k+1)/256^k, (6k+1)(-1)^k/512^k, (42k+5)/4096^k) and for level-3 arguments 1/2, -9/16, 2/27; none known for -1/80, -1/1024, -1/3024, -1/250000, -1/16, 4/125 (arXiv:2001.08104, 2310.05112). A WZ pair turns tails into sums over a second index, but the weighted sum stays a double sum |
| Guo–Zudilin, *A q-microscope for supercongruences* (Adv. Math. 2019); Guo–Zudilin, *The method of creative microscoping* (arXiv:1912.06829) | q-analogues of Ramanujan-type series and their truncations mod Phi_n(q)^3 | q-analogues exist for some good sides (e.g. (6k+1)/4^k with (1/2)_k^3); our sum is the p^2 coefficient of the C-side truncation S_p, for which no q-analogue is known, and the inverse-binomial weight has no q-version compatible with the q-WZ structure |
| Beukers–Vlasenko, *Dwork crystals I-III* (IMRN 2021; arXiv:2105.14841) | Dwork congruences and supercongruences for truncations via the Cartier operator and excellent Frobenius lifts | gives the good-side truncation T_p (no anomaly) and the framework for (rho); does not treat inhomogeneous (mixed) solutions such as Y |
| Kedlaya (Monsky–Washnitzer), Kedlaya–Tuitman pole bounds | Frobenius matrices computable from finitely many coefficients | already used for (rho) (cor:rholeg); the evaluation needs the extension class, not the pure Frobenius matrix |
| Chan–Liaw–Tan (J. LMS 2001), Chan–Cooper and Cooper's book (*Ramanujan's Theta Functions*, 2017) | level-3 Ramanujan series at -1/80 etc., modular proofs | identify the good sides; no truncation results |

Conclusion: we found no published evaluation, conjecture or method that covers truncated Ramanujan-type sums weighted
by partial sums of inverse central-binomial (Apery zeta(2)-type) terms. The closest family is Sun's harmonic-weighted
sums, and the test below shows that our weights do not reduce to those.

## What was tried in round 25 (scripts/leg_goodside_strategies.py, data/anomalous/outside/leg_goodside_strategies.log)

**New exact facts (proved, scripts/leg_goodside_classical.py part (b)).**
1. Hadamard factorization: Y_k = -(2/lam) C(2k,k) K_k, where K_k = h_k sum_{j<=k} r^j/(j^2 h_j) (r = lam/4,
   h_j = C(2j,j)^2 or (3j)!/j!^3) solves the second-order inhomogeneous equation
   (theta^2 - r u (theta+a)(theta+1-a)) K = r u/(1 - r u), a = 1/2 (Legendre) or 1/3 (cubic). Equivalently
   e_j = r^j/(j^2 h_j) = B(j,1/2)^2, resp. B(j,1/3)B(j,2/3) (Beta integrals).
2. Mod p Apery form: for k, j <= N, with N = (p-1)/2 (Leg32) or floor(p/3) (Leg54) and n = (p-1)/2,
   g_k == C(n,k)C(N,k)C(N+k,k) lam^k and e_j == (-1)^j/(j^2 C(N,j)C(N+j,j)). So for Leg32
   Theta_p == (2/lam)(alpha+beta theta_y) sum_k C(n,k)^2C(n+k,k) y^k d_{n,k} at y = 64 w0, with d_{n,k} exactly
   Apery's inner sums sum_{m<=k}(-1)^{m-1}/(m^2 C(n,m)C(n+m,m)); for Leg54 the same holds for k <= N and the range
   N < k <= n is the same recurrence restarted at N+1.

**Strategy 1 (reduce to quantities the main paper controls).** The main paper's Frobenius matrix gives the
truncations weighted by the Frobenius-log columns (d/dv and d^2/dv^2 of the Gamma-quotient deformation g_k(v)).
Test (F): Theta_p is not a small rational combination of T1, T2 and q_l * sum g_k w0^k, q_l * sum k g_k w0^k
(l = 2,3,5,7, three character twists) on ~140 primes (LLL height ~1e61). Test (H): nor of harmonic-weighted
truncations (H_k, H_2k, H^(2), products). Test: C_k mod p is not a fixed combination of harmonic vectors.
So the weight C_k is genuinely new information beyond the first row of the hypergeometric Frobenius matrix.

**Strategy 2 (closed forms: Clausen, Hadamard, Apery index, WZ-type tails).** Over Q, Y(w(t)) is not an
algebraic-coefficient combination of K(t)^2, K thK, (thK)^2, 1 times {1, log(1-2t), log(1-t)} (Clausen variable);
the second-order K is not R(u) x {F, thF, 1} x {1, L, L^2}; at y = 1/4, -1/8, 1/64 there is no Apery-type
companion recurrence in the index N; the partial sums tau_j of the Ramanujan series are not hypergeometric mod p
(ratio of degree <= 8). So none of the routes that turn the double sum into a single sum is available.

**Complex analogue (inconclusive).** The infinite sum V = sum_k (alpha+beta k) Y_k w0^k converges; PSLQ of V/R
(R = sum (alpha+beta k) g_k w0^k = c/pi) against 1, logs of the relevant primes and units, pi sqrt d and
L(chi_d,2)/pi found no relation at 70 digits for z = 1/576, -1/192, 1/8748. V is probably a weight-two mixed
period (dilogarithm type), so this basis was too small.

## What a proof would need
The right-hand sides are p-adic logarithms of S-units of Q(sqrt(1-lam z)), the field of the Clausen point
t0 = (1 - sqrt(1-lam w0))/2. This points to a mixed-motive (extension) proof: Y is a solution of an inhomogeneous
symmetric-square equation, so it is a period of an extension of the motive of the good family by a Kummer-type
rank-one motive; the truncation of Y should be the new entry of a 4x4 Frobenius matrix (an extended (rho)), and
at the CM point that entry should be a Coleman integral of a logarithmic form, i.e. log_p of an S-unit. The two
missing pieces are (i) the extended (rho) (truncation vs Frobenius for the inhomogeneous solution) and (ii) the
identification of the extension class at w0 with an explicit unit. Neither is in the literature we found.

## Round 26 (2026-12-19): the three untried routes
**WZ (done for one series, thm:leg192).** For z = -1/192 the Zudilin-type WZ pair
F = (6n-2k+1)H, G = 16n^2 H/(2n+2k-1), H = (1/2)_n(1/2)_{n+k}(1/2)_{n-k}/(4^n n!^2 (n-k)! (1/2)_k)
(found by our solver from the shape in Zudilin, JNT 2009) gives the exact finite identity P_{m-1} = sum_{k<=m} G(m,k)
for the partial sums. The certificate carries (1/2)_j/j!^2, which cancels the inverse binomial e_j; modulo p the
double sum becomes 8[y^n](1-y/4)^n log(1-y)/(2-y), then 4 sum_{m<=(p-1)/2}((-1)^m-3^m)/m, then 12 b_3(p).
For the other five series with a known WZ evaluation (Leg32 at 1/576, -1/4032; Leg54 at -1/108, 1/300, -1/1350) we
did not find a WZ pair of terminating shape (kernel with 1/(n-k)!): Guillera's pairs (arXiv:1104.0396) shift a
parameter a and give infinite k-sums; the pairs listed by Zudilin (arXiv:0805.2788) for (-1)^n(6n+1)/8^n and
(42n+5)/64^n are damaged in the available text, and the reconstructions we tested are not WZ; a solver search over
kernels (1/2)_n(a)_{n+sk}(b)_{n+tk}/((1)_n(1)_{n+uk}(1)_{n+vk}) with k-only Pochhammer factors, 36 values of y,
certificates of degree <= 2 over 1 or 2n+2k-1, found none in about an hour. The six Leg54 series at
-1/16, 4/125, -1/80, -1/1024, -1/3024, -1/250000 have no known WZ evaluation at all.
**q-analogue.** Guo–Zudilin have a q-analogue of exactly the WZ pair used for -1/192, so thm:leg192 should have a
q-version; but that adds nothing for the other ten series, whose good sides have no known q-WZ pair, and the C-side
truncation S_p has no known q-analogue.
**Extended (rho) + Coleman.** For the Leg families x = -w/(1-lam w) has its only pole at w = 1/lam, the point
t = 1/2 of the Clausen parameter, a CM point (Legendre lambda = 1/2, j = 1728, for Leg32; the cubic parameter 1/2, j = 54000 = j(sqrt-3), for Leg54). So g = 2xh is a meromorphic
weight-four form with a pole at a CM point, as in the paper's (G1_z) machinery for the other five families
(sec:families, which proves T_s == -p^{-1} log_p W for 30 series). Carrying that machinery over (Propositions
Cholds, Bsupport, Bl511 and lem:lamexact for Leg32/Leg54) is the natural way to prove the remaining ten series; we
did not do it in this round. thm:leg192 gives a test case: W = 2+sqrt3 for z = -1/192.

## Round 27 (2026-12-19): the Coleman chain for Leg32 and Leg54

The families-section argument carries over (journal `sec/digits.tex`, Lemma `lem:leggeom`, Theorem `thm:legchain`,
Proposition `prop:Bleg`, Corollary `cor:legremain`, Remark `rem:legremain`).

- Curves: Leg32 on X_0(4) with t = lambda(2 tau), Leg54 on X_0(3) with the cubic t (elliptic point at t = infinity).
  x = -t(1-t)/(K(1-2t)^2), single double pole at t = 1/2 (tau_u = i/2, D = -16; i/sqrt3, D = -12), fibres = orbits of the
  Fricke involution t -> 1-t. s = 1 - lam x = (1-2t)^{-2} is rational, r_u = -lam. S_4 = 0 on both curves, so no sign
  projector and no cusp-form part.
- Checked: theta_q x = x F (1 - lam x) to q^700; two-term congruence of g = 2 F theta_q x, 1050 checks, no failure
  (`scripts/leg_asd_check.py`).
- Local terms at the good primes dividing den(z) (`scripts/leg_g1z_local.py`; Leg54 at 2 on X_0(9) with
  1 - t = ((1-y)/(1+2y))^3, `scripts/leg54_g1z_at2.py`): all eleven rational values equal the fitted exponents
  (1/576: c_3 = -1/2; 1/300: 6, -12; -1/1350: 3, 3/2; 1/8748: c_2 = -2/5; 1/326700: 30/7, 12/7, -24/7); zero at every
  prime ramified in F (the -1/192 check: c_3 = 0).
- Twisted series: the prime exponents of W_z are |e_l| = 2|c_l sqrt m|, and with these generators the unit exponent is
  fitted by lattice reduction (`scripts/leg_twisted_fits.py`): y = 1 (-1/192), -1/8 (-1/4032), 3 (-1/108),
  -24 (1/1836), 84/25 (-1/3267), 12 (1/110700), -24 (1/27000108); 115-117 primes each, all pass.
- What remains: (a) the local term at the level prime (2 for Leg32, 3 for Leg54) for the five rational series; it is a
  p-independent rational number, so a height bound from the semistable model at the level prime would finish them;
  (b) the unit exponent of the seven real-quadratic series (Selmer line, as for the five quadratic (10,3,9) series);
  (c) primes inert in K_z.
- Dead end noted: pushing E_z to X(1) by a trace and computing at the level prime on a curve with good reduction does
  not work, because the trace brings in the Tate classes at the other preimages of j(tau_z), so it is a different
  extension.

## Round 28 (2026-12-19): the level prime
The level-prime local terms (2 for Leg32, 3 for Leg54) are computed by the families-section method (Picard-Lefschetz with finite monodromy on the Legendre and Hesse covers), not by an explicit semistable model of X_0(4) at 2 or X_0(3) at 3. Values: 0 for all series except 1/8748, where c_3 = -4/5, matching the fits. See prop:Blegl0 in the journal and notes/COORDINATION.md round 28.
