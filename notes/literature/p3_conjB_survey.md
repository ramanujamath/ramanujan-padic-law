# Literature survey: the p^3 term and Conjecture B (2026-12-19, agent-M round 16)

Goal: identify the proved finite formula for the p^3 coefficient of S_p (draft: Prop. passage, Prop. crossp4,
Prop. L1v4, Thm rhoall, Cor rhoall(2)) with the right side of Conjecture B:
  c L(3-p,chi) + Q(Fermat quotients, logs of S-units) + sum d_x Li_{2,p}(x) + sum (d_a Re + d'_a Im) Li_{2,p}(a)  (mod p),
where Li_{2,p}(x) = sum_{j<p} x^j/j^2 is the FINITE dilogarithm (draft, line ~99).
So the match is an identity in F_p (or F_{p^2}) between finite sums.

## 1. Finite and p-adic polylogarithms (the bridge)
- Besser, "Finite and p-adic polylogarithms", Compositio Math. 130 (2002), arXiv:math/0006051 (answering Elbaz-Vincent-Gangl and Kontsevich).
  Prop. 2.1: for z in W with |z| = |z-1| = 1, Coleman's modified polylog Li_n^{(p)}(z) = Li_n(z) - p^{-n} Li_n(z^p)
  is in W and reduces mod p to (1 - z^p)^{-1} li_n(z), li_n(z) = sum_{k<p} z^k/k^n.
  So the finite dilogarithms of Conjecture B are reductions of Coleman p-adic dilogarithms of S-units.
  Thm 1.1: derivatives of the Bloch-Wigner-type combinations F_n reduce to li_{n-1}; functional equations transfer.
- Mattarei, Tauraso, "Congruences for central binomial sums and finite polylogarithms", arXiv:1012.1308;
  "From generating series to polynomial congruences", arXiv:1703.02322.
  Method: polynomial identities in characteristic 0 for partial sums (Lucas/Dickson sequences), specialised at n = p,
  give truncated binomial sums mod p^2, p^3 in terms of li_d(alpha), alpha + 1/alpha = 2 - t, Fermat/Lucas quotients
  and Bernoulli numbers. This is the only systematic route found from truncated sums to finite polylogarithms;
  it is worked out for C(2k,k)-weighted single sums, not for Apery-like sequences.

## 2. p-adic hypergeometric functions and regulators
- Asakura, "New p-adic hypergeometric functions and syntomic regulators", arXiv:1811.03770.
  Defines functions of logarithmic type F^{(sigma)}_a(t) = G_a(t)/F_a(t), G_a = sum psi_p(a_i) + ... + int (F_a(t) - F_a'(t^sigma)) dt/t,
  proves Dwork-type congruences F^{(sigma)}_a == [G_a]_{<p^n}/[F_a]_{<p^n} mod p^n (ratios of truncations), and shows their
  special values are syntomic regulators of K_2 of hypergeometric/Fermat curves. This is the first-order (log) level;
  in our setting it explains the Fermat-quotient and log_p(S-unit) terms, not the dilogarithms.
- "On the syntomic regulator of the Hesse cubic curves and p-adic hypergeometric functions", arXiv:2609.10340: same level (K_2).
- Kedlaya, Tuitman, "Effective convergence bounds for Frobenius structures on connections", arXiv:1111.0136
  (used in Thm rhoall): pole bounds of Frobenius matrices mod p^m. Gives finiteness of the p^3 formula, not its value.
- Coleman, de Shalit, Besser (p-adic iterated / Coleman integration, syntomic regulators): the conceptual home of the
  dilogarithm terms. For a weight-4 CM form, the p-adic value of a double Eichler integral at a CM point should be a
  p-adic regulator (p-adic Beilinson, Perrin-Riou) and, by a p-adic Zagier-type identity, a combination of Coleman Li_2
  of S-units. We found no proof of such an evaluation, even for a single CM point.

## 3. Supercongruences for Apery-like and Ramanujan-Sato sums
- Liu, "Supercongruences involving Apery-like numbers and Bernoulli numbers", arXiv:2403.19503: Lucas-type
  u_{np} == u_n + p^3 B_{p-3}(...) mod p^4 (Domb-type) and mod p^3 with B_{p-2}(1/3) for C*_n = (10,3,9). Same B_{p-3}
  mechanism as our Prop L1v4; no truncated Ramanujan sums.
- Babei, Roy, Swisher, Tobin, Tu, "Supercongruences arising from Ramanujan-Sato series", arXiv:2408.08844:
  truncations mod p^2 via CM elliptic families and Katz's Frobenius lifting; mod p^3 only conjectured; L-values only
  conjecturally (weight-4 forms).
- Gomez Blanco, "Integral Frobenius structures and supercongruences for seven sporadic Apery-like sequences" (Zenodo 2026):
  Frobenius structure in the summation variable; Lucas-type congruences mod p^3 (p^4 for Franel); no Ramanujan sums.
- Zheng, "A two-step supercongruence for an Apery-like sequence", arXiv:2609.23355: p-adic Gamma / Gross-Koblitz.
- Gorodetsky, "New representations for all sporadic Apery-like sequences", arXiv:2102.11839: binomial representations
  (relevant to the interpolations used for (L1_v)).
- Long, Ramakrishna; Beukers; Beukers-Vlasenko (Dwork crystals I-III): hypergeometric supercongruences and Frobenius
  first rows mod p^2 (p^3 with excellent lifts). None reaches a p^4 term with dilogarithms.

## 4. What this means for the match
1. The p^3 coefficient of S_p mod p is, by the proved formula, B_{p-3} (for (10,3,9) also K_0, K_1, K_2) plus truncated
   sums at z of the coefficients v_k, s_k and of the second logarithmic solution F_2[k], k < p, weighted by (A+Bk), q_p.
2. Conjecture B asks for this to equal L-value + quadratic form in logs + finite dilogs of S-units, mod p.
3. A proof needs either (a) Mattarei-Tauraso type polynomial identities for the Apery-like truncations at the CM point z
   (turning F_2-truncations into li_2 of S-units), or (b) a syntomic interpretation of the F_2-truncation at z
   (Asakura-type ratio of truncations at second order) plus a p-adic Zagier/Beilinson evaluation at the CM point.
   Neither exists in the literature we found. (a) is the more concrete: for the hypergeometric good families the
   truncations are Legendre-type polynomials mod p, and the Lucas/Dickson mechanism might extend.

## 5. First attack (special series)
L8 at 1/64 (p^3 term -6 L(3-p,chi) + q_2^2/2) and L9 at -1/54 ((33/8) L - q_2^2/2) have no dilogarithms.
Test: are the truncations T_j = sum_{k<p}(A+Bk)k^e F_j[k] z^k (j = 1, 2; e = 0, 1) individually of Conjecture-B shape?
No (scripts/p3_pieces_fit.py, data/anomalous/outside/p3_pieces_fit.txt): no low-height fit, 0 held-out primes,
also with B_{p-3} and finite dilogs allowed. The law comes only from the combination in Prop. passage, so a proof must
handle the whole combination (consistent with the earlier finding that the truncation defect is not small termwise).

## 6. Round 17: splitting through the good side
S_p/A == T_p/alpha + Delta_p/A (T_p good-side truncation at w_0, Delta_p truncation defect).
- Leg32, Leg54 (11 series): good family hypergeometric, T_p is a main-paper series, so T_p's p^4 law is the main
  paper's Thm 1.1. Conjecture B for them <=> a law for Delta_p alone. Exact Moebius transform (checked):
  Leg54: v_n = sum_k (-1)^k 108^{n-k} binom(n-1/2, n-k) g_k, g_k = C(2k,k)(3k)!/k!^3;
  Leg32: same with 64 and g_k = C(2k,k)^3.
  So S_p = sum_{k<p} (-1)^k g_k E_p(k), E_p(k) = sum_{n=k}^{p-1} (A+Bn) 108^{n-k} binom(n-1/2,n-k) z^n, and Delta_p is
  a double finite sum of truncated binomial series -> Mattarei-Tauraso-type route to finite dilogs. Simplest case:
  Leg54 at 1/8748 (one dilog). Not carried out.
- L8 1/64, L9 -1/54: good families (12,4,16,0), (9,3,-27,0) not hypergeometric; good-side p^4 law would need the
  main paper's Eisenstein-class (KLZ) argument on their modular curves.

## 7. Round 18: Leg54 at 1/8748
w0 = -1/8640, alpha = 18, beta = 162, 1-108z = 80/81. S_p - (A/alpha)T_p: v_p = 2 at 204, v_p = 1 at 217 of 422 primes
23 <= p < 3000 (the characters of the two truncations agree / differ). Proof plan (draft rem:rhoall(3)):
(i) FrobC in the Moebius case (gauge (1-108x)^{-1/2}, transport to the lift): Fermat quotients of 2,3,5;
(ii) main paper first row mod p^4 + weighted truncation for the good side: the L-value;
(iii) truncation defect of (1-108x)^{-1/2} G(-x/(1-108x)): zero mod p, harmonic-weighted truncated binomial series
at y = 108z to order p^3 (finite dilogs). Step (iii) not done.
L8/L9: KLZ Eisenstein classes exist at all levels; the missing input is an explicit first row mod p^4 for the
third-order good families.

## 8. Round 19: Leg54 at 1/8748, the defect with the character

- Splitting with the Legendre factor: d_p = S_p - (5/p)(A/alpha) T_p, (5/p) = ((1-108z)/p). v_p(d_p) >= 2 at all 231 primes 20 < p <= 1500 (229 exactly 2, 2 exactly 3).
- p^2 law: d_p/p^2 = chi_{-3}(p)(-(2/5) q_p(2) - (4/5) q_p(3)) mod p; fit on 60 primes, 171/171 held out. Matches step (i): Fermat quotients only.
- p^3 term: no fit with L(3-p,chi_{-3}), q-products over {2,3,5}, Li_{2,p} at {2,3,5}-units or at 1/81, 80/81, 1/9, 8/9, 1/3, 1/2, 1/4, with chi_{-3} and (5/p) twists. Next bases to try: {2,3,5,17}-units (17 = A) and the multiplier's quadratic irrationalities.
- L8/L9 good families mod p^4: not attempted this round (needs K-T reduction and deformed Lucas values for third-order sequences; see rem:rhoall(3)).
- Script and data: scripts/leg54_8748_delta_law.py, data/anomalous/outside/leg54_8748_delta_law.txt.

## 9. Round 20: the defect modulo p^4, and the p^2 proof status

- Good side: T_p == 18 chi_{-15}(p) p + (18/4) p^3 L(3-p,chi_{-15}) mod p^4 (231/231). The round-19 p^3 fits failed because L(3-p,chi_{-15}) was missing.
- Defect: d_p == chi p^2 X + p^3[-(147/5)L(3-p,chi_{-3}) - (5/p)(17/4)L(3-p,chi_{-15}) + chi((2/5)Li2_p(-2) + (8/5)q2q3 + (2/5)q3^2)] mod p^4, chi = chi_{-3}(p), 231/231 for 20 < p <= 1500. This is S_p's fitted law (fit_p3dilog.json) minus (5/p)(17/18) times the good-side law.
- p^2 proof: the p^2 coefficient of d_p equals that of S_p (T_p mod p^3 is the main paper), so it is Conjecture A for this series, unproved for the Legendre families. cor:p2term would give a finite sum once (rho) is known for Leg54; (rho) holds numerically (degrees < 10p at p = 5, 7, 11; pole order at x = 1/108 at most (m-1)p-2 at p = 5..13). Identifying that finite sum with X is the remaining gap.
- Script and data: scripts/leg54_8748_defect_p4.py, data/anomalous/outside/leg54_8748_defect_p4.txt.

## 10. Round 21: the Legendre anomaly moved to the good side

- Gauge identity (proved, sympy): D_C[(1-lam x)^{-1/2} Y(w)] = (1-lam x)^{-1/2} (D_g Y)(w), for Leg54 (lam = 108) and Leg32 (lam = 64).
- So the inhomogeneous solution s of obs:closed is s = (1-lam x)^{-1/2} Y(w), with Y_k = g_k sum_{j<=k} c_j, c_j = -27^j j!^3/(54 j^2 (3j)!) (Leg54) or -16^j/(32 j^2 C(2j,j)^2) (Leg32).
- Mod p the anomaly sum transports exactly: sum_{n<p}(A+Bn)s_n z^n == ((1-lam z)/p) sum_{k<=(p-1)/2}(alpha+beta k) Y_k w0^k (prop:legtransport, proved).
- With cor:p2term (needs (rho) for Leg32/Leg54, numerical so far), Conjecture A for the 12 Leg series is a mod-p evaluation on the hypergeometric side. Checked against S_p for all 12 series, 836/836 (23 <= p < 400).
- Not done: the mod-p evaluation itself, (rho) for Leg32/Leg54, and any proof of the p^3 law.
- Script and data: scripts/leg_anomaly_transport.py, data/anomalous/outside/leg_anomaly_transport.txt.

## 11. Conjecture B task, fresh attempt (, 2026-12-19): literature added, L8 at 1/64, hypergeometric pull-backs

Literature not in sections 1-3:
- Mao, Wen, "Proof of two supercongruences conjectured by Z.-W. Sun", arXiv:1910.00779: WZ proof of
  sum_{k<p}(6k+1)C(2k,k)^3/256^k == (-1)^{(p-1)/2} p - p^3 E_{p-3} (mod p^4) (and a (4k)!/k!^4 analogue).
  This is the only elementary (WZ) proof of a p^4 law with an L-value that we found; it needs a single hypergeometric summand.
- Sakugawa, Seki, "On functional equations of finite multiple polylogarithms", arXiv:1509.07653; Seki, "The p-adic duality
  for the finite star-multiple polylogarithms", arXiv:1605.06739: finite multiple polylogarithms and their boldface-p-adic
  (A-hat, all p^n at once) versions with functional equations. This is the right framework for the harmonic-weighted
  truncated binomial sums of step (iii) (Leg54) and for turning their values into Li_{2,p} of S-units.
- Nemoto, arXiv:2509.07895 (generalized Asakura functions of logarithmic type): special values are p-adic digamma values;
  regulators of K_2 of hypergeometric curves. Still first order (no dilogarithm level). Wang, arXiv:2001.08117: transformation
  formula for these functions. Neither reaches p^3.
- Bertolini, Darmon, Prasanna, "Generalized Heegner cycles and p-adic Rankin L-series", Duke 162 (2013): the proved instance of
  "Coleman integral at a CM point = p-adic L-value" (p-adic Abel-Jacobi of generalized Heegner cycles). Weight-k Coleman
  integration of cusp forms, giving p-adic L-values, not finite dilogarithms; Besser's comparison (section 1) would still be needed.
- Kedlaya-Tuitman, Long-Ramakrishna, Liu, Babei et al., Mattarei-Tauraso, Coleman/de Shalit/Besser: see sections 1-3; nothing new beyond them.

New results (draft of the journal paper: rem:p3L8 after rem:rhoall in manuscript/journal/sec/digits.tex):
1. PROVED (ODE identities, scripts/l8_l9_hypergeometric_pullback.py): Zagier (12,4,32) f(t) = 2F1(1/2,1/2;1;16t(1-4t)),
   i.e. u_n = sum_k C(2k,k)^2 C(k,n-k)(-4)^{n-k}; Zagier (9,3,27) f(t) = (1-3t)^{-1} 2F1(1/3,2/3;1;-27t^3/(1-3t)^3).
   With Clausen and F_C(x) = (1-ct^2) f(t)^2: F_C(x(t)) = (1-ct^2) R^2 H(y(t)), H = sum C(2k,k)^3 y^k, y = t(1-4t)(1-8t)^2 (L8),
   H = sum C(2k,k)^2 C(3k,k) y^k, y = s(1-27s), s = -t^3/(1-3t)^3 (L9). L8 good family: F_good(w(t)) = (1-4t)H(y(t)),
   w = t(1-8t)/(1-4t). So L8, L9 (and L8's good family) are pull-backs of hypergeometric families: the "explicit first row
   mod p^4" obstacle of rem:rhoall(3) can in principle be met by transport (not written out). The real obstacle: all 10 L8 and
   3 L9 CM points lie over points y of degree 4, outside Jha Thm 1.1 (rational points).
2. NUMERICAL: L8 at 1/64 is the only one of the 30 rational-W series with a "pure twist" law
   S_p == chi p 2^{1-p} - 6 p^3 L(3-p,chi_-4) (mod p^4), 530/530 primes 30<p<4000 (scripts/p3_pure_twist.py,
   data/anomalous/outside/p3_pure_twist.json). Archimedean: sum(6n+1)C(2n,n)u_n/64^n = 8/pi = 2 * (4/pi).
   With Mao-Wen: Conjecture B for L8 1/64 <=> S_p == 2^{1-p} T_p - 4p^3 L(3-p,chi_-4) (mod p^4), T_p the 256 series
   (75/75, p<400). y = 1/256 is not on the same t-line as x = 1/64 (x over y=1/256 has degree 4). No proof: the summand of S_p
   is a double sum and the inner sums are not hypergeometric (checked numerically: no closed form for
   sum_n (6n+1)C(2n,n)C(n,k)C(2n-2k,n-k)/64^n or sum_j C(k,j)(-1/16)^j (6k+6j+1) C(2k+2j,k+j)).
3. NEGATIVE: "twisted Rogers form" (Li2_p(x) + 1/2 lambda(x) lambda(1-x), no free quadratic form) and plain Li2_p after the
   Frobenius twist both fit 28-29 of 30 series: the dilogs of S-units span the q_l q_m by functional equations, so this test has
   no content (scripts/p3_rogers_form.py, data/anomalous/outside/p3_{rogers,plain}_form.json). Exceptions with S={2,3}:
   Leg32 1/576 (both), (10,3,9) -1/12 (Rogers).
4. Leg54 at 1/8748: exact single-sum form S_p = sum_{k<p} (-1/27)^k a_k sum_{n=k}^{p-1}(17+160n)C(2n,n)C(n,k)324^{-n},
   a_k = (3k)!/k!^3 (checked as rationals, p = 7, 11, 13); complete inner sums C(2k,k)320^{-k}(9/(4 sqrt5))(18+162k).
   Its p^3 law presupposes the open p^2 evaluation (cor:rholeg), so L8 at 1/64 is the simplest case, not Leg54 at 1/8748.
Still open: any proof of Conjecture B. Next concrete target: S_p - 2^{1-p} T_p mod p^4 for L8 at 1/64, i.e. a comparison of
truncations across the degree-2 correspondence between the level-8 and level-4 parametrizations at the CM point of disc -4.

## 12. L8 at 1/64: attempt on the one congruence (same day)
Target: S_p == 2^{1-p} T_p - 4 p^3 L(3-p,chi_-4) mod p^4 (T_p the 256 series, Mao-Wen). Not proved. Findings (rem:p3L8(5)):
- Common nome on the t-line (lambda/16 = t(1-4t)): x = 1/64 sits at tau = i sqrt(3/2) (Q(sqrt-6)), y = 1/256 at tau = i sqrt3
  (Q(sqrt-3)), 40 digits (scripts/l8_64_cm_points.py). Different CM fields: no modular correspondence links the two series,
  so 8/pi = 2*(4/pi) is a coincidence and the equivalence with Mao-Wen is a restatement, not a reduction. Rationality tests for
  y(c q_x^2) in x and x(c q_y^2) in y (c = +-1,4,16,64,1/4,1/16,1/64) all negative.
- Creative telescoping: S = sum_k A_k with terminating inner sum (Jacobi-type 2F1(-k,k+1/2;k+1;1/4)); no certificate
  E(K) = sum_j A0(K,j) P/Q + B0(K) sigma(K) with deg <= 3 and six linear denominators (scripts/l8_64_certificate_search.py).
- At t0: N(t0) = 2^-10, N(1-4t0) = 2^-2, N(1-32t0^2) = 2^6, 1-8t0 a unit: the algebraic factors are 2-units, which explains
  2^{1-p} and the absence of dilogarithms (S = {2}).
- What a proof needs: Jha's method at the degree-4 point y(t0) in Q(sqrt2, sqrt3) of the (1/2,1/2,1/2) line, with the
  hypergeometric Frobenius matrix mod p^4 transported to x. Sakugawa-Seki identities were not reached: the obstruction is the
  CM-point evaluation, not a finite-sum identity.

## 13. L8 at 1/64: the hypergeometric side at the quartic point (same day, rem:p3L8(6))
S(x) = alpha(t)H(y) + beta(t) theta H(y) on the t-line (exact). At t0 (x = 1/64, t0 in Q(sqrt2,sqrt3)):
sum (alpha+beta k) C(2k,k)^3 y0^k = 8/pi. Truncation T_p^(4) at split primes p == +-1 mod 24, every root t0 in Z_p:
T/alpha == chi_-4(p) p + (p^3/46) sum_D kappa_D(t0) L(3-p,chi_D), D in {-4,-8,-3,-24}, kappa_D cubic polynomials (see the
paper); no p^2 term at 171/171 (p < 1200); p^3 fit on 47 primes, 80/80 roots held out (1300 < p < 2000).
Non-split primes: p^2 term present (47/47, p < 300) -> needs the Frobenius-twisted statement.
So at split primes the anomaly of L8 at 1/64 is the x-vs-y truncation defect. Open: (a) the quartic good-side law
(Jha's Eisenstein argument over Q(sqrt2,sqrt3)), (b) its twisted form at other primes, (c) the defect mod p^4 via
prop:passage with the transported hypergeometric Frobenius matrix. Script scripts/l8_64_quartic_good_side.py.

## 14. L8 at 1/64, step (c) (same day, rem:p3L8(7))
- Order p^2 of the x-vs-y defect is covered at primes split in the CM field (Hyp. (T) via cor:p2term, thm:G3fam, cor:G1zL8L9), since T^(4)/alpha has no p^2 term.
- Second solution in closed form (Casoratian): s_k = v_k sum_{j<=k} W_j/(v_j v_{j-1}), W_1 = 1, W_j = 128 (j-1)(2j-3)(2j-1)/j^3 W_{j-1}.
- Lift-change test: D_p/p^2 (root-independent, = -chi q2) is not a degree<=5 polynomial in t0 times (t1-t0^p)/p or
  (y(t1)-y0^p)/p (0/64, 0/68). The prefactor logs (1-32t^2, alpha, beta) must enter, to second order: this is prop:passage with
  the transported hypergeometric Frobenius matrix mod p^4. Not done. Step (a) not attempted beyond the numerical law.

## 15. L8 crossing constants mod p^4 (same day, rem:p3L8(8))
rho_{mp}(pv) mod (p^4,v^3), m <= 3, numerically at 25 primes 11 <= p < 110: = sum_j (2t_{1/2} - t_0)(m,j) + (u_p-u_1)(m+v)^2 rho_{m-1}(v)
+ p^3[-(5/6)B N_m + (40/3)B Th^(1/2)_m - (20/3)B Th^(0)_m + K_p Psi_m], one unidentified constant K_p (9/9 coefficients).
Mod p^3 this is the (L1_v) shape for L8, checked in all three v-coefficients. K_p not a small combination of B, q2, K0 and
simple binomial-harmonic sums; it comes from the r != 0 terms (order p^2). Given K_p: L8 joins 6A/(10,3,9)/L5 (explicit p^3 finite
expression). Identification with Conj B still = step (a). Script scripts/l8_deformed_lucas_p4.py.

## 16. K_p identified (numerically), rem:p3L8(9)
- m = 1, v^1 coefficient: K_p == -3B - p^-3 sum_{r=1}^{p-1} C(p,r)C(2r,r)C(2p-2r,p-r)(p(H_p - 3H_r + 2H_{2r}) - 2) (mod p)
  (a rearrangement of K_p's definition; 74/74 primes < 400).
- In standard constants: K_p == -(15/2)B - (5/2) sum_{r<=(p-1)/2} C(2r,r)^2 16^-r H_r/r^2 - 5 ((u_p-u_1)/p^2) q_p(2) (mod p),
  LLL on 16 primes among 10 candidates (subsets <= 3), holds at all 74 primes 11 <= p < 400. Not proved.
- (8) for m = 2, 3 with this K_p: 74/74 primes, 9/9 coefficients. Proof route: digit form -> half-range sums -> finite list of
  congruences (not written). With both, L8's p^3 term is an explicit finite expression (like 6A, (10,3,9), L5).
- CM-point evaluation (match with Conjecture B) not started.

## 17. K_p reduced to one congruence (2026-12-19, round 7)

- Proved: c_r = c_{p-r}; c_r/p^2 ≡ 2(-1)^r/r^2 (mod p) for r ≤ h = (p-1)/2; hence
  K_p ≡ -3B - 2(4A4 - 6A3 + 2A2) and (u_p - u_1)/p^2 ≡ 4A1 (mod p), with
  A1..A4 the half-range alternating sums of 1/r^2, 1/r^3, H_r/r^2, H_{2r}/r^2.
- S2H ≡ sum_{k≤h} (-1)^k C(h,k)C(h+k,k) H_k/k^2 (mod p); the exact identity (I)
  (rem:p3L8(10), checked n ≤ 40) gives S2H ≡ -8 q2 A1 + 2A2 - 4A3.
- The closed form of K_p is then equivalent to
  (C)  sum_{r≤h} (-1)^r (4H_{2r} - H_r)/r^2 ≡ (17/8) B_{p-3} (mod p),
  given A1 ≡ 2 chi_{-4}(p) E_{p-3} and A2 ≡ -B_{p-3}/4. All checked at 74/74 primes
  (scripts/l8_Kp_reduction.py).
- (C) is a level-4 weight-3 colored double harmonic sum; stuffle + reversal leave
  S(2,1;i,1)+S(2,1;-i,1) free, so it needs a half-range evaluation or a new argument.
  Not found in Hessami Pilehrood–Tauraso arXiv:1206.0407.

## 18. L8 crossing constants proved (2026-12-19, round 8)

- prop:L1v4L8: T^(lam)_{mp}(pv) mod (p^4,v^3) for all m < p, by the digit split with unit parts to
  relative order p; constants kappa = sum_{h<r<p} b_r (mod p^2) and four b_r-weighted harmonic sums.
  Checked exactly 88/88 (11 ≤ p < 48, m ≤ 4). So L8 joins 6A, (10,3,9), L5 in cor:rhoall(2).
- Identity (I) proved (Chu–Vandermonde for V(n) = sum a_n(k)H_k/(n+k) = (-1)^n/n^2, then telescoping).
- A2 ≡ -B/4 proved via B_{p-3}(1/4), B_{p-3}(1/2).
- (C) still open; only needed for the closed form of K_p in B_{p-3}.

## 19. Congruence (C): status (2026-12-19, round 9)

- A3 ≡ 65/24 B − 4χEq + 2/3 q³ − 32Λ, A4 ≡ 29/24 B − χEq + 1/6 q³ − 8Λ, Λ = Re £3((1+i)/2) (74/74).
- Proved: P(x) = Σ x^k H_k/k² ≡ £3(x) + B + T12(1−x) (integrate MT11 (10)); with reversals, the orbit
  {±i, 1±i, (1±i)/2} leaves one free value for A4.
- Numerical: Σ_{j<k} x^k(−1)^j/(jk) ≡ £2(1−x) − 2£2((1−x)/2) + 2q£1(−x) − 4q£1((1+x)/2) + c_p (42/42).
- Not checked: Mattarei–Tauraso arXiv:1703.02322 (only binomial-weighted weight-3 results), Tauraso
  arXiv:1608.06864 (could not be fetched).

## 20. CM-point evaluation task (2026-12-19): see notes/literature/conjB_cm_evaluation_survey.md
- The L-value coefficient of Conjecture B = [Jha] Theorem 1.2 for the C-family's Eisenstein form h = F^2 sqrt(P) (48/49 series), obs:eisc.
- The quartic good-side law of section 13 = the same formula at the four conjugate CM points; kappa_D = genus components. rem:eiscmethod.
