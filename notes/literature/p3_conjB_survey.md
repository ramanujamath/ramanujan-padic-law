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
