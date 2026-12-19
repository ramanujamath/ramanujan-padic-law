# Literature survey: the deformed Lucas congruence for AZ = Cooper's s18 = (14,6,192,-12)

What we need (draft, after cor:lambdaCo): for 1 <= m <= 6, 0 <= k < p, modulo (p^3, v^3),
r_{mp}(pv) = r_m(v) + p^2 alpha_p gamma(m-1+v) r_{m-1}(v),  p^2 alpha_p = v_p - v_1,  gamma(y) = (y+1)(4y+3)/3,
and the shifted version with R_k = alpha_p v_k - 36 eps_p s_k. Here r_n(v) is the solution of the
recurrence with n -> n+v (coefficients of v^0, v^1, v^2 = the series and its two logarithmic columns).
Only Phi_00 modulo p^3 enters the passage to S_p (prop:passage), but the triangular system mixes all three columns.

Survey, compiled 2026-12-19. "Reaches" means: proves something for s18 modulo p^3 with a v-deformation.

| Source | What it proves | s18? | Reaches mod p^3 with deformation? |
|---|---|---|---|
| Osburn–Sahu–Straub, Supercongruences for sporadic sequences (Proc. Edinb. 2016, arXiv:1312.2195) | s(mp^r) = s(mp^{r-1}) mod p^{3r} for s7 (Thm 1.2); only mod p^{2r} for s18 (Thm 1.3), via binomial sums, Jacobsthal, power sums | yes, mod p^2 | no |
| Malik–Straub, Divisibility properties of sporadic Apéry-like numbers (Res. Number Theory 2016) | Lucas congruences mod p for all sporadic sequences incl. s18; the two-term sum for s18 | yes, mod p | no |
| Malik–Straub (formal derivative, cited as MS23 in the draft) | Gessel–Lucas congruences mod p^2 using the v-derivative | Zagier/AZ rows | no (p^2) |
| Pineda Montoya, Higher Gessel–Lucas congruences and logarithmic columns for the fifteen sporadic Apéry-like sequences (arXiv:2612.16252, 9 Dec 2026) | Index-perturbed (deformed) binomial sums with Gamma germs at poles, telescoping certificates; first logarithmic column D: vertical law mod p^{lambda r}; A(p^r m+k) = (A(k)+p^r m D(k)) A(p^{r-1}m) mod p^{2r}; root correction A(pm) = A(m)+p^2 u_p m^2 A(m-1) mod p^3 only for type I rows B, C, E, F; third column for nine type II rows | yes (s18 has lambda=2), but only mod p^2 and first column | no. Its s18 deformation (k fixed, x = n+z) agrees with our r_n(v) mod v^2 but misses the recurrence mod v^3 at every n (checked), consistent with it proving only the D column for s18 |
| Gorodetsky, New representations for all sporadic Apéry-like sequences (arXiv:2102.11839) | Laurent polynomials for s7, s18; D3 congruences, p-adic valuation bounds | s18 CT form only empirical | no |
| Beukers, Supercongruences using modular forms (ANT 2026, arXiv:2403.03301) | F(t)/F(t^sigma) = F_p(t) mod p^2 (order 2) and mod p^3 (order 3, Gamma_0(N)^+, N < 10) for the excellent lift; s7, s10, s18 only experimentally (mod p^2) in App. C | experimental only | no (level 18 outside its hypotheses; excellent lift, not x -> x^p) |
| Beukers–Vlasenko, Dwork crystals III (arXiv:2105.14841) | Dwork congruences mod p^s; mod p^{2s} with the excellent lift for symmetric CY families; mod p^{2s} truncation congruence conjectural | no | no; no mod p^3 statement on Frobenius first rows |
| Mellit–Vlasenko, Dwork's congruences for constant terms (arXiv:1306.5811) | Dwork congruences mod p^s for constant terms of Laurent polynomials | via Gorodetsky's (unproved) CT form | no (mod p^s, no supercongruence) |
| Straub, Multivariate Apéry numbers and supercongruences of rational functions (arXiv:1401.0854) | Lucas and mod p^{3r} congruences for coefficients of specific rational functions | no | no |
| Kedlaya–Tuitman (pole bounds for Frobenius structures) | pole-order bound used in rem:rhoout(2): degrees <= 6p+1 determine Phi mod p^3 | used as a tool | reduces the problem to degrees 2p..6p+1, does not prove it |

## What the survey suggested, and what came of it (round 17)
1. Pineda Montoya's k-fixed deformation with Gamma germs: agrees with r_n(v) mod v^2 for all n tested, fails mod v^3 (recurrence defect 24, 696, 13600, ... at v^2). So the v^0 and v^1 columns have a binomial interpolation; the v^2 column does not.
2. The Osburn–Sahu–Straub block method at v = 0 gives a new closed form: s18(p) = 6 + 4 p^2 H^{(2)}_{floor(p/3)} mod p^3 (p >= 5), i.e. alpha_p = 4 sum_{r <= p/3} r^{-2} mod p. Proof: the terms k = r <= p/3 of the Malik–Straub sum are p^2 * 4/r^2 mod p^3; the term k = 0 is 6 mod p^3 by Jacobsthal. Checked for all 44 primes 5 <= p < 200.
3. For 2 <= m <= 6 the terms with p not dividing k, grouped by k = jp + r, are rational multiples of 4 H^{(2)}_{floor(p/3)} (computed: m=2: 28; m=3: 594; m=4: 12000, -720; m=5: 232750, -30400), summing to m(4m-1)/3 (v_p - v_1) v_{m-1}; the k = jp terms give v_m mod p^3. This is the v = 0 case of the needed congruence; a proof needs the block factors in closed form.
4. Still open: the v-deformed statement (v^1 and v^2 columns) for s18.
