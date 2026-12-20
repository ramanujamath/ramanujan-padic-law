
### Task K, part 2 (agent-K, 2026-12-14): (G2) for the 13 series outside Beukers' 1.13
- New exact pull-back: F_{(17,6,72)}(-w/(1-34w+w^2)) = sqrt(1-34w+w^2) F_Apery(w). Proved in scripts/prove_pullbacks.py (tenth row of thm:pullbacks; control fails). Mirror maps: q_x = -q_w exactly, so x^sigma = x(w^sigma) and prop:corrected applies; (G1) for (17,6,72) can now use Apery (covered by Beukers 1.13) instead of Domb/(7,3,81,0).
- New cor:G2apery: (G2) at split primes via Beukers 1.22/1.24 holds for all 11 (17,6,72) series and (10,3,9) at 1/54 (convergence and monotonicity checked). (10,3,9) at -1/12 is conditional: its series diverges and w0 lies outside Apery's disc, so Lemma Bdelta's hypothesis must be read for the modular (continued) value.
- Numerics: scripts/g2_apery_extra.gp -> data/anomalous/g2/apery_extra.txt. delta(alpha) = -A'/B' to ~60 digits for all 13 (incl. -1/12); 424/424 tests on 212 split primes 7<=p<400; every prime is 1.22 (sign +) or 1.24 (sign -), no exceptions.
- Updated sec:open (G1), (G2) and the Other-open-points bullet. Still open: (G2) at inert primes; L5 sign (owned by another task).

### (E) uniform proof task (2026-12-19, thread "Prove the defect shape (E) uniformly for all primes")
- New in digits.tex before cor:Efinite: lem:svanish (s_k == 0 mod p for (p+1)/2<=k<p; r_{mp-1}(pv) only needed mod p^3), prop:EfromDL ((E) <= one deformed Lucas congruence (DL_p) mod (p^4,v^4) + (Id_p)), lem:interp6A4, thm:DL6A ((DL_p) for 6A, h=-p^3B_{p-3}), obs:DLall (all 8 families, 11<=p<200, 336/336), rem:Eremain (gap). cor:Efinite rewritten: (E) for 6A all p>=11, others 11<=p<200.
- Edited: end of obs:jetrow, end of obs:natshape, rem:nat(3)(a), open.tex item on the p^3 term.
- Open: (DL_p) uniformly for (10,3,9), L5, L8, L9, (17,6,72); for Leg32/Leg54 also the KT degree bounds (a^2=4c).
- Script scripts/conjB_E_deformed_lucas.py, output data/anomalous/outside/conjB_E_deformed_lucas.txt.
- (E) round 2 (same thread): thm:DL1039 proves (DL_p) for (10,3,9) at every p (four-term interpolation lem:interp1039v4 with lambda in {0,1/2,1,3/2}, prop:L1v4lam, lem:K12: sum binom(2r,r)(H_2r-H_r-1/r)/r^2 == B_{p-3}, proved by lambda-independence). (E) now proved for 6A and (10,3,9) at all p>=11. Open: L5, L8, L9, (17,6,72) uniform; Leg32/54 degree bounds.

- 2026-12-19 (E-thread, round 3): digits.tex: new (Id'_p) and prop:EfromDLleg after prop:EfromDL (Leg32/Leg54 degree bounds for xi and the jet row via lattice diag(1,1,(1-lam x)/x,1/x) + KT; (E) at 11<=p<200 for both Leg families); M_p now any 10<=M_p<=p-1 (proofs use p-1, checks min(p-1,12)), fixing the (Id_p) range remark; cor:Efinite, rem:Eremain, open.tex p^3 item updated. Script option --legid.

- 2026-12-19 (E-thread, round 4): digits.tex: new lem:binomv3 before obs:DLall (binomial transforms for L8 [new: lam=4, g_2s=C(2s,s)^2], L9, (17,6,72), Leg32, Leg54 are exact only mod v^3; v^3 term e_n solves the rho-recurrence with forcing lam^n/n; closed form for Leg). Corrected "exactly in v" in rem:rhoall(4), cor:L1vL9F, cor:rholeg to "mod v^3" (only mod v^3 was used). rem:Eremain and open.tex p^3 item: the second route and what is missing (Lucas congruence for p^3 e_mp mod p^4). Script scripts/conjB_binomial_v3.py.

- 2026-12-19 (E-thread, round 5): digits.tex: thm:DLleg32red before obs:DLall: (DL_p) and hence (E) for Leg32 reduced to ten congruences (L1)-(L10) for Sun-type truncated sums; (L1)-(L3) = Z.-W. Sun JNT 2014 Thm 1.1 (new bibitem SunMot), (L4) = Sun's Conj 1.1(ii) given his (2.14), (L5)-(L10) new, checked p<1000. h_p=(8/3)p^3B. rem:Eremain, open.tex updated. Scripts conjB_leg32_DL_constants.py, conjB_leg32_DL_reduction.py.

- 2026-12-19 (E)-thread round 7: prop:L56 (the (L5)/(L6) combination) and prop:L789 ((L7)-(L9)) proved in sec/digits.tex; thm:DLleg32red now rests on (L10) alone. New scripts conjB_leg32_L56.py, conjB_leg32_L789.py. Did not touch the L8 congruences (T1, Y).
- 2026-12-19 (E)-thread round 8: (L10) reduced to 2H_N(2,-1)-H_N(-2,1) = -3/8 B_{p-3} (level-4 finite MHS), not proved; scripts/conjB_leg32_L10.py.
- 2026-12-19 (E)-thread round 9: (L10) proved (prop:L10, lem:legharm3); (DL_p) and (E) for Leg32 at every p>=11 (thm:DLleg32red).

- 2026-12-19/20 (Y thread, "Prove the derivative-sum congruence Y for L8"): digits.tex, before rem:companion: lem:reflect (sigma_j(-j+e) = -(2j-1-2e)(2j+1-2e) r_{j-1}(-e)/e^3, r_j(-j+e) = -(j-e)^3 r_j(-e)/e^3, every C-family, proved by a matrix identity), prop:Yresidue (residue theorem in w: every Taylor coefficient of the deformed companion sum, in particular Y and T_1, is an exact bilinear expression in the deformed first solution; proved), rem:Yresidue (Frobenius-basis form, checks, failed routes, what remains: truncated quadratic expression mod p). open.tex p^3 item: one sentence added. Y law itself still unproved. Script scripts/conjB_L8_Y_residue.py, output data/anomalous/outside/conjB_L8_Y_residue.txt. Did not touch T_1 work.

- 2026-12-20 (thread "Prove (E) uniformly for L5, L8, L9 and (17,6,72)"): digits.tex: new subsection "(DL_p) for L8" after thm:DLleg32red: lem:L8oddsums (exact sums sum t_s D_s/(2s+1), sum t_s/(2s+1)^2, sum t_r/r), prop:L8odd (odd block formula = Lucas property of the odd half of the v^3 term; inputs Sun JNT 2014 (1.6),(1.7)), thm:DLL8: (DL_p) and (E) for L8 at every p>=11, h_p=-(1/4)p^3B. Even half of the v^3 term = Leg32's phi (block formula reused; omega_1=-28/3 p^3B). cor:Efinite, rem:Eremain, open.tex updated. Script scripts/conjB_L8_DL.py, output data/anomalous/outside/conjB_L8_DL.txt. Not done: L9 (three classes mod 3, needs C(2r,r)C(3r,r)/27^r sums mod p^3), (17,6,72) (Franel good side, double expansion), L5 (no binomial-transform form).
- 2026-12-20 (E) thread, L9: prop:DLL9red + rem:L9status in sec/digits.tex (after thm:DLL8). (DL_p)/(E) for L9 reduced to (W),(C1),(C2),(C3) (truncated sums of C(2r,r)C(3r,r)/27^r with harmonic weights, mod p) and the v^3 congruence (V_p) with constant 26/81 p^3 B; (R0) A0==3q_p(3) proved (fixes alpha_p in p^2). All hypotheses checked numerically (11<=p<200 for the scalar ones; (V_p) at 11,13,17; pointwise (Y_p) at p<=41), none proved. scripts/conjB_L9_DL/run_all.py, data/anomalous/outside/conjB_L9_DL.txt. (17,6,72), L5, Leg54 not touched.

## (E)-thread round 11 (2026-12-20)
- thm:DLleg54red: (DL_p) for Leg54 (h_p = 16/3 p^3 B) reduced to (M1)-(M5) (Sun-type sums of (3r)!/(27^r r!^3 r), harmonic weights) and (V1)-(V3) (reciprocal sums of the v^3 term). All eight checked 11<=p<200, not proved. scripts/conjB_leg54_DL_reduction.py. Next: interpolation in a (Taylor input (a) of thm:L1leg54) for (M1)-(M5).
- 2026-12-20 (E) thread, L9 round 2: lem:L9toLeg54 (before rem:L9status). L9's (W),(C1)-(C3) are exact combinations of Leg54's (M1)-(M5) sums plus Z=Q*Y1-Y2+(2/3)Y3 (Y_i = sum G_r/r^2, sum G_r(H_{3r}-H_r)/r^2, sum G_r/r^3); (Y1),(Y3) proved (sum t(n,r)/r^2=-2H_n^2, sum t(n,r)/r^3=-(4/3)H_n^3-(2/3)H^(3)_n). So L9 scalar part = (M2)-(M5) (shared with Leg54) + (Y2): Y2==(8/3)B mod p (checked 13<=p<200). Leg54 thread: proving (M2)-(M5) also settles L9's sum part. Also removed a duplicated rem:Eremain paragraph left by a concurrent merge (a6b067d). scripts/conjB_L9_DL/l9_to_leg54.py.
- 2026-12-20 (E) thread, note for the Leg54 thread (numerical/exact facts, not in the paper): (i) L9's y_{3s} = -(g_{3s}/27) sum_{t<=s} 1/(t^3 G_t), so L9's v^3 term in class 0 mod 3 is Leg54's phi. (ii) L9's pointwise (Y_p) at k==0 mod 3 (true at 11<=p<=41, scripts/conjB_L9_DL/l9pt.py) is a pointwise block formula for p^3 phi_{jp} (Leg54's phi), like Leg32's p^3phi_{jp}-phi_j == (omega_1-p^3C)(1-1/a'_j). (iii) Exact: Phi^(2)_j = -27 Psi_j + 9(1/G_j - 1) (Psi_j = sum_{s<j} 1/(G_s(3s+1))), from 1/G_{s+1}-1/G_s = (1/G_s)(4/(3s+1)-1/(3s+2)). So in Leg54's Delta_j the omega_2 and omega_Psi terms combine, and Delta_j collapses pointwise to a multiple of (1/G_j - 1) iff omega_Psi==27 omega_2, omega_1==0, omega_0+omega_S==0 (to the needed precision); (V1)-(V3) may be equivalent to these.
- 2026-12-20 (E) thread, Leg54 done: (M1) Sun 1407.0636 Thm 5.2(i); (M2) lem:leg54M2; (M3)-(M5) prop:leg54M345 via lem:euler2 (eps^2 term of Euler's transformation); (V1)-(V3) prop:leg54V via block function beta(s), reflection G_{p-r}(x)G_r(-p-x)=G_p(x)(x+p)^2/(r-x-p)^2 and Euler convolution at eps=-p(1+s). So (DL_p), (E) for Leg54 at every p>=11. Shared with L9 (same weights b_r=G_r): lem:euler2, lem:leg54M2, the reflection and S(s) formula of prop:leg54V (class 0 of L9's v^3 term). scripts/conjB_leg54_M_proofs.py.
- 2026-12-20 (E) thread, L9 round 3: prop:L9V (before rem:L9status, rewritten). L9's v^3 congruence (V_p) and pointwise (Y_p) for all classes follow from Leg54's (V1)-(V3) (block identity (*), = beta(s) at s=k/3), a shifted Jacobsthal lemma (proved), telescoping, and two start-up congruences (B1) p^3y_p == 3+(2/3)p^3B, (B2) p^3y_{2p} == -9/8-2p^3B mod p^4 (true 11<=p<200). Middle digits vanish mod p^4 (proved). So L9 (DL_p)/(E) now rests only on (Y2), (B1), (B2). scripts/conjB_L9_DL/l9_v3_classes.py.

## Handover (2026-12-20, 08:30 UTC, thread "continue the anomalous series paper after the credit stop")
State of manuscript/journal/anomalous_series.tex at 4fb8126 (last work 05:48 UTC, the earlier threads stopped for lack of credits; nothing was left half-committed):
- (E)/(DL_p) proved at every p>=11 for 6A, (10,3,9), Leg32, L8, Leg54. L9 reduced to three congruences: (Y2) of lem:L9toLeg54 and the start-up congruences (B1), (B2) of prop:L9V (rem:L9status). Not started uniformly: (17,6,72), L5.
- L8 companion: Y law and T1 law unproved (prop:Yresidue, rem:Yresidue, rem:L8T1proof, prop:L8archint reduces obs:L8arch to one elliptic integral = log 2).
- Everything else open is listed in sec/open.tex (Hyp T for the series outside the 61, the unit exponent for -1/1123596 and the four (10,3,9) values via tilde-kappa, (G2) at inert primes).
What I am taking on, in this order: (1) L9: (Y2), then (B1), (B2), so that (E) holds for L9 at every p>=11; (2) if budget remains, (17,6,72); (3) rebuild the PDF. I will append each round below and keep the paper's open.tex / rem:Eremain / rem:L9status current. Other threads: please do not edit prop:L9V, lem:L9toLeg54, rem:L9status while this note says I am on them.
- 2026-12-20 (handover thread, round 1): L9 DONE. (Y2) proved (lem:L9toLeg54(4): the 1/r^2 case of lem:euler2 gives J' == 2Y-2H3_M, so Y2 = J'/3-(2/3)sum G H_r/r^2 == -(2/3)H3_M = 8/3 B). (B1),(B2) proved (lem:L9B12): p^3 y_{kp} = (-1)^{k-1}3^{kp}(1/k^3+p/(3k^2) S_{kp/3}) exactly, where S_P is Leg54's forward sum sum G_r(-P)/(P-r), which terminates at P=p/3,2p/3; new lem:leg54SP states prop:leg54V's formula for S at any P in pZ_p (its proof only used v_p(P)>=1). New thm:DLL9: (DL_p) and (E) for L9 at every p>=11. Updated rem:L9status, rem:Eremain, cor:Efinite, open.tex. Script scripts/conjB_L9_DL/l9_B12.py -> data/anomalous/outside/conjB_L9_B12.txt (11<=p<60, all ok). Remaining for (E) uniformly: L5 and (17,6,72). Next for me: (17,6,72).
- 2026-12-20 (handover thread, round 2): Leg32 good side at z=1/576 PROVED (thm:leg576, after thm:leg192): WZ pair with kernel H=(-1/8)^n(-2)^k(1/2)_{n+k}(1/2)_{n-k}^2/(n!^2(n-k)!), F=(6n-2k+1)H, G=16n^2/(2n+2k-1)H (the earlier search missed it: it needs a squared factor and x^k). Reduced double sum R(n)=8^{1-n} sum_i C(n,i)8^i f(i) has the exact value 8^{1-n}(3^{2n+1}-3)/(4(2n+1)) (generating function = (1/8u)(3log((1-u)/(1+u))+log((1+3u)/(1-3u))), v=u^2), so Sigma_p == 6(2/p)q_p(3) and S_p == chi_-4(p)(p - p^2 q_p(3)/2) mod p^3 at every good prime. Abstract, rem:legroutes(1), open.tex item 1 updated. Script scripts/leg32_576_wz_proof.py. WZ search tool: notes in this entry; searching -1/4032 (42k+5) next.

- 2026-12-20 (thread "Prove the two argued steps in the Mellit lemma"): digits.tex before lem:mellitlocal: lem:fibrelog (fibre integrals of log|F| over a degenerating family: crude bound + c log|t-t0| + O(1), via dd^c on the base and Poincare-Lelong on a resolution), lem:pdepoly (B(P,Q_tau) with d_tau P in C(X-tau)^2 is a -2 eigenfunction), prop:mellitpde (R is Gamma-invariant, real-analytic, Delta R=-2R, for Leg32 and Leg54 incl. the elliptic point; uses only Mellit's transversality Props 3.2.2/3.2.3/3.2.6, valid for any product of two curve families; Leg54 3-isogeny defined over Q(sqrt-3)(t), scripts/leg54_isogeny_twist.py). lem:mellitlocal(i) proof rewritten via lem:fibrelog; parts (b) of thm:leg32cycle, thm:leg54cycle no longer cite "Mellit's criterion"; cor:legunitexact needs only (Mot_z). New bibitem KLM06. Lemma (ii) (cusp growth) unchanged.
- 2026-12-20 (handover thread, round 3): C WZ-pair scanner in scripts/wz_scan (README there; x free, mod 2^61-1, ~25 us/candidate; recovers the -1/192 and 1/576 pairs in 0.1 s). No terminating pair for Leg32 at -1/4032 or any of the nine Leg54 series in the families scanned (~97M candidates per Leg54 series; summary data/anomalous/outside/wz_scan/summary.txt); noted in rem:legroutes(1). Sage (passagemath-standard) installs by pip in a venv; ore_algebra loads but its ct() fails there (Singular interface). I am stopping here; nothing of mine is half-done. Open for (E): L5, (17,6,72).
- 2026-12-20 (handover thread, round 4): (17,6,72) and L5. New obs:L5interp4 (after rem:Eremain). (1) L5: decoupling the deformation of Gamma(n+k) (T^{(lam,mu)} with mu free) gives a combination == rho mod v^4 for all n<=16; moments forced uniquely by n<=10 (listed in the observation; ten nodes (i/3, i/3+j/2), i+j<=3). NOT proved (summand not of certificate form). If proved, (DL_p) for L5 reduces to the digit expansion of ten Gamma sums as in prop:L1v4(3). (2) (17,6,72): no such interpolation among the double sums (2 and 3 parameters), so the v^3 term e of lem:binomv3 must be handled; transform-part sums found numerically (sum f_r/(8^r r) == 3q_p(2), H-weighted == 5/8 (p/3) B_{p-2}(1/3), H2 weights == B/2, 17B/8). Script scripts/conjB_E_interp/l5_two_param.py. Suggested next step: prove the L5 two-parameter interpolation (recurrence errors are polynomial in (lam,mu) of degree <= v-order; need their span to stay in ker of the moment functional for all n).
- 2026-12-20 (handover thread, round 5): L5 DONE. The ten-point moment functional of round 4 is E[g] = g(1,2) - (1/3) d/dlam g(lam,1+lam) + (1/15) d/dlam[g(lam,2+lam) - g(lam,1+lam)] at lam=1, so rho_n == T^(1,2) - (2/5)D1 + (1/15)D2 mod v^4 (lem:L5interp4), D_sigma = d/dlam T^(lam,sigma+lam) at lam=1. Line mu=1+lam: shifted certificate (bottom term lam^3 v^3 c_n, c_n=(11n-7)/(n(n-1)); top terms (1-lam)^2). Line mu=2+lam: s-deformed summand f_s (s=v) has an order-2 Zeilberger operator Lambda_s with Lambda_0 = 5N(N-1)^2 L; this gives D2 = v^3 y_n (explicit harmonic sum, L y = 3c_n). Digit expansion of both lines (prop:L5lines, = prop:L1v4(3) in every v-coefficient) + moment certificates (lem:L5mom) give thm:DLL5: rho_mp(pv) == (1-(2/3)p^3B(N^3-v^3))rho_m + (1/3)p^3B N^3 rho_{m-1}; (DL_p) with h_p=-(4/3)p^3B, alpha_p(w)=(2/3)p^3B(w+1)^2(2w+1); (E) for L5 at every p>=11. obs:L5interp4 split into obs:L5moments and obs:interp1767. cor:Efinite, rem:Eremain, open.tex updated. Script scripts/conjB_L5_DL/l5_DL_proof.py -> data/anomalous/outside/conjB_L5_DL.txt. Remaining for (E) uniformly: only (17,6,72).
- 2026-12-20 (handover thread, round 6): (17,6,72), exploration only (obs:interp1767 extended). No hypergeometric single sum for u_n (search scripts/conjB_E_interp/f72_single_sum_search.py), and decoupled outer deformations (lam, eta, lam') give no mod-v^4 interpolation (rank 20 vs 21, f72_outer_rank.py), so the L5 trick does not transfer; the route is lem:binomv3 (T - v^3 e) with a double digit expansion. Facts (f72_digit_facts.py): T_mp(pv)==T_m and p^3 e_mp==e_m mod p^2 only; 6A shifting identity gives rho6A_{jp+r}(pv) = rho6A_{jp}(pv) rho6A_r(p(j+v)) + (B_j/beta_jp) (varsigma_r/beta_r)(p(j+v)) exactly (beta_{jp+r}(pv)=beta_jp(pv) beta_r(p(j+v))); r-sums are truncated binomial transforms, e.g. (1/p)sum C(p,r)(-8)^{-r} f_r = (8^{-p}(u_p+f_p)-1)/p exactly, and sum_{r<p} f_r/(r 8^r) == (1/p)log_p 8^{p-1} mod p^3 (11<=p<140, unproved). Next: write T_mp(pv) as sum_b P_b(N) T_{m-b} with r-sum constants; find the Lucas law for p^3 e_mp (its p^2 part is not a combination of u_m,u_{m-1},e_m,e_{m-1},7^m,9^m with polynomial weights).

## Round 7 (2026-12-20) — (17,6,72): Lucas law of the 6A-side v³ term

- Found and checked numerically (410/410, 11 ≤ p < 60, 1 ≤ j < p): with e_n = Σ_k C(n,k) 8^{n−k} E_k (the v³ term of lem:binomv3),
  p³E_{jp} ≡ E_j + p³B_{p−3}(−(1/3)j³E_j − (7/6)j³E_{j−1} + (14/9)(g_j − (−8)^j)) mod p⁴, g_k = (−1)^k f_k.
  Exact: E_j = 8(σ_jA_j − g_jS_j) (σ second 6A solution, A_j = Σ g_{i−1}/i, S_j = Σ σ_{i−1}/i).
- Added to obs:interp1767; script scripts/conjB_E_interp/f72_E_law.py, output data/anomalous/outside/conjB_f72_E_law.txt.
- Still open for (17,6,72): prove this law; carry it and thm:DL6A through the double expansion of T_{mp}(pv)
  (blocks k = jp + r, exact 6A shifting split already recorded) to get (DL_p) with h_p = (5/9)p³B_{p−3}.

## Round 8 (2026-12-20) — (17,6,72): exact twisted transform

- New lem:f72twist (proved): rho_n(v) = Σ_k C°(n+v,k+v) λ^{n−k} G_k(v) EXACTLY, where G solves the good-side deformed
  recurrence with forcing v²·binom(−v,k)·λ^k (Kummer twist (1+λw)^{−v} at the good side's singular point w = −1/λ).
  λ = 8: good side 6A (Franel, sign-flipped); λ = 9: good side (10,3,9), a_k = Σ_j C(k,j)²C(2j,j) (new identity
  u_n = Σ_k C(n,k)9^{n−k}(−1)^k a_k). For λ = 8, G ≡ g − v³E mod v⁴, so the round-7 E-law is equivalent (given thm:DL6A)
  to a 6A-shaped congruence for G with an extra term −(14/9)p³Bv³(g_j − (−8)^j).
- Negative: decoupled outer deformations on both sides (λ = 8 and 9, all (λ1, η, κ)) do not interpolate rho mod v⁴
  (consistent for n ≤ 16 by accident, inconsistent for n ≤ 24). Scripts: scripts/conjB_E_interp/f72_twist.py,
  f72_outer_rank89.py; outputs in data/anomalous/outside/conjB_f72_twist.txt, conjB_f72_outer_rank89.txt.
- Why the twisted G can't come from Gamma sums: the forcing (−8)^k/k is exponential, while boundary terms of Franel/(10,3,9)
  Gamma sums are rational in n. A proof of the G-law needs a new method (e.g. the exact formula E_j = 8Σ_{i≤j}
  (σ_j g_{i−1} − g_j σ_{i−1})/i with block transfer matrices across k = tp, reducing to truncated Franel-type sums).

## Round 9 (2026-12-20) — (17,6,72): block-by-block attempt on the v³ rule

- Exact block identity: E_{jp+r} = E_{jp}·ϱ_r(pj) + E_{jp−1}·S_r(pj) + (−8)^{jp}·𝔈_r(pj) (signed 6A solutions with parameter
  w = pj; 𝔈 has forcing (−1)^{r−1}8^r/(r+w), 𝔈_r(0) = E_r). Recorded after lem:f72twist.
- Start-up j = 1 ⇔ 8p²(σ_p A_{p−1} − g_p S_{p−1}) ≡ −8q_p(8) + (20/3)p²B mod p³ (checked p = 13, 17, 19;
  scripts/conjB_E_interp/f72_startup_check.py). A_{p−1} = Σ_{k≤p−2}(−1)^k f_k/(k+1) ≡ −q_p(8) mod p (numerically).
- Obstacle: every block crossing needs congruences mod p³ for truncated Franel sums (with 1/k, harmonic weights, and sums of
  the second Franel solution σ). The literature has only mod-p versions (Sun, Adv. Appl. Math. 51 (2013), Remark 1.1:
  Σ f_k/(k8^k) ≡ 3q_p(2) mod p). The F-side log congruence Σ f_r/(r8^r) ≡ (1/p)log_p(8^{p−1}) mod p³ holds for 17 ≤ p < 80
  (checked again) but is unproved. The second solution σ has no simple harmonic-Franel closed form (fit with H_k, H_{n−k}, H_n fails).
- Recommendation: (17,6,72) stays numerical (proved for p < 200) unless someone proves Franel supercongruences mod p³.

## Round 10 (2026-12-20) — (17,6,72): the Franel-sum route is circular

- P(x) = Σ_{r<p} C(x,r)(−1/8)^r f_r has p-integral coefficients p_k and Σ_{0<r<p} f_r/(r8^r) = −p_1. Since
  P(jp) = 8^{−jp}u_{jp} − Σ_{p≤r≤jp} C(jp,r)(−1/8)^r f_r exactly, 6p·p_1 ≡ −11 + 18P(p) − 9P(2p) + 2P(3p) mod p⁴
  (checked p = 17, 19, 23; scripts/conjB_E_interp/f72_log_from_u.py). So the log congruence mod p³ FOLLOWS FROM u_{jp} mod p⁴
  (j ≤ 3), the v = 0 case of (DL_p) for (17,6,72) itself. The Franel sums are not an independent input.
- P(x) is not p-adically exponential: p_1 ≡ −L/p mod p³ (L = log_p 8^{p−1}), but p_2, p_3 differ from (L/p)²/2, −(L/p)³/6 mod p.
- Similarly u_p mod p⁴ ⇔ Σ_{0<r<p} f_r C(p,r)(−8)^{−r} mod p⁴, and the 9-side sum Σ a_k/(k 9^k) plays the same role.
- Status: (17,6,72) (E) proved for 11 ≤ p < 200 only. A uniform proof needs a genuinely new input (e.g. a modular or
  Dwork-type argument for u_{mp} mod p⁴ with the Kummer twist of lem:f72twist). Recommend no further rounds on this route.

## Round 11 (2026-12-20) — F_p modulo p⁴ (from the author's Jarvis–Verrill preprint)

- The author's preprint "A lift of the Jarvis–Verrill symmetry ..." proves F_p ≡ 6 + 5(p/3)p²B_{p−2}(1/3) mod p³ (its Thm 9.12;
  matches our numbers, 7 ≤ p < 60) and gives the second Franel solution in closed form (its Lemma 9.18:
  y_n = (1/8)Σ_k C(n,k)³[H^{(2)}_k + H^{(2)}_{n−k} + 3(H_k − H_{n−k})²], checked n ≤ 15).
- The p³ digit of F_p is NOT a small rational combination of B_{p−3}, q_p(2), q_p(3) (degree ≤ 3), (p/3)B_{p−2}(1/3)·q's,
  (p/3)B_{2p−3}(1/3), E_{p−3}, B_{p−2}(1/4) (lattice search 23 ≤ p < 260; script f72_Fp_mod_p4_fit.py, sanity check on the p²
  digit recovers the known coefficient). It probably needs a new constant (e.g. a finite trilogarithm at 1/9 or a cube root of 1).
- Also: F_p mod p⁴ only fixes α_p(0) in (DL_p) (the case m = 1 defines α_p), so a closed form for it would not prove (DL_p);
  the content of (DL_p) is the consistency for m ≥ 2. Recommend stopping the (17,6,72) work here.

## Descent of Φ_C to the x-line (thread "Write out the descent of Φ_C to the x-line", 2026-12-20, started ~15:05 UTC)
- EDITING sec/digits.tex, only locally: a new proposition right after the proof of thm:FrobC (before "Check of Lemma gaugeformula"), rem:passageinputs, and the "Overconvergence" paragraph of the proof of thm:rhoall; plus one sentence in sec/open.tex (Hyp T item) and possibly the matching sentence in sec/cycles.tex/intro.tex. Please avoid these spots until this note says done.

## Integrality of ξ (thread "Prove ξ is p-integral in the anomalous series paper", 2026-12-20, started ~15:20 UTC)
- EDITING sec/digits.tex, only locally: thm:eisL (statement (1) and one sentence of its proof), a new prop:xiint inserted just before "\subsubsection*{The natural truncation and the anomaly}", the hypothesis sentences of prop:extbound, prop:EfromDL, prop:EfromDLleg, thm:natural, and the phrase "under the integrality assumption of Proposition ..." in the (DL_p) theorems and cor:Efinite. Not touching thm:FrobC, thm:rhoall or open.tex's Hyp T item.

## Inert-prime inputs (B), (I1), (I2), (I4) (thread "Write out the inert-prime inputs", 2026-12-20, started ~15:10 UTC)
- EDITING sec/inert.tex (statements of thm:SpDwork, lem:LDord, prop:LD, cor:Sp5, cor:Sp, thm:G3inert; the "Inputs" paragraph, replaced by a new subsection subsec:inertinputs), plus one-line edits: sec/digits.tex statements of prop:legSp and thm:leginert and the "would enlarge S" sentence in the leg unit-primes computation; sec/open.tex "Inert primes" item only; sec/form.tex line on "given input (I1)"; sec/intro.tex the two sentences on (I1), (I2), (I4). Please avoid these spots until this note says done.

## L8 archimedean integral (thread "Prove the L8 archimedean integral equals log 2", 2026-12-20, started ~14:55 UTC)
- EDITING sec/digits.tex, only locally: rem:L8archint and one new proposition/observation right after it (before obs:L8archV); new script scripts/conjB_L8_archimedean_moments.py. Please avoid rem:L8archint until this note says done.
