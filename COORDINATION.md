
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
