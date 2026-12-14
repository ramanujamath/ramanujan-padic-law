
### Task K, part 2 (agent-K, 2026-12-14): (G2) for the 13 series outside Beukers' 1.13
- New exact pull-back: F_{(17,6,72)}(-w/(1-34w+w^2)) = sqrt(1-34w+w^2) F_Apery(w). Proved in scripts/prove_pullbacks.py (tenth row of thm:pullbacks; control fails). Mirror maps: q_x = -q_w exactly, so x^sigma = x(w^sigma) and prop:corrected applies; (G1) for (17,6,72) can now use Apery (covered by Beukers 1.13) instead of Domb/(7,3,81,0).
- New cor:G2apery: (G2) at split primes via Beukers 1.22/1.24 holds for all 11 (17,6,72) series and (10,3,9) at 1/54 (convergence and monotonicity checked). (10,3,9) at -1/12 is conditional: its series diverges and w0 lies outside Apery's disc, so Lemma Bdelta's hypothesis must be read for the modular (continued) value.
- Numerics: scripts/g2_apery_extra.gp -> data/anomalous/g2/apery_extra.txt. delta(alpha) = -A'/B' to ~60 digits for all 13 (incl. -1/12); 424/424 tests on 212 split primes 7<=p<400; every prime is 1.22 (sign +) or 1.24 (sign -), no exceptions.
- Updated sec:open (G1), (G2) and the Other-open-points bullet. Still open: (G2) at inert primes; L5 sign (owned by another task).
