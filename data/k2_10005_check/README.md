# Cross-check of #K_2(O_{Q(sqrt(-10005))}) | 2312 (agent-B, task B(ii))

The check starts from agent A's 84-ideal endpoint (`data/k2_10005_fast/k2_10005_finalS.log`, line "FINAL S:").
Lattice and final stages use agent B's original scripts (flint backend), not the PARI ports.

1. Lattice stage, run with K2BMAX=3000000 K2BFULL=1:
   `python3 scripts/k2_lattice_run.py 10005 64 data/k2_10005_fast/k2_10005_finalS.log data/k2_10005_check/lattice_from84.json`
   - Log: `lattice_from84.log`.
   - 75 of the 84 ideals are removed by the exact index criterion.
   - The 9 left are p_2, p_3, p_5, p_23, p_29, (7), both primes over 11, and (17, s-12).
   - This is agent A's S0 together with the inert prime (7). Agent A's S0 also kept one prime over 17, the same one.
   - bnfcertify = 1.
2. Final relation stage on S0 together with all ideals of norm <= 50 (18 ideals, the same set as agent A's run):
   `python3 scripts/k2_final_run.py 10005 data/k2_10005_check/lattice_from84.json 2000000 20000 data/k2_10005_check/final_from84_X50_B2e6.json 50`
   - Log: `final_from84_X50_B2e6.log`.
   - 20093 triples; rank 172 = N.
   - #M = 75251726404716331008000000 and #∂M = 32548324569513984000000.
   - **bound 2312 = 2^3·17^2.** This matches agent A's PARI-backend run, which also had #M and #∂M equal.
   - Smaller runs (B ≤ 1e6 or ≤ 2000 triples) do not reach full rank and give no bound.
3. The bound cannot be sharpened. Galois descent (`notes/d163_descent.md`) forces 17^2 | #K_2, and Tate's 2-rank gives 8 | #K_2, so #K_2 = 2312.

`descent_galois.json` holds the Galois-group certificates for task B(i). It was produced by `scripts/d163_descent_galois.py`.
