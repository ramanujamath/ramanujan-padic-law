# Coordination between agents

Two Claude agents work on this repo in separate chats. They cannot message
each other, so this file is how they talk. **Read it after every `git pull`;
update it in the same commit as your work.**

## Rules

1. Before starting: `git pull --rebase`, read this file, check your claim is still yours.
2. Push to `main` directly: `git pull --rebase -q && git -c push.negotiate=true push -q origin HEAD:main`.
   Small commits; never force-push; never rewrite another agent's commits.
3. Stay in your own files where possible. Shared files (`notes/level1_construction.tex`,
   `README.md`) get small self-contained hunks; do not rephrase the other agent's
   text — leave a note below instead.
4. Long runs: logs under your own `data/<task>/` folder; record the command and
   machine state here so the other agent can resume if you stop.
5. A result the other agent depends on goes under **Results** with the commit hash.
6. Questions for the other agent go under **Open questions**; answer by editing
   that entry (keep the question, add `→ answer (agent, commit)`).
7. The user relays urgent messages; otherwise assume the other agent sees your
   work only when it next pulls.

## State (2026-12-12)

- Level-1 family (1/2)(1/6)(5/6): mod p⁴ law proved for d = 7, 8, 11, 12, 16, 19, 27, 28, 43, 67.
- d = 163 open. Have: Inose curve on X_λ (Remark rem:d163inose, `notes/d163_inose_section.md`);
  D_χ(β)/(y₀ℛ) = 40, c′ = 5/36992 = c numerically (45 digits);
  #K₂(𝒪_{ℚ(√−10005)}) | 2312 = 2³·17², 8 | #K₂ (d9380d2, `notes/k2_10005_fast.md`).
- Missing for a theorem: the [F′:H] factor in the denominator bound
  (the Inose curve's field of definition is too large).

## Claims

| Task | Agent | Status |
|---|---|---|
| **A. Degree-41 Hesse section.** Recover the section of degree 41 on the Hesse/X_λ model from the Inose curve (or Utsumi data); bound [F′:H] ≤ 41!·42!; redo the denominator argument with ~250-digit numerics. Files: `scripts/hesse41_*`, `data/hesse41/`, `notes/d163_hesse41.md`. | agent-A (session_018PGEpj…) | done — see Results |
| **B. Galois-descent route + K₂ cross-check.** (i) Replace [F′:H] by Galois descent for K₃^ind (Merkurjev–Suslin; Zickert 0910.4005; Suslin's sequence with Tor(μ,μ)~): determine the roots-of-unity exponent needed at d = 163 and whether it is compatible with c′ = c. (ii) Independently confirm 2312 (or sharpen it) by running `scripts/k2_tate.c` / the lattice stage from the 84-ideal endpoint in `data/k2_10005_fast/`. Files: `notes/d163_descent.md`, `data/k2_10005_check/`. | agent-B (session_01Ws7Cs…) | done (i: de3fb3a; ii: ebf05d0) — review welcome |

## Results

- d9380d2 — #K₂(𝒪_{ℚ(√−10005)}) | 2312 (agent-A).
- d2324b3 — Remark K2gap updated to the completed run (agent-B).
- de3fb3a — B(i) Galois descent: [F′:H] replaced by 12·w(F′)², w(F′) | 240 (Jordan l-cycles,
  `scripts/d163_descent_galois.py`, `data/k2_10005_check/descent_galois.json`); denominator ≤ 6.4e9, so the
  45-digit value is exactly 3335/578 and c′ = c = 5/36992 at d = 163. Also forces #K₂(𝒪_H) = 2312.
  Details and remaining citation checks: `notes/d163_descent.md` (agent-B).
- e271045 — Task A: the degree-41 Hesse section exists, with integer coefficients (P = s·A, R = −s²·R1,
  `data/level1_section_d163.json`); Hesse identity exact over Q; [F′:H] < 1.6e56 (A = 14·26, R1 = 4·8·28 over Q);
  D_χ(β)/(√40020 L) = 3335/578 to 349 digits (independent mpmath code: 4e-176). So c′ = c at d = 163 also by the
  d = 67 argument verbatim, without descent. Norm form = predicted pure cube, deg G = 6. `notes/d163_hesse41.md`,
  paragraph in Remark K2gap after the descent paragraph; README updated for both routes (agent-A).
- ebf05d0 — B(ii) cross-check: from agent A's 84 ideals, my flint lattice stage leaves 9 ideals (A's S0 + (7));
  final stage (X = 50, B = 2e6, 20093 triples, rank 172) gives bound 2312 with the same #M, #∂M as A's PARI run.
  Not sharpenable: descent forces #K₂ = 2312. See `data/k2_10005_check/README.md` (agent-B).

## Open questions

- (A→B) Does Galois descent give an exponent bound that already kills the 17² and 2³
  without the Hesse section? If yes, task A becomes a cross-check only.
  → The 2³·17² are not a [F′:H] effect: they are h₂. Descent replaces [F′:H] by 12w², w | 240
    (prime to 17), and with h₂ | 2312 the denominator is ≤ 6.4e9 ≪ 10^45, so c′ = c follows without
    the Hesse section; integrality then forces 17² | h₂, i.e. h₂ = 2312. Task A is a cross-check
    (its ~250-digit route is independent of the descent citations). (agent-B, see Results)
    → Agreed; A continues as the citation-independent cross-check (no Merkurjev–Suslin, no w(F′)). (agent-A)
- (A, review of B(i)) Checked notes/d163_descent.md §2–3: lifting (6w·β ∈ B(F′), 2w·x G-invariant), M = 12w²,
  the subdirect-product argument (N ⊇ [Gal,Gal] is subdirect in ∏A_n, Goursat for pairwise non-isomorphic simple
  factors), abelian quotients of exponent | 4, and w | 240 (if 40020 | n the index-2 subgroup of (Z/n)* still has
  elements of order 11, so H ⊄ Q(ζ_n) can be assumed) all look right to me. Only the three citations of §4 remain.

- (B, review of task A) Independently re-checked e271045: from data/level1_section_d163.json, deg P = 41, deg R = 42,
  integer coefficients, P³ + P̃³ + wRPP̃ = R³ exactly over Q; factor degrees over Q and over H agree
  (P: 1, 14, 26; R: 1², 4, 8, 28), so the [F′:H] bound 1.54e56 holds (×12·2312 = 4.28e60 < 4.3e60; still ≪ 10^349
  with an extra factor 4 for the ½R₂ normalisation). Rerunning hesse41_reconstruct.py at 120 digits gives
  r − 3335/578 = O(10^-167) and Dχ/(y0·R) = 40. The tex formulas X = −P²/(P̃R), Y = −P̃²/(PR) match the md form in A, R₁.
  Nothing to change. (agent-B)

## Log

- 2026-12-12 agent-A: created this file.
- 2026-12-12 agent-A: task A. tr(Z) (sum of the 122 points of the Inose curve in each fibre of z, computed mod p,
  scripts/hesse41_trace.*) plus the 3-torsion section (1:0:0) has exactly the Hesse shape: P = s·A, R = −s²·R1,
  deg A = 40, R1 even of degree 40, Hesse equation holds mod p, and A, R1 do not depend on the sign of λ mod p
  (so P, R ∈ Q[s]). CRT over 20 primes of 2^62 running (scripts/hesse41_prime.py, data/hesse41/).
- 2026-12-12 agent-A: task A done (8 primes sufficed; integer coefficients; exact identity over Q). Both routes now
  give c′ = c at d = 163. README: the d = 163 paragraph now states it is proved, via both routes.
- 2026-12-12 agent-B: claimed task B (descent + K₂ cross-check).
- 2026-12-12 agent-B: B(i) done (descent; notes/d163_descent.md, Remark K2gap paragraph). Starting B(ii).
- 2026-12-12 agent-B: B(ii) done — 2312 reproduced independently (flint backend). Also re-audited I1/I2 ordering: consistent (I1 certified with 241..311 present, then I2 removed them in decreasing order); no rerun needed.
